library(reshape2)
library(geosphere)
library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)

### Load data from previous script
df <- read.csv("Data/data-for-analysis-20261118.csv")

### Load sampling locations
samp <- read.table("Data/sampling_locations.csv", header = TRUE, sep = ",")

### Compute geographic distance matrix
dist_matrix <- distm(samp[, c("longitude","latitude")], fun=distHaversine)/1000
rownames(dist_matrix) <- samp$pop
colnames(dist_matrix) <- samp$pop

### Load FST filtered from sing for PR, DR, VI 
fst_files <- list.files("Data/fst.sing")[grepl("_fst_hud.txt", 
                                               list.files("Data/fst.sing"))]
fst <- data.frame()
for(f in seq_along(fst_files)){
  tmp <- read.csv(paste0("Data/fst.sing/", fst_files[f]), sep='\t')
  tmp$species <- substring(fst_files[f], 1, 6)
  fst <- rbind(fst, tmp)
}
names(fst)[names(fst)=="fst"] <- "fst.sing"

fst$pair <- apply(fst[, c("pop1", "pop2")], 1, function(x)
  paste(sort(x), collapse = ":")
)

### Linearize FST
fst$fst_lin <- fst$fst.sing / (1-fst$fst.sing)

### List of study species
species_list <- sort(unique(fst$species))

### Initiate results and residuals of Mantel test
mantel_results <- data.frame(sp_code      = character(),
                             Mantel_R     = numeric(),   
                             P_value      = numeric(), 
                             Intercept    = numeric(),
                             Slope        = numeric(),
                             stringsAsFactors = FALSE)

residuals <- data.frame(sp_code = character(),
                        pop1 = character(),
                        pop2 = character(),
                        pair = character(),
                        residuals = numeric(),
                        fst = numeric(),
                        dist = numeric(),
                        stringsAsFactors = FALSE)


  pdf("Figures/IBD_fst_maf-20261118.pdf", width=15, height=15)
  
  par(mfrow = c(5, 4),  
      oma = c(3, 3, 5, 3),
      mar = c(4, 4, 1, 1),
      mgp = c(1.8, 0.6, 0))
  
  for(j in seq_along(unique(fst$species))){
    
    focsp <- sort(unique(fst$species))[j]
  
    fst_all_sp <- fst[fst$species==focsp,]
    
    pops <- sort(unique(c(fst_all_sp$pop1, fst_all_sp$pop2)))
    
    # Create empty matrices
    gdist_matrix <- fst_matrix <- matrix(0, nrow = length(pops), 
                                         ncol = length(pops),
                                         dimnames = list(pops, pops))
    
    # Fill both directions
    for (i in seq_len(nrow(fst_all_sp))) {
      p1 <- fst_all_sp$pop1[i]
      p2 <- fst_all_sp$pop2[i]
      fst_matrix[p1, p2] <- fst_all_sp$fst_lin[i]
      fst_matrix[p2, p1] <- fst_all_sp$fst_lin[i]
    }
    
    # Fill both directions
    for (i in seq_len(nrow(fst_all_sp))) {
      p1 <- fst_all_sp$pop1[i]
      p2 <- fst_all_sp$pop2[i]
      gdist_matrix[p1, p2] <- fst_all_sp$dist[i]
      gdist_matrix[p2, p1] <- fst_all_sp$dist[i]
    }
    
    mantel_result <- mantel(log(as.dist(gdist_matrix)),
                            as.dist(fst_matrix),
                            method = "pearson",
                            permutations = 1000)

    # Make one plot for each species
    fst_vals  <- fst_matrix[upper.tri(fst_matrix)]
    dist_vals <- gdist_matrix[upper.tri(fst_matrix)]
    
    fst_vals <- fst_all_sp$fst.sing / (1 - fst_all_sp$fst.sing)
    dist_vals <- log(fst_all_sp$dist)
  
    # Extract pop1–pop2 labels in the same order as fst_vals
    pair_vec <- paste(fst_all_sp$pop1, fst_all_sp$pop2, sep = "-")
    
    plot(dist_vals, fst_vals,
         xlab = "Geographic distance km",
         ylab = "Fst",
         pch = 19,
         col="gray40", 
         ylim = c(0, 0.6),
         main = focsp)
    
    model <- lm(fst_vals ~ dist_vals)
    abline(model, lwd = 2,
           col = ifelse(mantel_result$signif < 0.05, "red", "black"))
    
    intercept <- unname(coef(model)["(Intercept)"])
    slope     <- unname(coef( model)["dist_vals"])
    
    # Add results to your results data frame
      mantel_results <- rbind(mantel_results,
                              data.frame(
                                sp_code = focsp,
                                Mantel_R = mantel_result$statistic,
                                P_value = mantel_result$signif,
                                Intercept = intercept,
                                Slope = slope,
                                stringsAsFactors = FALSE)
                              )
    
    residuals <- rbind(residuals,
                       data.frame(
                         sp_code   = j,
                         pop1      = fst_all_sp$pop1,
                         pop2      = fst_all_sp$pop2,
                         pair      = pair_vec,
                         residuals = resid(model),
                         fst = fst_vals,
                         dist = dist_vals,
                         stringsAsFactors = FALSE)
                       )
}
    
mtext("Isolation by Distance maf", 
      outer = TRUE, cex = 2, font = 2, line = 1)
dev.off()

### Add mean Fst across the PR, DR, and VI to the mantel_results
m_fst <- tapply(fst$fst.sing, fst$species, mean, na.rm=T)

mantel_results$mean_fst <- m_fst[match(mantel_results$sp_code, names(m_fst))]

### Save the two data.frames
write.csv(mantel_results, "Data/IBD_across_islands-20261118.csv", row.names=F)
write.csv(residuals, "Data/residuals_IBD_across_islands-20261118.csv", row.names=F)

