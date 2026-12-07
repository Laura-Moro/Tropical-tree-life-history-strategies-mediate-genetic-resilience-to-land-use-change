require(corrplot)
require(lmtest)
library(dplyr)

### Load data from previous script
df <- read.csv("Data/data-for-analysis-20261118.csv")
I_stats <- read.csv("Data/PopGen_stats_islands.csv")

foccols <- c("ss.log.z","thk.log.z","la.log.z","sla.log.z","maxht.z",
             "wd.z","pca1","pca2","pca1_all","pca2_all","pca1_old",
             "fcover_00_raw", "fcover_51_raw")

##########################################################################
######################### D and Pi versus traits PR only ##################
###########################################################################

# Filter the PR stats and add trait data
PR_I_stats <- I_stats[which(I_stats$Island=="PR"),]
PR_I_stats <- cbind(PR_I_stats, df[,foccols][match(PR_I_stats$sp_code, 
                                                   df$sp_code),])

# Calculate island-level delta and ratio of habitat
PR_I_stats$delta <- PR_I_stats$fcover_00_raw - PR_I_stats$fcover_51_raw
PR_I_stats$ratio <- (PR_I_stats$fcover_00_raw+1) / (PR_I_stats$fcover_51_raw+1)

# Set the focal columns
cols <- PR_I_stats[,c("delta","ratio","maxht.z","sla.log.z","la.log.z",
                      "ss.log.z","thk.log.z","wd.z",
                      "pca1", "pca2", "pca1_all", 
                      "pca2_all", "pca1_old")]

# Run for Pi 
coeff_Pi <- NULL
for (colname in colnames(cols)) {
  coeff <- summary(lm(scale(PR_I_stats$pi_scaled) ~ scale(PR_I_stats[,colname])))$coefficients[2,]
  coeff_Pi <- rbind.data.frame(coeff_Pi, coeff)
}

rownames(coeff_Pi) <- paste(colnames(cols), "_pi", sep = "")
colnames(coeff_Pi) <- c("Estimate", "SE", "t value", "Pr(>|t|)")
coeff_Pi <- as.data.frame(coeff_Pi)

# Run for D
coeff_D <- NULL
for (colname in colnames(cols)) {
  coeff <- summary(lm(scale(PR_I_stats$D) ~ scale(PR_I_stats[,colname])))$coefficients[2,]
  coeff_D <- rbind.data.frame(coeff_D, coeff)
}

rownames(coeff_D) <- paste(colnames(cols), "_D", sep = "")
colnames(coeff_D) <- c("Estimate", "SE", "t value", "Pr(>|t|)")
coeff_D <- as.data.frame(coeff_D)

# Combine Pi and D outputs 
coeffout <- rbind.data.frame(coeff_Pi, coeff_D)

# Reorder the rows
base_order <- sub("_pi$", "", rownames(coeffout)[grep("_pi", rownames(coeffout))])
new_order <- as.vector(rbind(paste0(base_order, "_pi"),
                             paste0(base_order, "_D")))
coeffout <- coeffout[new_order, ]

n_predictors <- nrow(coeffout) / 2   # 2 rows (pi, D) per predictor
predictor_names <- sub("_pi$", "", rownames(coeffout)[seq(1, nrow(coeffout), by = 2)])

# ---------------------------------------------------------------------------
# 'test' = y-position for each row of coeffout
offset <- 0.15
test <- rep(n_predictors:1, each = 2) + rep(c(offset, -offset), n_predictors)
# n_predictors:1 (rather than 1:n_predictors) so the first predictor in
# coeffout appears at the TOP of the plot, matching typical forest-plot layout

col_D  <- 'dodgerblue2'
col_pi <- 'darkorange2'

# ---------------------------------------------------------------------------
# Set up empty plot
# ---------------------------------------------------------------------------
alpha95 <- 0.05
z95 <- qnorm(1 - alpha95 / 2)
xr <- range(c(coeffout$Estimate - z95 * coeffout$SE,
              coeffout$Estimate + z95 * coeffout$SE))

par(mar = c(5, 8, 2, 6))  # extra left margin for predictor labels

plot(NA, xlim = c(-1, 1.5),, ylim = c(0.5, n_predictors + 0.5),
     yaxt = 'n', ylab = '', xlab = 'standardized coefficeint', cex.axis = 1.5, cex.lab = 1.5 )

axis(2, at = n_predictors:1, labels = predictor_names, las = 1, cex.axis = 1.5)
abline(v = 0, lty = 2, col = 'grey60')

# ---------------------------------------------------------------------------
# Draw CI segments (this is your original loop, with 'test' now defined)
# ---------------------------------------------------------------------------
for (ci in 1:3) {
  
  # Calculate confidence interval for the estimate
  alpha <- c(0.05, 0.1, 0.2)[ci]   # significance level (1 - confidence level)
  z_value <- qnorm(1 - alpha / 2)  # critical value for normal distribution
  
  lower_bound <- coeffout$Estimate - z_value * coeffout$SE
  upper_bound <- coeffout$Estimate + z_value * coeffout$SE
  
  segments(lower_bound, test, upper_bound, test,
           col = c(col_D, col_pi),      # recycled: odd rows = D, even rows = pi
           lwd = c(1, 3, 5)[ci])
}

# ---------------------------------------------------------------------------
# Point estimates on top
# ---------------------------------------------------------------------------
points(coeffout$Estimate, test, pch = 16, cex = 1.4,
       col = rep(c(col_D, col_pi), n_predictors))

# ---------------------------------------------------------------------------
# Legends
# ---------------------------------------------------------------------------
legend("bottomright", legend = c("95% CI", "90% CI", "80% CI"),
       lwd = c(1, 3, 5), bty="n", cex=0.75)

legend("bottom", inset = c(0, 0.98), xpd = TRUE, horiz = TRUE,
       legend = c("Tajima's D", expression(pi)),
       col = c(col_D, col_pi), pch = 16, bty = 'n', cex = 1.3)

# ---------------------------------------------------------------------------
# Plot PC1 ~ Ration 00/51
# ---------------------------------------------------------------------------
par(mfrow=c(2,2), mar = c(4, 4.5, 0.5, 0.5))
plot(PR_I_stats$ratio, PR_I_stats$pca1_all,
     xlab = expression(Ratio["00/51"]),
     ylab = "PC1", 
     cex.lab = 1.5, 
     cex.axis = 1.5, 
     cex=1.5,
     pch=16,
     ylim=range(c(PR_I_stats$pca1, PR_I_stats$pca1_all, PR_I_stats$pca1_old)))

points(PR_I_stats$ratio, PR_I_stats$pca1, pch=17, col='red', cex=1.5)
points(PR_I_stats$ratio, PR_I_stats$pca1_old, pch=17, col='green', cex=1.5)
legend('bottomleft', pch=c(16,17), col=c(1,'red','green'),
       bty='n', legend=c('pca1', 'pca1_all','pca1_old'))
     
summary(lm(PR_I_stats$pca1_all ~ PR_I_stats$ratio))
abline(lm(PR_I_stats$pca1_all ~ PR_I_stats$ratio), lwd = 2.5)

summary(lm(PR_I_stats$pca1 ~ PR_I_stats$ratio))
abline(lm(PR_I_stats$pca1 ~ PR_I_stats$ratio), lwd = 2.5, col='red', lty=2)

summary(lm(PR_I_stats$pca1_old ~ PR_I_stats$ratio))
abline(lm(PR_I_stats$pca1_old ~ PR_I_stats$ratio), lwd = 2.5, col='green', lty=1)


plot(PR_I_stats$delta, PR_I_stats$pca1_all,
     xlab = expression(Delta["00-51"]),
     ylab = "PC1", 
     cex.lab = 1.5, 
     cex.axis = 1.5, 
     cex=1.5,
     pch=16,
     ylim=range(c(PR_I_stats$pca1, PR_I_stats$pca1_all, PR_I_stats$pca1_old)))

points(PR_I_stats$delta, PR_I_stats$pca1, pch=17, col='red', cex=1.5)
points(PR_I_stats$delta, PR_I_stats$pca1_old, pch=17, col='green', cex=1.5)
legend('bottomleft', pch=c(16,17), col=c(1,'red','green'),
       bty='n', legend=c('pca1', 'pca1_all','pca1_old'))

summary(lm(PR_I_stats$pca1_all ~ PR_I_stats$delta))
abline(lm(PR_I_stats$pca1_all ~ PR_I_stats$delta), lwd = 2.5, lty=2)

summary(lm(PR_I_stats$pca1 ~ PR_I_stats$delta))
abline(lm(PR_I_stats$pca1 ~ PR_I_stats$delta), lwd = 2.5, col='red', lty=2)

summary(lm(PR_I_stats$pca1_old ~ PR_I_stats$delta))
abline(lm(PR_I_stats$pca1_old ~ PR_I_stats$delta), lwd = 2.5, col='green', lty=2)



### PC2
plot(PR_I_stats$ratio, PR_I_stats$pca2_all,
     xlab = expression(Ratio["00/51"]),
     ylab = "PC2", 
     cex.lab = 1.5, 
     cex.axis = 1.5, 
     cex=1.5,
     pch=16,
     ylim=range(c(PR_I_stats$pca2, PR_I_stats$pca2_all)))

points(PR_I_stats$ratio, PR_I_stats$pca2, pch=17, col='red', cex=1.5)
legend('bottomleft', pch=c(16,17), col=c(1,'red'),
       bty='n', legend=c('pca2', 'pca2_all'))

summary(lm(PR_I_stats$pca2_all ~ PR_I_stats$ratio))
abline(lm(PR_I_stats$pca2_all ~ PR_I_stats$ratio), lwd = 2.5, lt=2)

summary(lm(PR_I_stats$pca2 ~ PR_I_stats$ratio))
abline(lm(PR_I_stats$pca2 ~ PR_I_stats$ratio), lwd = 2.5, col='red', lty=2)


plot(PR_I_stats$delta, PR_I_stats$pca2_all,
     xlab = expression(Delta["00/51"]),
     ylab = "PC2", 
     cex.lab = 1.5, 
     cex.axis = 1.5, 
     cex=1.5,
     pch=16,
     ylim=range(c(PR_I_stats$pca2, PR_I_stats$pca2_all)))

points(PR_I_stats$delta, PR_I_stats$pca2, pch=17, col='red', cex=1.5)
legend('bottomleft', pch=c(16,17), col=c(1,'red'),
       bty='n', legend=c('pca2', 'pca2_all'))

summary(lm(PR_I_stats$pca2_all ~ PR_I_stats$delta))
abline(lm(PR_I_stats$pca2_all ~ PR_I_stats$delta), lwd = 2.5, lt=1)

summary(lm(PR_I_stats$pca2 ~ PR_I_stats$delta))
abline(lm(PR_I_stats$pca2 ~ PR_I_stats$delta), lwd = 2.5, col='red', lty=1)


# ---------------------------------------------------------------------------
# Correlation plot (figure S5)
# ---------------------------------------------------------------------------
cor_PR_I_stats <- PR_I_stats[,c("delta","ratio","pca1_all","pca1",
                                "pca1_old","pca2_all","pca2",
                                "maxht.z","sla.log.z","la.log.z",
                                "ss.log.z","thk.log.z","wd.z")]

matrice_spearman <- cor(cor_PR_I_stats, method = "spearman", use = "complete.obs")
res <- cor.mtest(cor_PR_I_stats, method = "spearman", conf.level = 0.95)
corrplot(matrice_spearman,
         p.mat = res$p,
         insig = 'label_sig',
         method = "circle",
         pch.cex = .7,
         pch.col = "gray0",
         addgrid.col = "gray",
         type = 'lower',diag = F,sig.level = c(0.001,0.01,0.05),
         tl.col = 'black', tl.srt = 45, tl.cex = 0.7)



#######################################################
############## POPULATION-LEVEL ANALYSES ##############
#######################################################

############################# ############################# ############################# 
############################# Obs het ~ ratio ############################# ###################
############################# ############################# #############################


### Subset to species with at least 4 populations in PR
samp <- table(df$sp_code[df$island=='PR'])
keep <- names(samp)[samp >= 3]

coeff_Ho <- NULL

for(i in seq_along(keep)){
  dataf2 <- df[(df$sp_code==keep[i]),]
  y <- scale(dataf2$obs_het)
  delta <- scale(dataf2$delta)
  delta_2k <- scale(dataf2$delta_2k)
  delta_5k <- scale(dataf2$delta_5k)
  deltanew <- scale(dataf2$deltanew)
  deltanew_2k <- scale(dataf2$deltanew_2k)
  deltanew_5k <- scale(dataf2$deltanew_5k)
  ratio <- scale(dataf2$ratio)
  ratio_2k <- scale(dataf2$ratio_2k)
  ratio_5k <- scale(dataf2$ratio_5k)
  rationew <- scale(dataf2$rationew)
  rationew_2k <- scale(dataf2$rationew_2k)
  rationew_5k <- scale(dataf2$rationew_5k)
  age <- scale(dataf2$age_buff)
  age_2k <- scale(dataf2$age_buff_2k)
  age_5k <- scale(dataf2$age_buff_5k)
  coeff1 <- c(summary(lm(y ~ delta))$coefficients[2,], 'delta')
  coeff2 <- c(summary(lm(y ~ delta_2k))$coefficients[2,], 'delta_2k')
  coeff3 <- c(summary(lm(y ~ delta_5k))$coefficients[2,], 'delta_5k')
  coeff4 <- c(summary(lm(y ~ deltanew))$coefficients[2,], 'deltanew')
  coeff5 <- c(summary(lm(y ~ deltanew_5k))$coefficients[2,], 'deltanew_2k')
  coeff6 <- c(summary(lm(y ~ deltanew_5k))$coefficients[2,], 'deltanew_5k')
  coeff7 <- c(summary(lm(y ~ ratio))$coefficients[2,], 'ratio')
  coeff8 <- c(summary(lm(y ~ ratio_5k))$coefficients[2,], 'ratio_2k')
  coeff9 <- c(summary(lm(y ~ ratio_5k))$coefficients[2,], 'ratio_5k')
  coeff10 <- c(summary(lm(y ~ rationew))$coefficients[2,], 'rationew')
  coeff11 <- c(summary(lm(y ~ rationew_5k))$coefficients[2,], 'rationew_2k')
  coeff12 <- c(summary(lm(y ~ rationew_5k))$coefficients[2,], 'rationew_5k')
  coeff13 <- c(summary(lm(y ~ age))$coefficients[2,], 'age')
  coeff14 <- c(summary(lm(y ~ age_2k))$coefficients[2,], 'age_2k')
  coeff15 <- c(summary(lm(y ~ age_5k))$coefficients[2,], 'age_5k')
  coeff_Ho <- rbind.data.frame(coeff_Ho, coeff1, coeff2, coeff3, coeff4,
                               coeff5, coeff6, coeff7, coeff8, coeff9,
                               coeff10, coeff11, coeff12, coeff13, coeff14,
                               coeff15)
}

coeff_Ho$sp_code <- rep(keep, each=15)
colnames(coeff_Ho) <- c("Estimate", "SE", "t", "P", "metric", "sp_code")
coeff_Ho <- as.data.frame(coeff_Ho)
coeff_Ho <- cbind(coeff_Ho, df[match(coeff_Ho$sp_code, df$sp_code), foccols])
coeff_Ho$sp_name <- df$sp_name[match(coeff_Ho$sp_code, df$sp_code)]
rownames(coeff_Ho) <- NULL

coeff_Ho$Estimate <- as.numeric(coeff_Ho$Estimate)
coeff_Ho$SE <- as.numeric(coeff_Ho$SE)

par(mfrow=c(4,4), mar=c(1,1,1,1))
for(i in 1:15){
  tmp <- coeff_Ho[coeff_Ho$metric==unique(coeff_Ho$metric)[i],]
  plot(tmp$Estimate, tmp$pca1, 
       main=unique(coeff_Ho$metric)[i],
       ylim=range(c(tmp$pca1, tmp$pca1_all, tmp$pca1_old, tmp$pca2, tmp$pca2_all)))
  points(tmp$Estimate, tmp$pca1_all, col=2)
  points(tmp$Estimate, tmp$pca1_old, col=3)
  points(tmp$Estimate, tmp$pca2, col=4)
  points(tmp$Estimate, tmp$pca2_all, col=5)
  m1 <- lm(tmp$pca1 ~ tmp$Estimate)
  abline(m1, lty=ifelse(summary(m1)$coefficients[2,4]<0.05, 1, 2))
  m2 <- lm(tmp$pca1_all ~ tmp$Estimate)
  abline(m2, lty=ifelse(summary(m2)$coefficients[2,4]<0.05, 1, 2), col=2)
  m3 <- lm(tmp$pca1_old ~ tmp$Estimate)
  abline(m3, lty=ifelse(summary(m3)$coefficients[2,4]<0.05, 1, 2), col=3)
  m4 <- lm(tmp$pca2 ~ tmp$Estimate)
  abline(m4, lty=ifelse(summary(m4)$coefficients[2,4]<0.05, 1, 2), col=4)
  m5 <- lm(tmp$pca2_all ~ tmp$Estimate)
  abline(m5, lty=ifelse(summary(m5)$coefficients[2,4]<0.05, 1, 2), col=6)
}



###### Plot ######
par(mar = c(4, 15, 0.5, 0.5))

coeff_Ho$Estimate <- as.numeric(coeff_Ho$Estimate)
coeff_Ho_ord$SE <- as.numeric(coeff_Ho_ord$SE)

# Order species by coefficient
coeff_Ho_ord <- coeff_Ho[order(coeff_Ho$metric, coeff_Ho$Estimate), ]
sp_names_ord <- coeff_Ho$sp_name

coeff_Ho_ord_tmp <- coeff_Ho_ord[coeff_Ho_ord$metric=='age',]
coeff_Ho_ord_tmp$sp_name

## ---- Build italic Genus species labels ---------------------------------

labs <- as.expression(
  lapply(coeff_Ho_ord_tmp$sp_name, function(x) {
    parts <- strsplit(x, " ")[[1]]
    bquote(italic(.(parts[1]) ~ .(parts[2])))
  })
)

## ---- Main Plot ----------------------------------------------------------

plot(
  coeff_Ho_ord_tmp$Estimate,
  1:nrow(coeff_Ho_ord_tmp),
  cex.lab = 1.5,
  ylab = "",
  xlim = c(-2, 2),
  pch = 19,
  col = "gray50",
  cex = 2,
  yaxt = "n",
  cex.axis = 1,
  xlab = expression(italic(H)[o] ~ "~ Ratio")
)

abline(v = 0, lty = 4, col = "gray65")


## ---- Add Confidence Intervals ------------------------------------------

for (ci in 1:3) {
  
  alpha <- c(0.05, 0.10, 0.20)[ci]          # significance levels
  z_value <- qnorm(1 - alpha / 2)
  
  lower_bound <- coeff_Ho_ord_tmp$Estimate - z_value * coeff_Ho_ord_tmp$SE
  upper_bound <- coeff_Ho_ord_tmp$Estimate + z_value * coeff_Ho_ord_tmp$SE
  
  segments(
    lower_bound, 1:nrow(coeff_Ho_ord),
    upper_bound, 1:nrow(coeff_Ho_ord),
    col = "gray65",
    lwd = c(2, 4, 5)[ci]
  )
}

legend("bottomright",
       legend = c("95% CI", "90% CI", "80% CI"),
       lwd = c(1, 3, 5),
       bty = "n",
       cex = 0.75)


## ---- Add Y-axis with alphabetical italic labels ------------------------

axis(
  2,
  at = 1:length(labs),
  labels = labs,
  las = 1,
  cex.axis = 1.3
)

#####---------made 

plot(coeff_Ho_ord_tmp$Estimate, coeff_Ho_ord_tmp$pca1_all,
     pch = 19,
     xlab = expression(Ratio["00/51"]~"~"~Ho),
     ylab = "PC1", 
     cex.lab = 1.5, 
     cex.axis = 1.5, 
     cex=1.5, 
     col = "gray40")
abline(lm(coeff_Ho_ord_tmp$pca1_all ~ coeff_Ho_ord_tmp$Estimate), lwd = 2.5)
summary(lm(coeff_Ho_ord_tmp$pca1_all ~ coeff_Ho_ord_tmp$Estimate))




##new results
# coefficients:
#   Estimate Std. Error t value Pr(>|t|)
# (Intercept)         0.6226     0.4774   1.304    0.225
# coeff_Ho$Estimate   0.2534     1.1067   0.229    0.824

#old results 
# Estimate Std. Error t value Pr(>|t|)  
# (Intercept)            0.03457    0.35781   0.097   0.9252  
# coeff_Ho_ord$Estimate -2.83629    0.98556  -2.878   0.0182 *
# 
# cols <- colorRampPalette(c("darkgreen", "lightgreen"))(10)


# Map PC1 values to colors
cols <- colorRampPalette(c("darkgreen", "lightgreen"))(10)
col_index <- cut(coeff_Ho_ord$pca1_all, breaks = 10, labels = FALSE)

par(mar = c(5, 5, 1, 1))
plot(coeff_Ho_ord$Estimate, coeff_Ho_ord$pca1,
     col = cols[col_index],          # change color of points
     pch = 19,
     cex=2,# filled circles
     ylab = "",   # custom x‑axis label
     xlab = "", 
     xaxt = "n",
     cex.axis = 1,
     cex.lab =1
)
abline(lm(coeff_Ho_ord$Estimate ~ coeff_Ho_ord$pca1), lwd = 3)
abline(h = 0, lwd = 2, lty = 2, col='gray')


###### Correlation plot figure S6 --> The results here are changing
colnames(Pop_stats_PR)
coeff3b <- NULL
for(j in c(10:11)){
  
  coeff3<-NULL
  keep<-names(which(c(unlist(by(Pop_stats_PR$obs_het, Pop_stats_PR$sp_code,function(x) length(x))))>4))
  for(i in keep){
    dataf2<-Pop_stats_PR[which(Pop_stats_PR$sp_code==i),]
    coeff<-summary(lm(scale(dataf2$obs_het)~scale(dataf2[,j])))$coefficients[2,]
    coeff3<-rbind.data.frame(coeff3,coeff)
  }
  coeff3b <- cbind(coeff3b,coeff3[,1])
}

head(coeff3b)
rownames(coeff3b)<-keep
colnames(coeff3b)<-colnames(Pop_stats_PR)[10:11]
coeff3b<-as.data.frame(coeff3b)

head(coeff_Ho_ord)
rownames(traits)<-traits$sp_code
traits_f <- traits[rownames(traits) %in% keep, ]
traits_filt <- traits_f[,c("PC1","maxht.z","sla.log.z","ss.log.z","thk.log.z","wd.z")]

out<-merge(coeff3b,traits_filt ,by = 0 )
head(out)

require(corrplot)
matrice_spearman <- cor(out[,c(-1)], method = "pearson", use = "complete.obs")
msub<-matrice_spearman[c(3:nrow(matrice_spearman)),c(1:2)]
res <- cor.mtest(out[,c(-1)], method = "pearson",conf.level = 0.95)
rsub<-res$p[c(3:nrow(matrice_spearman)),c(1:2)]

#signes <- ifelse(matrice_spearman > 0, "+", "-")
corrplot(msub,
         p.mat = rsub,
         insig = 'label_sig',  # Cache les non-significatifs
         method = "circle",
         # Fond coloré pour le signe/force             # Utilise nos symboles + et -
         pch.cex = .7,            # Taille des symboles
         pch.col = "gray0",        # Couleur des symboles
         addgrid.col = "gray",
         diag = T,sig.level = c(0.001,0.01,0.05)
         ,tl.col = 'black',tl.srt = 45,tl.cex = 0.7
)
