###### 0.Prepare data ######

# This script compiles data on species traits and total 
# potential suitable habitat amount, traits, and pop genetic stats 
# for each species.  Then it computes potential habitat amount in 
# 1951 and 2000 at each genetic sampling location.

library(terra)
library(dplyr)
library(tidyr)

###### LOAD DATA ######

### Load habitat and trait data for all PR species from Moro et al. (2026) D&D
Sp_H_T <- read.csv("Data/6b-output-20261114.csv")

### Load genetic sampling location data for Puerto Rico
samp_locations <- read.csv("Data/Sampling_location_Eco.csv")

### Load PopGen stats for each species x sampling location, merge with above
pops <- read.csv("Data/PopGen_stats_pops.csv")
df <- cbind(pops, samp_locations[match(pops$pop_ID, samp_locations$Location),])
df <- cbind(df, Sp_H_T[match(pops$sp_code, Sp_H_T$sp),])

df <- df[order(df$sp_code, df$pop_ID),]

rownames(df) <- NULL
head(df)

### Load trait data for focal species from Moro et al. (2026) Sci Data
traits <- read.csv("Data/Original_trait_values.csv")
df$pca1_old <- traits$PC1[match(df$sp_code, traits$sp_code)]

### Load trait data for focal species from Moro et al. (2026) Sci Data
t2 <- read.csv("Data/Species_traits_habitat.csv")
df$pca1_old2 <- traits$PC1[match(df$sp_code, t2$sp_code)]


###############################################
### Match the habitat data to the trait data 
# sp <- sort(unique(pops$sp_code))
# Sp_H_T_filt <- Sp_H_T[Sp_H_T$sp %in% sp, ]
# df <- Sp_H_T_filt[,c("sp","species","fcover_51_raw","fcover_00_raw")]
# 
# df <- traits
# 
# df$SH_51 <- habitat$fcover_51_raw[match(df$sp_code,habitat$sp)]
# df$SH_00 <- habitat$fcover_00_raw[match(df$sp_code,habitat$sp)]
# 
# write.csv(df,"Data/Species_traits_habitat.csv", row.names = FALSE)

# #### !!!! rerun the pca with the original trait values
# df_PCA <- df[,c("sp_code","ss.log.z","thk.log.z","sla.log.z","maxht.z","wd.z")]
# df_PCA[is.na(df_PCA)] <- 0
# pca <- prcomp(df_PCA[, -1], center = T, scale. = T)
# pca_scores <- cbind(
#   sp = df_PCA$sp,
#   as.data.frame(pca$x)
# )

  # ## !!!!!! This is is we re run the PCA from the published data!!!!
# #1# extract trait data and habitat data for each species
# df <- Sp_H_T_filt[,c("sp","species","fcover_51_raw","fcover_00_raw",
#   "ss.log.z","thk.log.z","sla.log.z","maxht.z","wd.z","pca1")]
# 
# df_PCA <- df[,c("sp","ss.log.z","thk.log.z","sla.log.z","maxht.z","wd.z")]
# df_PCA[is.na(df_PCA)] <- 0
# pca <- prcomp(df_PCA[, -1], center = F, scale. = FALSE)
# pca_scores <- cbind(
#   sp = df_PCA$sp,
#   as.data.frame(pca$x)
# )
# 
# df$PC1 <- pca_scores$PC1[match(df$sp,pca_scores$sp)]
# 
# df <- df %>%
#   rename(
#     sp_name = species,
#     sp_code = sp,
#     SH_51 =fcover_51_raw,
#     SH_00=fcover_00_raw
#   )
# 
# write.csv(df,"Data/Species_traits_habitat.csv", row.names = FALSE)


### EXPLORE TRAITS - 
# 
pca_df <- df[!duplicated(df$sp_code),]
rownames(pca_df) <- sort(unique(df$sp_code))
pca <- prcomp(pca_df[,c("ss.log.z","thk.log.z","la.log.z",
                        "sla.log.z","maxht.z","wd.z")])

df$pca1_all <- pca$x[match(df$sp_code, rownames(pca$x)), 1]
df$pca2_all <- pca$x[match(df$sp_code, rownames(pca$x)), 2]

# biplot(pca, display="sites")
# plot(pca$x[,1:2], pch=NA)
# text(pca$x[,1:2], rownames(pca$x), cex=0.5)
# arrows(0, 0, pca$rotation[,1], pca$rotation[,2], )

# pccols <- (RColorBrewer::brewer.pal(11, "Spectral"))[cut(df$pca1, 11)]
# 
# par(mfrow=c(1,2), mar=c(5,5,2,2))
# 
# plot(df$pca1, df$pca2, pch=16, 
#      col=scales::alpha("grey", 0.5),
#      xlim=c(-5,5), ylim=c(-4,4),
#      xlab="PC 1 (40%)", ylab="PC 2 (23%)")
# arrows(0, 0, 
#        5*res.pca$rotation[,1],
#        5*res.pca$rotation[,2],
#        len=0.075, lwd=1.5, col="blue")
# text(4*res.pca$rotation[,1], 
#      4*res.pca$rotation[,2], 
#      rownames(res.pca$rotation), 
#      col='black', font=1, pos=c(1,2,1,4,1,3), adj=2)
# mtext("A", line=-1.75, adj=0.025, cex=1.5)
# 
# df$fcover_51_raw.z <- scale(df$fcover_51_raw)[,1]
# plot(df$fcover_51_raw.z, df$tot_change_raw.z, 
#      pch=21, bg=pccols,
#      xlab="Potential habitat (1951)", 
#      ylab="Gain in potential habitat (1951-2000)")
# legend("bottomright", legend=c("High PC1", "", "","", "Low PC1"),
#        pt.bg=rev(RColorBrewer::brewer.pal(11, "Spectral"))[c(1,3,5,8,11)], 
#        pch=21, bty='n', pt.cex = 1.5, cex=0.75)
# mtext("B", line=-1.75, adj=0.025, cex=1.5)
# 
# 

focsp <- sort(unique(df$sp_code))

sdms <- rast(list.files("/Users/robmu681/Projects/GIT/Habitat-change-in-Puerto-Rico-FigShare/Data/SDM_predictions-2026-08-30", 
                        full.names = T))[[focsp]]

# Load 4 age category forest map
fc <- rast("/Users/robmu681/Projects/GIT/PR_Habitat_Change-/Data/Derived/forest_cover_stack_native.tif")

# Resample SDMs for forest map
sdms_resamp_near <- terra::project(sdms, fc, method='near')

# Mask SDMs by forest land cover
habitat_raw_51new <- fc[[1]] * sdms_resamp_near
habitat_raw_00new <- fc[[4]] * sdms_resamp_near

# Rename layers for species
names(habitat_raw_51new) <- focsp
names(habitat_raw_00new) <- focsp

# Recalibrate forest age map based on years of genetic sampling and land cover maps
# Sampling was during 2023; Forest maps are from 1951, 1977, 1991, 2000
agemap <- sum(fc)
values(agemap)[values(agemap) %in% 1] <- (2023-2000)
values(agemap)[values(agemap) %in% 2] <- (2023-1991)
values(agemap)[values(agemap) %in% 3] <- (2023-1977)
values(agemap)[values(agemap) %in% 4] <- (2023-1951)

###### Calculate habitat amount at the genetic sampling locations ######

### Load potential suitable habitat from Moro et al. (2026) D&D FigShare
habitat_raw_51 <- rast("Data/FIGSHARE/Pred_f51_raw-near-20260830.tif")
habitat_raw_00 <- rast("Data/FIGSHARE/Pred_f00_raw-near-20260830.tif")

# Subset raster to genetic focal species
habitat_raw_51 <- habitat_raw_51[[focsp]]
habitat_raw_00 <- habitat_raw_00[[focsp]]
habitat_raw_51new <- habitat_raw_51new[[focsp]]
habitat_raw_00new <- habitat_raw_00new[[focsp]]

results <- data.frame()

for (i in 1:nlyr(habitat_raw_51)) {
  
  message(paste("Now working on", focsp[i]))
  
  pts_df <- df[df$sp_code == focsp[i] & df$island=="PR",]
  
  pts <- vect(pts_df[, c("lon", "lat")],
              geom = c("lon", "lat"),
              crs = "EPSG:4326")
  
  pts_proj <- project(pts, crs(habitat_raw_51[[i]]))

  # Create buffers (1km, 5km)
  buf <- buffer(pts_proj, width=1000)
  buf_2k <- buffer(pts_proj, width=2000)
  buf_5k <- buffer(pts_proj, width=5000)
  
  # Extract values from buffers
  vals_51 <- terra::extract(habitat_raw_51[[i]], buf, fun=sum, na.rm=T)
  vals_51new <- terra::extract(habitat_raw_51new[[i]], buf, fun=sum, na.rm=T)
  vals_51_2k <- terra::extract(habitat_raw_51[[i]], buf_2k, fun=sum, na.rm=T)
  vals_51new_2k <- terra::extract(habitat_raw_51new[[i]], buf_2k, fun=sum, na.rm=T)
  vals_51_5k <- terra::extract(habitat_raw_51[[i]], buf_5k, fun=sum, na.rm=T)
  vals_51new_5k <- terra::extract(habitat_raw_51new[[i]], buf_5k, fun=sum, na.rm=T)

  vals_age <- terra::extract(agemap, buf, fun=mean, na.rm=T)
  vals_age_2k <- terra::extract(agemap, buf_2k, fun=mean, na.rm=T)
  vals_age_5k <- terra::extract(agemap, buf_5k, fun=mean, na.rm=T)
  
  vals_00 <- terra::extract(habitat_raw_00[[i]], buf, fun=sum, na.rm=T)
  vals_00new <- terra::extract(habitat_raw_00new[[i]], buf, fun=sum, na.rm=T)
  vals_00_2k <- terra::extract(habitat_raw_00[[i]], buf_2k, fun=sum, na.rm=T)
  vals_00new_2k <- terra::extract(habitat_raw_00new[[i]], buf_2k, fun=sum, na.rm=T)
  vals_00_5k <- terra::extract(habitat_raw_00[[i]], buf_5k, fun=sum, na.rm=T)
  vals_00new_5k <- terra::extract(habitat_raw_00new[[i]], buf_5k, fun=sum, na.rm=T)
  
  tmp <- data.frame(sp_code = focsp[i],
                    pop_ID = pts_df$pop_ID,
                    sp_pop = paste(focsp[i], pts_df$pop_ID),
                    habitat_51 = vals_51[, 2],
                    habitat_51new = vals_51new[, 2],
                    habitat_00 = vals_00[, 2],
                    habitat_00new = vals_00new[, 2],
                    habitat_51_2k = vals_51_2k[, 2],
                    habitat_51new_2k = vals_51new_2k[, 2],
                    habitat_51_5k = vals_51_5k[, 2],
                    habitat_51new_5k = vals_51new_5k[, 2],
                    habitat_00_2k = vals_00_2k[, 2],
                    habitat_00new_2k = vals_00new_2k[, 2],
                    habitat_00_5k = vals_00_5k[, 2],
                    habitat_00new_5k = vals_00new_5k[, 2],
                    age_buff = vals_age[,2],
                    age_buff_2k = vals_age_2k[,2],
                    age_buff_5k = vals_age_5k[,2])
  
  results <- bind_rows(results, tmp)
}

df$habitat_51_buff <- results$habitat_51[match(paste(df$sp_code, df$pop_ID), results$sp_pop)]
df$habitat_51new_buff <- results$habitat_51new[match(paste(df$sp_code, df$pop_ID), results$sp_pop)]

df$habitat_00_buff <- results$habitat_00[match(paste(df$sp_code, df$pop_ID), results$sp_pop)]
df$habitat_00new_buff <- results$habitat_00new[match(paste(df$sp_code, df$pop_ID), results$sp_pop)]

df$habitat_51_buff_2k <- results$habitat_51_2k[match(paste(df$sp_code, df$pop_ID), results$sp_pop)]
df$habitat_51new_buff_2k <- results$habitat_51new_2k[match(paste(df$sp_code, df$pop_ID), results$sp_pop)]

df$habitat_00_buff_2k <- results$habitat_00_2k[match(paste(df$sp_code, df$pop_ID), results$sp_pop)]
df$habitat_00new_buff_2k <- results$habitat_00new_2k[match(paste(df$sp_code, df$pop_ID), results$sp_pop)]

df$habitat_51_buff_5k <- results$habitat_51_5k[match(paste(df$sp_code, df$pop_ID), results$sp_pop)]
df$habitat_51new_buff_5k <- results$habitat_51new_5k[match(paste(df$sp_code, df$pop_ID), results$sp_pop)]

df$habitat_00_buff_5k <- results$habitat_00_5k[match(paste(df$sp_code, df$pop_ID), results$sp_pop)]
df$habitat_00new_buff_5k <- results$habitat_00new_5k[match(paste(df$sp_code, df$pop_ID), results$sp_pop)]

df$age_buff <- results$age_buff[match(paste(df$sp_code, df$pop_ID), results$sp_pop)]
df$age_buff_2k <- results$age_buff_2k[match(paste(df$sp_code, df$pop_ID), results$sp_pop)]
df$age_buff_5k <- results$age_buff_5k[match(paste(df$sp_code, df$pop_ID), results$sp_pop)]


### Calculate available habitat change for each population

df$delta <- df$habitat_00_buff - df$habitat_51_buff
df$ratio <- (df$habitat_00_buff+1) / (df$habitat_51_buff+1)

df$delta_2k <- df$habitat_00_buff_2k - df$habitat_51_buff_2k
df$ratio_2k <- (df$habitat_00_buff_2k+1) / (df$habitat_51_buff_2k+1)

df$delta_5k <- df$habitat_00_buff_5k - df$habitat_51_buff_5k
df$ratio_5k <- (df$habitat_00_buff_5k+1) / (df$habitat_51_buff_5k+1)

df$deltanew <- df$habitat_00new_buff - df$habitat_51new_buff
df$rationew <- (df$habitat_00new_buff+1) / (df$habitat_51new_buff+1)

df$deltanew_2k <- df$habitat_00new_buff_2k - df$habitat_51new_buff_2k
df$rationew_2k <- (df$habitat_00new_buff_2k+1) / (df$habitat_51new_buff_2k+1)

df$deltanew_5k <- df$habitat_00new_buff_5k - df$habitat_51new_buff_5k
df$rationew_5k <- (df$habitat_00new_buff_5k+1) / (df$habitat_51new_buff_5k+1)


write.csv(df, "Data/data-for-analysis-20261118.csv", row.names=F)

