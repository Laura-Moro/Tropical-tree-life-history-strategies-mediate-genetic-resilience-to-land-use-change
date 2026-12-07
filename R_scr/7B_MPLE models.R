######################################################
### Run PR-ONLY MPLE models (pairwise IBD/IBE) ###
######################################################

##########################################
### Load libraries
library(lme4) # For fitting MPLE models
library(MuMIn) # For R2 of mixed models
library(cluster) # For getting distance matrices
library(sf) # For vector spatial data
library(terra) # For raster spatial data
library(raster) # For raster spatial data

##########################################
### Prep FST and other data

fst_files <- list.files("Data/fst.sing")[grepl("_fst_hud.txt", 
                                               list.files("Data/fst.sing"))]
fst <- data.frame()
for(f in seq_along(fst_files)){
  tmp <- read.csv(paste0("Data/fst.sing/", fst_files[f]), sep='\t')
  tmp$species <- substring(fst_files[f], 1, 6)
  fst <- rbind(fst, tmp)
}
names(fst)[names(fst)=="fst"] <- "fst.sing"

### Omit DR and VI samples
omit <- c(grep("DR_", fst$pop1), 
          grep("VI_", fst$pop1), 
          grep("DR_", fst$pop2), 
          grep("VI_", fst$pop2))
fst <- fst[!rownames(fst) %in% omit,]

fst$pair <- apply(fst[, c("pop1", "pop2")], 1, function(x)
  paste(sort(x), collapse = ":")
)

### Read and add forest proportion data
habprop <- read.csv("Data/Sp-specific-pairwise_forest_proportion-20261119.csv")

dat <- cbind(fst, habprop[match(paste(fst$species, fst$pair), 
                                           paste(habprop$sp, habprop$pair)),
                                     c("geo", "cosDisth51", "resDisth51", 
                                       "cosDisth00", "resDisth00", 
                                       "cosDisth51t", "resDisth51t",
                                       "cosDisth00t", "resDisth00t", 
                                       "cosDistf51", "resDistf51", 
                                       "cosDistf00", "resDistf00",
                                       "cosDistsdm", "resDistsdm")])

### Get ENV site data
sites <- read.csv("Data/Sampling_location_Eco.csv")
sites <- sites[order(sites$Location),]
sites$GEO <- as.factor(sites$GEO)

### Create a dummy variable for GEO
sites$alluvial <- as.numeric(sites$GEO == 1)
sites$limestone  <- as.numeric(sites$GEO == 2)
sites$volcanic   <- as.numeric(sites$GEO == 4)
sites$ultramafic <- as.numeric(sites$GEO == 6)

### Read site data
sites <- sites[order(sites$Location),]
pts_df <- sites[,1:3]
names(pts_df)[1] <- c("name")
pts_sf <- st_as_sf(pts_df, coords = c("lon", "lat"), crs = 4326)
pts_sf <- st_transform(pts_sf, 9001)
geo_distmat <- st_distance(pts_sf)
df_geo <- data.frame(site1=rep(sites$Location, each=nrow(geo_distmat)),
                     site2=rep(sites$Location, times=nrow(geo_distmat)),
                     envdist=as.vector(geo_distmat))
df_geo <- df_geo[df_geo$site1!=df_geo$site2,]
df_geo <- df_geo[!duplicated(df_geo$envdist),]
df_geo$pair <- paste(df_geo$site1, df_geo$site2, sep=":")
dat$geo_dist <- df_geo$envdist[match(dat$pair, df_geo$pair)]

### Environmental distance as Gower distance
env_distmat <- as.matrix(daisy(sites[,c("Pm","PSI","TM","GEO")], metric="gower"))
clim_distmat <- as.matrix(daisy(sites[,c("Pm","PSI","TM")], metric="euclidean"))

soilcols <- c("alluvial", "limestone", "volcanic", "ultramafic")

for(i in seq_along(soilcols)){
  sites[,soilcols[i]] <- as.factor(sites[,soilcols[i]])
}

soil_distmat <- as.matrix(daisy(sites[,soilcols], metric="gower"))


### Merge Env distance matrix with data.frame
df_env <- data.frame(site1=rep(sites$Location, each=nrow(env_distmat)),
                     site2=rep(sites$Location, times=nrow(env_distmat)),
                     envdist=as.vector(env_distmat))
df_env <- df_env[df_env$site1!=df_env$site2,]
df_env <- df_env[!duplicated(df_env$envdist),]
df_env$pair <- paste(df_env$site1, df_env$site2, sep=":")
dat$env_dist <- df_env$envdist[match(dat$pair, df_env$pair)]

df_clim <- data.frame(site1=rep(sites$Location, each=nrow(clim_distmat)),
                     site2=rep(sites$Location, times=nrow(clim_distmat)),
                     envdist=as.vector(clim_distmat))
df_clim <- df_clim[df_clim$site1!=df_clim$site2,]
df_clim$pair <- paste(df_clim$site1, df_clim$site2, sep=":")
dat$clim_dist <- df_clim$envdist[match(dat$pair, df_clim$pair)]

df_soil <- data.frame(site1=rep(sites$Location, each=nrow(soil_distmat)),
                      site2=rep(sites$Location, times=nrow(soil_distmat)),
                      envdist=as.vector(soil_distmat))
df_soil <- df_soil[df_soil$site1!=df_soil$site2,]
df_soil$pair <- paste(df_soil$site1, df_soil$site2, sep=":")
dat$soil_dist <- df_soil$envdist[match(dat$pair, df_soil$pair)]


### Scale variables
dat$geo_dist.z <- as.numeric(scale(dat$geo_dist))
dat$geo_dist_log.z <- as.numeric(scale(log(dat$geo_dist)))
dat$env_dist.z <- as.numeric(scale(dat$env_dist))
dat$clim_dist.z <- as.numeric(scale(dat$clim_dist))
dat$soil_dist.z <- as.numeric(scale(dat$soil_dist))

z <- apply(habprop[match(paste(dat$species, dat$pair), 
                         paste(habprop$sp, habprop$pair)),
                   c("cosDisth51", "resDisth51", 
                     "cosDisth00", "resDisth00", 
                     "cosDisth51t", "resDisth51t",
                     "cosDisth00t", "resDisth00t", 
                     "cosDistf51", "resDistf51", 
                     "cosDistf00", "resDistf00",
                     "cosDistsdm", "resDistsdm")], 2, scale)
colnames(z) <- paste0(colnames(z), ".z")
dat <- cbind(dat, z)

### Linearize FST
dat$fst_lin <- dat$fst.sing / (1-dat$fst.sing)
dat$fst_lin.z <- unlist(tapply(dat$fst_lin, dat$species, function(x) as.vector(scale(x))))


### ADD TRAIT DATA
#trait_dat <- read.csv("Data/LG/Species_level.csv", row.names = 1)
# trait_dat <- read.csv("Data/Original_trait_values.csv")

df <- read.csv("Data/data-for-analysis-20261118.csv")
dfpr <- df[df$island=="PR",]

foccols <- c("ss.log.z","thk.log.z","la.log.z","sla.log.z","maxht.z",
             "wd.z","pca1","pca2","pca1_all","pca2_all","pca1_old",
             "fcover_51_raw", "fcover_00_raw")

dat <- cbind(dat, dfpr[match(dat$species, dfpr$sp_code), foccols])

dat$pop1 <- paste(dat$species, dat$pop1, sep='-')
dat$pop2 <- paste(dat$species, dat$pop2, sep='-')


###########################
### Community-level models

# Remove species with fewer than N pairwise comparisons
sort(table(dat$species))

Nremove <- 4 # 1 for keeping all species
dat2 <- dat[dat$species %in% names(table(dat$species))[table(dat$species) >= Nremove],]

table(dat2$species)

plot((dat2$geo_dist_log.z), dat2$fst_lin.z)


### First, we test if different resistance surfaces explain pairwise genetic differences among populations better than geographic distance along. We test resistance (connectivity) based on cost surfaces generated by suitable climate/soil conditions, forest cover in 1951, and a combined metric of habitat suitability + forest cover.

### GEO DIST ONLY MODEL
model_A <- lmerTest::lmer(fst_lin ~ geo_dist_log.z + 
                            (1 | species) +
                            (1 | pop1) + (1 | pop2),
                          REML = FALSE, data = dat2)

### HABITAT SUITABILITY ONLY
model_B <- lmerTest::lmer(fst_lin ~ geo_dist_log.z + 
                             cosDistsdm.z +
                             (1 | species) +
                             (1 | pop1) + (1 | pop2),
                           REML = FALSE, data = dat2)

### FOREST COVER ONLY
model_C <- lmerTest::lmer(fst_lin ~ geo_dist_log.z +
                             cosDistf51.z +
                            (1 | species) +
                            (1 | pop1) + (1 | pop2),
                          REML = FALSE, data = dat2)

### HABITAT SUITABILITY + FOREST COVER
model_D <- lmerTest::lmer(fst_lin ~ geo_dist_log.z + 
                             cosDisth51.z +
                             (1 | species) +
                             (1 | pop1) + (1 | pop2),
                           REML = FALSE, data = dat2)

summary(model_A)
summary(model_B)
summary(model_C)
summary(model_D)

anova(model_A, model_B)
anova(model_A, model_C)
anova(model_A, model_D)

AIC(model_A, model_B, model_C, model_D) - min(AIC(model_A, model_B, model_C, model_D)[,2])

x <- anova(model_A, 
           model_B,
           model_C,
           model_D)

x$deltaAIC <- x$AIC-min(x$AIC)
x

round(MuMIn::r.squaredGLMM(model_A), 3)
round(MuMIn::r.squaredGLMM(model_Dc), 3)

### Based on AIC, including Least Cost Distance (LCD, based on a combination of forest cover in 1951 and habitat suitability) explains pairwise population genetic distance better than geographic distance alone. We do get only slightly worse results if LCD is based on only forest cover and again slightly worse if it is only based on habitat suitability. Notably, the geographic distance term does have a statistically significant effect in the geo-only model and, as a fixed effect, it explains only 0.8% of the variation (26% is explained by random effects). When we include the LCD, that term is significantly positively related to genetic distance, and the fixed (random) terms of the model explain 2.5% (31%) of the variation in pairwise genetic differences.

### Next, we see if adding pairwise climate and/or soil differences at each sampling location further improves the model fit. These models test for evidence of e.g. local adaptation / genetic differentiation is associated with pairwise differences between sites as opposed to the connectivity of sites. We build on the best selected model from above and test inclusion of climate-only, soil-only, or a distance metric including both climate and soil differences.

model_Dc_clim <- lmerTest::lmer(fst_lin ~ geo_dist_log.z + cosDisth51.z + clim_dist.z +
                             (1 | species) +
                             (1 | pop1) + (1 | pop2),
                           REML = FALSE, data = dat2)

model_Dc_soil <- lmerTest::lmer(fst_lin ~ geo_dist_log.z + cosDisth51.z + soil_dist.z  +
                                (1 | species) +
                                  (1 | pop1) + (1 | pop2),
                                REML = FALSE, data = dat2)

model_Dc_env <- lmerTest::lmer(fst_lin ~ geo_dist_log.z + cosDisth51.z + env_dist.z  +
                                (1 | species) +
                                  (1 | pop1) + (1 | pop2),
                                REML = FALSE, data = dat2)


xx <- anova(model_Dc, 
            model_Dc_clim, 
            model_Dc_soil, 
            model_Dc_env)

xx$deltaAIC <- xx$AIC - min(xx$AIC)
xx

summary(model_Dc_env)

round(MuMIn::r.squaredGLMM(model_Dc_env), 2)


### Including pairwise environmental differences (considering both climate and soil) further improves the model. Pairs of sites with larger environmental differences tend to have larger genetic differences. Explanatory power of the fixed terms raises to 21% and the full model to 56%.

## 

###########################
### Species-specific models

N_min_pairs <- 7

(focspp <- names(table(dat$species))[table(dat$species) >= N_min_pairs])

species_results <- list()

for(sp in seq_along(focspp)){
  
  focdat <- dat[dat$species == focspp[sp],]
  
  message(paste(focspp[sp], "N =", nrow(focdat)))
  
  # Prep data
  focdat$geo_dist_log.z <- as.vector(scale(log(focdat$geo_dist)))
  focdat$env_dist.z <- as.vector(scale(focdat$env_dist))
  cosDisth51.z <- as.vector(scale(focdat$cosDisth51))
  cosDistf51.z <- as.vector(scale(focdat$cosDistf51))
  cosDistsdm.z <- as.vector(scale(focdat$cosDistsdm))
  
  # Fit models
  model_A <- lmerTest::lmer(fst_lin ~ geo_dist_log.z +
                              (1 | pop1) + (1 | pop2),
                            REML = FALSE, data = focdat)
  
  model_B <- lmerTest::lmer(fst_lin ~ geo_dist_log.z + cosDistsdm.z +
                              (1 | pop1) + (1 | pop2),
                            REML = FALSE, data = focdat)
  
  model_C <- lmerTest::lmer(fst_lin ~ geo_dist_log.z + cosDistf51.z +
                              (1 | pop1) + (1 | pop2),
                            REML = FALSE, data = focdat)
  
  model_D <- lmerTest::lmer(fst_lin ~ geo_dist_log.z + cosDisth51.z +
                              (1 | pop1) + (1 | pop2),
                            REML = FALSE, data = focdat)
  
  
  model_D2 <- lmerTest::lmer(fst_lin ~ geo_dist_log.z + cosDisth51.z + env_dist.z +
                              (1 | pop1) + (1 | pop2),
                            REML = FALSE, data = focdat)
  
  species_results[[sp]] <- list(anova=anova(model_A, model_B, model_C, model_D), 
                                model_A=model_A, 
                                model_B=model_B, 
                                model_C=model_C,
                                model_D=model_D,
                                model_D2=model_D2)
  
  names(species_results)[sp] <- focspp[sp]
  
}

### Look at summary of individual models
lapply(species_results, function(x) x$anova)


modelD_res <- as.data.frame(do.call(rbind, lapply(species_results, function(x) fixef(x$model_D))))

plot(modelD_res$geo_dist_log.z,
         dat$pca1_all[match(rownames(modelD_res), dat$species)])
cor.test(modelD_res$geo_dist_log.z,
         dat$pca1_all[match(rownames(modelD_res), dat$species)])

plot(modelD_res$cosDisth51.z,
     dat$pca1_all[match(rownames(modelD_res), dat$species)])
cor.test(modelD_res$cosDisth51.z,
         dat$pca1_all[match(rownames(modelD_res), dat$species)])

modelD_res <- as.data.frame(do.call(rbind, lapply(species_results, function(x) fixef(x$model_D2))))

plot(modelD_res$env_dist.z,
     dat$pca1_all[match(rownames(modelD_res), dat$species)])
cor.test(modelD_res$env_dist.z,
     dat$pca1_all[match(rownames(modelD_res), dat$species)])


# lapply(species_results, function(x) summary(x$model_B))
lapply(species_results, function(x) summary(x$model_C))

### Look at LRTs for each species
lapply(species_results, function(x) anova(x$model_A, x$model_B))
lapply(species_results, function(x) anova(x$model_B, x$model_C))

rbind(sapply(species_results, function(x) round(anova(x$model_A, 
                                                      x$model_B)$`Pr(>Chisq)`[2], 3)),
      sapply(species_results, function(x) round(anova(x$model_B, 
                                                      x$model_C)$`Pr(>Chisq)`[2], 3)))

round(t(sapply(species_results, function(x) r.squaredGLMM(x$model_A))), 2)
round(t(sapply(species_results, function(x) r.squaredGLMM(x$model_B))), 2)
round(t(sapply(species_results, function(x) r.squaredGLMM(x$model_C))), 2)



###########################
### Trait-based models

dat2$fcover_51_raw.z <- as.vector(scale(dat2$fcover_51_raw))

model_A <- lmer(fst_lin ~ geo_dist_log.z +
                  (1 | species) +
                  (1 | pop1) + (1 | pop2),
                REML = FALSE, data = dat2)

model_Ab <- lmer(fst_lin ~ geo_dist_log.z * ss.log.z +
                  (1 | species) +
                  (1 | pop1) + (1 | pop2),
                REML = FALSE, data = dat2)

model_B <- lmer(fst_lin ~ geo_dist_log.z + env_dist.z +
                  (1 | species) +
                  (1 | pop1) + (1 | pop2),
                REML = FALSE, data = dat2)

model_C <- lmer(fst_lin ~ geo_dist_log.z + env_dist.z + fcover_51_raw.z +
                  (1 | species) +
                  (1 | pop1) + (1 | pop2),
                REML = FALSE, data = dat2)

anova(model_A, model_Ab)

round(rbind(r.squaredGLMM(model_A),
            r.squaredGLMM(model_Ab),
            r.squaredGLMM(model_B),
            r.squaredGLMM(model_C)), 2)

anova(model_A, model_B)
anova(model_B, model_C)



