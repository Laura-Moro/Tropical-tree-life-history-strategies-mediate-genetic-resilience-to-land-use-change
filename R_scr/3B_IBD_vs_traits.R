library(corrplot)        

#### IBD versus traits ####
# Load files
ibd <- read.csv("Data/IBD_across_islands-20261118.csv")
df <- read.csv("Data/data-for-analysis-20261118.csv")

# Rank IBD slope
ibd$rank <- rank(ibd$Slope)

# Merge trait data to to IBD
ibd$pca1 <- df$pca1[match(ibd$sp_code, df$sp_code)]
ibd$pca1_all <- df$pca1_all[match(ibd$sp_code, df$sp_code)]
ibd$pca1_old <- df$pca1_old[match(ibd$sp_code, df$sp_code)]
ibd$pca1_old2 <- df$pca1_old2[match(ibd$sp_code, df$sp_code)]
ibd$pca2 <- df$pca2[match(ibd$sp_code, df$sp_code)]
ibd$pca2_all <- df$pca2_all[match(ibd$sp_code, df$sp_code)]
ibd$ss.log.z <- df$ss.log.z[match(ibd$sp_code, df$sp_code)]
ibd$thk.log.z <- df$thk.log.z[match(ibd$sp_code, df$sp_code)]
ibd$la.log.z <- df$la.log.z[match(ibd$sp_code, df$sp_code)]
ibd$sla.log.z <- df$sla.log.z[match(ibd$sp_code, df$sp_code)]
ibd$maxht.z <- df$maxht.z[match(ibd$sp_code, df$sp_code)]
ibd$wd.z <- df$wd.z[match(ibd$sp_code, df$sp_code)]


# ---------------------------------------------------------------------------
# Subset the data to keep only sites/populations with more than 1 or more
# than 2 islands, respectively. 
# ---------------------------------------------------------------------------
pops <- read.csv("Data/PopGen_stats_islands.csv")
n_islands <- aggregate(Island ~ sp_code,
          data = pops,
          FUN = function(x) length(unique(x)))
ibd$N_Islands <- n_islands$Island[match(ibd$sp_code,n_islands$sp_code)]
ibd$N_Islands[is.na(ibd$N_Islands)] <- 1

ibd_2 <- ibd[ibd$N_Islands > 1, ]
ibd_3 <- ibd[ibd$N_Islands > 2, ]

# ---------------------------------------------------------------------------
# Spearman correlations between Slope_maf and columns 24:30, using ibd_2
# (N_Islands > 1). For each column i, store the correlation estimate (rho)
# and p-value in vectors indexed by k.
# ---------------------------------------------------------------------------
slope_p.value_2 <- NULL
slope_estimate_2 <- NULL

foccols <- c("ss.log.z","thk.log.z","la.log.z","sla.log.z","maxht.z","wd.z",
             "pca1","pca2","pca1_all","pca2_all","pca1_old","pca1_old2")

for (i in seq_along(foccols)) {
  cor <- cor.test(ibd_2$Slope, ibd_2[, foccols[i]], method = 'spearman')
  slope_estimate_2[i] <- cor$estimate   # Spearman's rho
  slope_p.value_2[i] <- cor$p.value     # associated p-value
}

# ---------------------------------------------------------------------------
# Same as above, but using ibd_3 (N_Islands > 2).
# ---------------------------------------------------------------------------
slope_p.value_3 <- NULL
slope_estimate_3 <- NULL

for (i in seq_along(foccols)) {
  cor <- cor.test(ibd_3$Slope, ibd_3[, foccols[i]], method = 'spearman')
  slope_estimate_3[i] <- cor$estimate
  slope_p.value_3[i] <- cor$p.value
}

# ---------------------------------------------------------------------------
# Same procedure, but correlating Fst_maf_mean (instead of Slope_maf)
# against columns 24:30, using ibd_2 (N_Islands > 1).
# ---------------------------------------------------------------------------
Fst_p.value_2 <- NULL
Fst_estimate_2 <- NULL

for (i in seq_along(foccols)) {
  cor <- cor.test(ibd_2$mean_fst, ibd_2[, foccols[i]], method = 'spearman')
  Fst_estimate_2[i] <- cor$estimate
  Fst_p.value_2[i] <- cor$p.value
}

# ---------------------------------------------------------------------------
# Same as above, but using ibd_3 (N_Islands > 2).
# ---------------------------------------------------------------------------
Fst_p.value_3 <- NULL
Fst_estimate_3 <- NULL

for (i in seq_along(foccols)) {
  cor <- cor.test(ibd_3$mean_fst, ibd_3[, foccols[i]], method = 'spearman')
  Fst_estimate_3[i] <- cor$estimate
  Fst_p.value_3[i] <- cor$p.value
}

# ---------------------------------------------------------------------------
# Combine all four sets of correlation estimates (rho) into one matrix.
# Rows = the variables in columns 24:30 of ibd; columns = each
# combination of response variable (Slope_maf / Fst_maf_mean) and island
# threshold (>1 / >2).
# ---------------------------------------------------------------------------
cor_estimate <- as.matrix(cbind(slope_estimate_2, slope_estimate_3,
                                Fst_estimate_2, Fst_estimate_3))
rownames(cor_estimate) <- foccols
colnames(cor_estimate) <- c('IBD_2_islands', 'IBD_3_islands',
                            'Fst_2_islands', 'Fst_3_islands')

# ---------------------------------------------------------------------------
# Same layout as cor_estimate, but storing the corresponding p-values
# instead of the correlation estimates.
# ---------------------------------------------------------------------------
cor_pvalues <- as.matrix(cbind(slope_p.value_2, slope_p.value_3,
                               Fst_p.value_2, Fst_p.value_3))
rownames(cor_pvalues) <- foccols
colnames(cor_pvalues) <- c('IBD_2_islands', 'IBD_3_islands',
                           'Fst_2_islands', 'Fst_3_islands')

# ---------------------------------------------------------------------------
# Plot the correlation matrix as a corrplot, using p-values to mark
# significance.
#   - insig = 'label_sig'  -> non-significant cells are left blank/hidden,
#                              significant ones are flagged with sig symbols
#   - method = "circle"    -> circle size/color encodes correlation strength
#   - pch.cex / pch.col    -> size and color of the significance symbols
#   - addgrid.col          -> color of the grid lines between cells
#   - type = 'full'        -> display the full matrix (not just upper/lower
#                              triangle)
#   - diag = TRUE          -> include the diagonal
#   - sig.level            -> significance thresholds (0.001, 0.01, 0.05)
#                              used to determine number of sig. symbols
#   - tl.col/tl.srt/tl.cex -> text label color, rotation angle, and size
#                              for row/column labels
# ---------------------------------------------------------------------------
corrplot(cor_estimate,
         p.mat = cor_pvalues,
         insig = 'label_sig',
         method = "circle",
         pch.cex = .7,
         pch.col = "gray0",
         addgrid.col = "gray",
         type = 'full', diag = T, sig.level = c(0.001, 0.01, 0.05),
         tl.col = 'black', tl.srt = 45, tl.cex = 0.7)

# ---------------------------------------------------------------------------
# Plot IBD rank versus traits for species occurring on > 1 island
# ---------------------------------------------------------------------------

# Build a 10-step color gradient from dark green to light green
cols <- colorRampPalette(c("darkgreen", "lightgreen"))(10)

# Map PC1 values to colors
# Bin PC1 into 10 equal-width intervals and get, for each row, which bin
# (1-10) it falls into; this index is used to pick a color from 'cols'
col_index <- cut(ibd_2$pca1_all, breaks = 10, labels = FALSE)

# Plot IBD rank versus traits (PC1) with colored points
# Each point's color reflects its PC1 value (dark green = low, light green = high)
plot(ibd_2$pca1_all, ibd_2$rank,
     col = cols[col_index],
     pch = 16,   # solid filled circle
     cex = 3     # point size
)

# Add regression line
# Fit and overlay a linear regression of rankMaf on PC1
abline(lm(ibd_2$rank ~ ibd_2$pca1_all), lwd = 3)
summary(lm(ibd_2$rank ~ ibd_2$pca1_all))


# ---------------------------------------------------------------------------
# Plot IBD rank versus traits species occurring on > 1 island
# ---------------------------------------------------------------------------

# Rebuild the same 10-step color gradient (recomputed here, though it's
# identical to 'cols' above since the palette/breaks count don't change)
cols <- colorRampPalette(c("darkgreen", "lightgreen"))(10)

# Map PC1 values (for ibd_3 this time) to color bins
col_index <- cut(ibd_3$pca1_all, breaks = 10, labels = FALSE)

# Plot IBD rank versus traits (PC1) with colored points, for ibd_3
plot(ibd_3$pca1_all, ibd_3$rank,
     col = cols[col_index],
     pch = 16,
     cex = 3
)

# Add regression line
abline(lm(ibd_3$rank ~ ibd_3$pca1_all), lwd = 3)
summary(lm(ibd_3$rank ~ ibd_3$pca1_all))

