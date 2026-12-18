# =============================================================================
# 03  QC: PCA, outlier assessment, marker scores and possible confounding (GSE253502)
#   PCA: prcomp on the TMM logCPM of all genes kept by the DESeq2 filter (centered,
#   not scaled), as in the earlier analyses. Outlier rule:
#   |z| > 2 on PC1 or PC2, mean sample-to-sample Pearson correlation more than 3 MAD
#   below the median, or a sex mismatch (not testable here: GEO gives no sex).
#   Flags are reported only; no sample is removed and no batch correction is applied.
#   Confounding: available covariates are inferred sex, library size, genes detected
#   and the marker scores of integrated_analysis (mean logCPM of each marker set).
# =============================================================================
source("scripts/01_preprocessing/GSE253502_settings.R")

meta   <- read.csv(paste0(dir_ds, "GSE253502_sample_metadata.csv"))
logcpm <- as.matrix(read.csv(paste0(dir_dge, project, "_logcpm_geneid.csv"), row.names = 1, check.names = FALSE))
stopifnot(identical(colnames(logcpm), meta$Sample))
meta$Condition <- factor(meta$Condition, levels = c("Control", "T2D"))
meta$library_size_M <- meta$library_size / 1e6

# ---- marker scores (mean logCPM of each marker set), as integrated_analysis/02 -------------------
sym <- sym_of(rownames(logcpm))
scores_mk <- sapply(markers, function(s) { i <- which(sym %in% s); if (!length(i)) return(rep(NA, ncol(logcpm))); colMeans(logcpm[i, , drop = FALSE]) })
meta <- cbind(meta, scores_mk)

# ---- PCA -----------------------------------------------------------------------------------------
pca <- prcomp(t(logcpm), center = TRUE, scale. = FALSE)
ve  <- 100 * pca$sdev^2 / sum(pca$sdev^2)
sc  <- data.frame(Sample = rownames(pca$x), pca$x[, 1:5])
meta <- merge(meta, sc, by = "Sample", sort = FALSE); meta <- meta[match(colnames(logcpm), meta$Sample), ]
write.csv(data.frame(PC = paste0("PC", 1:10), percent_variance = round(ve[1:10], 2)), paste0(dir_qc, "GSE253502_PCA_variance.csv"), row.names = FALSE)

# ---- outlier rule ----------------------------------------------------------------------------------
z <- function(v) (v - mean(v)) / sd(v)
meta$PC1_z <- round(z(meta$PC1), 2); meta$PC2_z <- round(z(meta$PC2), 2)
cm <- cor(logcpm, method = "pearson")
mean_r <- sapply(colnames(cm), function(s) mean(cm[s, colnames(cm) != s]))
meta$mean_correlation_to_others <- round(mean_r[meta$Sample], 4)
meta$correlation_robust_z <- round((mean_r[meta$Sample] - median(mean_r)) / mad(mean_r), 2)
meta$flag_PCA  <- abs(meta$PC1_z) > 2 | abs(meta$PC2_z) > 2
meta$flag_corr <- meta$correlation_robust_z < -3
meta$outlier_flags <- trimws(paste(ifelse(meta$flag_PCA, "PCA(|z|>2)", ""), ifelse(meta$flag_corr, "low correlation (>3 MAD)", "")))
meta$outlier_flags[meta$outlier_flags == ""] <- "none"
write.csv(meta[, c("Sample", "GEO_ID", "GEO_title", "Condition", "sex_inferred", "library_size_M", "genes_detected", "PC1", "PC2",
                   "PC1_z", "PC2_z", "mean_correlation_to_others", "correlation_robust_z", "outlier_flags")],
          paste0(dir_qc, "GSE253502_outlier_assessment.csv"), row.names = FALSE)
write.csv(meta, paste0(dir_qc, "GSE253502_sample_covariates_marker_scores_PCs.csv"), row.names = FALSE)

# ---- PCA plot (style of the earlier PCA figures: theme_bw, points coloured by group) -------------
meta$sex_shape <- factor(meta$sex_inferred, levels = c("F", "M", "unclear"))
lab_out <- meta[meta$outlier_flags != "none", ]
p <- ggplot(meta, aes(PC1, PC2, color = Condition, shape = sex_shape)) +
  geom_point(size = 2.6) +
  geom_text_repel(data = lab_out, aes(label = paste0(GEO_title, " (", Sample, ")")), size = 2.8, show.legend = FALSE,
                  min.segment.length = 0, seed = 1) +
  scale_color_manual(values = col_cond) + scale_shape_manual(values = c(F = 16, M = 17, unclear = 4), drop = FALSE) +
  coord_fixed() + theme_bw() +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]), shape = "Sex (inferred)", color = NULL,
       title = sprintf("GSE253502 CD14+ monocytes: %d Control, %d T2D", sum(meta$Condition == "Control"), sum(meta$Condition == "T2D")),
       subtitle = "Labelled: samples meeting the outlier rule (reported, not removed)")
save_plot(p, paste0(dir_qc, "GSE253502_PCA"), 6.5, 5)

# ---- covariate associations with PCs (R^2, as Appendix Figure A2) and group balance --------------
vars <- c("Condition", "sex_inferred", "library_size_M", "genes_detected", names(markers))
assoc <- do.call(rbind, lapply(paste0("PC", 1:5), function(pc) do.call(rbind, lapply(vars, function(v) {
  d <- meta[meta$sex_inferred != "unclear" | v != "sex_inferred", ]
  f <- summary(lm(d[[pc]] ~ d[[v]]))
  data.frame(PC = pc, percent_variance = round(ve[as.integer(sub("PC", "", pc))], 1), variable = v,
             R2 = round(f$r.squared, 3), p_value = signif(pf(f$fstatistic[1], f$fstatistic[2], f$fstatistic[3], lower.tail = FALSE), 3))
}))))
write.csv(assoc, paste0(dir_qc, "GSE253502_PC_covariate_associations.csv"), row.names = FALSE)

bal <- data.frame(variable = "sex_inferred (F/M)", test = "Fisher exact",
                  Control = paste(sum(meta$Condition == "Control" & meta$sex_inferred == "F"), sum(meta$Condition == "Control" & meta$sex_inferred == "M"), sep = "/"),
                  T2D = paste(sum(meta$Condition == "T2D" & meta$sex_inferred == "F"), sum(meta$Condition == "T2D" & meta$sex_inferred == "M"), sep = "/"),
                  p_value = signif(fisher.test(table(meta$Condition[meta$sex_inferred != "unclear"], meta$sex_inferred[meta$sex_inferred != "unclear"]))$p.value, 3))
for (v in c("library_size_M", "genes_detected", names(markers))) {
  bal <- rbind(bal, data.frame(variable = v, test = "Wilcoxon (median Control / median T2D)",
                               Control = round(median(meta[[v]][meta$Condition == "Control"]), 2),
                               T2D = round(median(meta[[v]][meta$Condition == "T2D"]), 2),
                               p_value = signif(wilcox.test(meta[[v]] ~ meta$Condition, exact = FALSE)$p.value, 3)))
}
write.csv(bal, paste0(dir_qc, "GSE253502_group_balance_tests.csv"), row.names = FALSE)

cat(sprintf("PC1 %.1f%%, PC2 %.1f%%\n", ve[1], ve[2]))
print(meta[meta$outlier_flags != "none", c("Sample", "GEO_title", "Condition", "PC1_z", "PC2_z", "correlation_robust_z", "outlier_flags")])
print(assoc[assoc$PC %in% c("PC1", "PC2", "PC3") & assoc$p_value < 0.05, ])
print(bal)
