# Apply the existing QC flag rule to saved PCA scores and logCPM, without fitting a model.
integrated <- "run/integrated/01_QC_batch_confounding"
independent <- "run/independent"
out <- file.path(integrated, "study_QC_flags.csv")
if (file.exists(out)) stop("Choose a fresh run directory before writing QC flags.")
saved <- readRDS(file.path(integrated, "sample_level_logCPM.rds"))

study_flags <- function(dataset, logcpm, metadata, sample_key, geo_sex = FALSE) {
  ids <- metadata[[sample_key]]
  stopifnot(setequal(ids, colnames(logcpm)), all(c("7503", "6192") %in% rownames(logcpm)))
  z1 <- as.numeric(scale(metadata$PC1))
  z2 <- as.numeric(scale(metadata$PC2))
  pearson <- cor(logcpm[, ids])
  diag(pearson) <- NA_real_
  mean_r <- colMeans(pearson, na.rm = TRUE)
  robust_z <- (mean_r - median(mean_r)) / mad(mean_r)
  pca_flag <- abs(z1) > 2 | abs(z2) > 2
  corr_flag <- robust_z < -3
  sex_mismatch <- rep(NA, length(ids))
  if (geo_sex) {
    inferred <- ifelse(logcpm["6192", ids] > logcpm["7503", ids], "male", "female")
    sex_mismatch <- inferred != metadata$sex
  }
  data.frame(dataset = dataset, GEO_ID = metadata$GEO_ID, analysis_sample = ids,
             PC1_z = z1, PC2_z = z2, mean_pearson = mean_r,
             correlation_robust_z = robust_z, pca_flag = pca_flag,
             correlation_flag = corr_flag, GEO_sex_mismatch = sex_mismatch,
             any_flag = pca_flag | corr_flag | sex_mismatch %in% TRUE)
}

new_matrix <- as.matrix(read.csv(file.path(independent, "02_DGE",
                                           "GSE253502_T2D_vs_Control_logcpm_geneid.csv"),
                                 row.names = 1, check.names = FALSE))
new_pca <- read.csv(file.path(independent, "01_QC", "GSE253502_outlier_assessment.csv"))
result <- rbind(
  study_flags("GSE156061", saved$t2d_lc,
              read.csv(file.path(integrated, "PCA_scores_T2D_vs_Control.csv")), "Sample"),
  study_flags("GSE184956", saved$gba_lc,
              read.csv(file.path(integrated, "PCA_scores_GBA_all13.csv")), "GEO_ID", TRUE),
  study_flags("GSE253502", new_matrix, new_pca, "Sample")
)
stopifnot(setequal(result$GEO_ID[result$dataset == "GSE253502" & result$any_flag],
                   new_pca$GEO_ID[new_pca$outlier_flags != "none"]))
write.csv(result, out, row.names = FALSE)
print(result[result$any_flag, ])
