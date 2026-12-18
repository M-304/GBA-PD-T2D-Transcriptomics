# =============================================================================
# Carrier_vs_Control : PCA and outlier assessment
# Adapted from reference_scripts/T2D/T2D_vs_Control_Outliers.R and
# reference_scripts/PD/PD_vs_Control_Outliers.R.
#
# The reference scripts use mmalign::pca / pca_plot / pca_text_plot (Bitbucket package
# djhshih/mmalign). PCA uses base R prcomp() on TMM logCPM of all
# filtered genes, gene IDs as rows; genes centered, not scaled) and drawn with ggplot2
# in the same layout (theme_bw, coord_fixed, 6 x 5 in, "PC1 (xx.x%)" axis labels).
#
# Run after Carrier_vs_Control_DGE.R, from the "results" folder.
# NO samples are removed here: this script only reports potential outliers.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
})

path_comparison <- 'run/carrier/GBA_carrier_vs_control/'
path_datasets   <- paste0(path_comparison, 'datasets/')
path_output_raw <- paste0(path_comparison, 'output_raw/')
path_figures    <- paste0(path_comparison, 'figures/')
dir.create(path_figures, recursive = TRUE, showWarnings = FALSE)
project     <- 'Carrier_vs_Control'
condition_1 <- 'Carrier'
condition_2 <- 'Control'
width  <- 6
height <- 5

#---- read files ---------------------------------------------------------------
input_matrix <- as.matrix(read.csv(paste0(path_output_raw, project, '_logcpm_geneid.csv'),
                                   row.names = 1, check.names = FALSE))   # logCPM with gene IDs
input_group  <- read.csv(paste0(path_datasets, project, '_sample_covariates.csv'))
input_group$Condition <- factor(input_group$Condition, levels = c(condition_1, condition_2))
stopifnot(identical(colnames(input_matrix), input_group$Sample))

#---- PCA ----------------------------------------------------------------------
pc  <- prcomp(t(input_matrix), center = TRUE, scale. = FALSE)
ve  <- 100 * pc$sdev^2 / sum(pc$sdev^2)
scores <- data.frame(input_group, pc$x[, 1:min(5, ncol(pc$x))], check.names = FALSE)
lab_x <- sprintf("PC1 (%.1f%%)", ve[1]); lab_y <- sprintf("PC2 (%.1f%%)", ve[2])

# 1. PCA coloured by condition (as T2D reference: pca_plot(..., aes(color = Condition)))
p1 <- ggplot(scores, aes(PC1, PC2, color = Condition)) +
  geom_point(size = 2) + coord_fixed() + theme_bw() + labs(x = lab_x, y = lab_y)
ggsave(paste0(path_figures, project, '_pca.pdf'), p1, width = width, height = height)

# 2. PCA labelled by sample (as PD reference: pca_text_plot(..., aes(label = Sample)))
p2 <- ggplot(scores, aes(PC1, PC2, label = Sample, color = Condition)) +
  geom_text(size = 3.5, show.legend = FALSE) + geom_point(alpha = 0) +
  scale_x_continuous(expand = expansion(mult = 0.18)) + scale_y_continuous(expand = expansion(mult = 0.08)) +
  coord_fixed() + theme_bw() + labs(x = lab_x, y = lab_y) +
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 2)))
ggsave(paste0(path_figures, project, '_sample_pca.pdf'), p2, width = width, height = height)

# 3. QC view: covariates from GEO (shape = sex, label = GEO title and age)
scores$label <- paste0(scores$Sample, "\n", scores$GEO_title, ", ", scores$age, " y")
p3 <- ggplot(scores, aes(PC1, PC2, color = Condition, shape = sex)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = label), size = 2.6, show.legend = FALSE, min.segment.length = 0, seed = 1) +
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  coord_fixed() + theme_bw() + labs(x = lab_x, y = lab_y, shape = "Sex (GEO)")
ggsave(paste0(path_figures, project, '_pca_covariates.pdf'), p3, width = 7, height = 5.5)

# Scree values
write.csv(data.frame(PC = paste0("PC", seq_along(ve)), percent_variance = round(ve, 2)),
          paste0(path_output_raw, project, '_PCA_variance.csv'), row.names = FALSE)

#---- outlier metrics ------------------------------------------------------------
# (a) PCA: z-score of each sample on PC1 and PC2 across all samples of this comparison
z <- function(v) (v - mean(v)) / sd(v)
scores$PC1_z <- round(z(scores$PC1), 2)
scores$PC2_z <- round(z(scores$PC2), 2)
# distance to the centroid of the sample's own group in the PC1/PC2 plane
cen <- aggregate(cbind(PC1, PC2) ~ Condition, data = scores, FUN = mean)
scores$dist_to_own_group_centroid <- round(sqrt((scores$PC1 - cen$PC1[match(scores$Condition, cen$Condition)])^2 +
                                                (scores$PC2 - cen$PC2[match(scores$Condition, cen$Condition)])^2), 2)
# (b) sample-to-sample Pearson correlation of logCPM
cm <- cor(input_matrix, method = "pearson")
mean_r <- sapply(colnames(cm), function(s) mean(cm[s, colnames(cm) != s]))
scores$mean_correlation_to_others <- round(mean_r[scores$Sample], 4)
med <- median(mean_r); md <- mad(mean_r)
scores$correlation_robust_z <- round((mean_r[scores$Sample] - med) / ifelse(md > 0, md, NA), 2)
# (c) library size and detected genes (from the raw counts of this comparison)
cts <- read.delim(paste0(path_datasets, project, '_raw_counts.tsv'), row.names = 1, check.names = FALSE)
scores$library_size_M   <- round(colSums(cts)[scores$Sample] / 1e6, 2)
scores$genes_detected   <- colSums(cts > 0)[scores$Sample]
# (d) sex check: XIST (GeneID 7503) and RPS4Y1 (GeneID 6192) logCPM versus sex reported on GEO
getg <- function(id) if (id %in% rownames(input_matrix)) round(input_matrix[id, scores$Sample], 2) else NA
scores$XIST_logCPM   <- getg("7503")
scores$RPS4Y1_logCPM <- getg("6192")
scores$sex_from_expression <- ifelse(scores$RPS4Y1_logCPM > scores$XIST_logCPM, "male", "female")
scores$sex_matches_GEO <- scores$sex_from_expression == scores$sex

# Flagging rule (report only, nothing is removed):
#   |PC1 z| > 2 or |PC2 z| > 2, or mean correlation more than 3 MADs below the median,
#   or expression-based sex different from GEO.
reasons <- function(i) {
  r <- c()
  if (abs(scores$PC1_z[i]) > 2) r <- c(r, sprintf("PC1 z = %.2f", scores$PC1_z[i]))
  if (abs(scores$PC2_z[i]) > 2) r <- c(r, sprintf("PC2 z = %.2f", scores$PC2_z[i]))
  if (!is.na(scores$correlation_robust_z[i]) && scores$correlation_robust_z[i] < -3)
    r <- c(r, sprintf("low correlation with other samples (robust z = %.2f)", scores$correlation_robust_z[i]))
  if (isFALSE(scores$sex_matches_GEO[i])) r <- c(r, "expression-based sex differs from GEO")
  if (length(r)) paste(r, collapse = "; ") else ""
}
scores$flag_reason <- sapply(seq_len(nrow(scores)), reasons)
scores$potential_outlier <- scores$flag_reason != ""
out_cols <- c("Sample", "GEO_ID", "GEO_title", "Condition", "sex", "age", "GBA_mutation",
              "PC1", "PC2", "PC3", "PC1_z", "PC2_z", "dist_to_own_group_centroid",
              "mean_correlation_to_others", "correlation_robust_z", "library_size_M", "genes_detected",
              "XIST_logCPM", "RPS4Y1_logCPM", "sex_from_expression", "sex_matches_GEO",
              "potential_outlier", "flag_reason")
scores$PC1 <- round(scores$PC1, 2); scores$PC2 <- round(scores$PC2, 2); scores$PC3 <- round(scores$PC3, 2)
write.csv(scores[, intersect(out_cols, colnames(scores))],
          paste0(path_output_raw, project, '_outlier_assessment.csv'), row.names = FALSE)
write.csv(round(cm, 4), paste0(path_output_raw, project, '_sample_correlation.csv'))

#---- sample clustering figure (1 - Pearson r, average linkage) -------------------
hc <- hclust(as.dist(1 - cm), method = "average")
pdf(paste0(path_figures, project, '_sample_clustering.pdf'), width = 7, height = 5)
par(mar = c(8, 4, 3, 1))
lbl <- paste0(scores$Sample, " (", scores$Condition, ")")[match(hc$labels, scores$Sample)]
plot(hc, labels = lbl, main = paste0(project, ": sample clustering"),
     sub = "distance = 1 - Pearson r of logCPM, average linkage", xlab = "", ylab = "1 - r", cex = 0.8)
dev.off()

print(scores[, c("Sample", "GEO_ID", "Condition", "PC1_z", "PC2_z", "correlation_robust_z",
                 "sex_matches_GEO", "potential_outlier", "flag_reason")])
