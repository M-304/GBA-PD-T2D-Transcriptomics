# =============================================================================
# 02  DESeq2: T2D vs Control in GSE253502 (CD14+ monocytes)
#   DESeq2 and edgeR settings are shared with the other within-study contrasts:
#   rowSums(counts) >= 10 filter, DESeq2 Wald test with design ~ Condition, default
#   results() settings (independent filtering, Cook's cutoff), BH-adjusted p values,
#   edgeR TMM logCPM for PCA and heatmaps. No sample removed, no batch correction.
#   Positive log2FoldChange = higher in T2D.
#   DEG list uses the common inclusive effect-size threshold.
# =============================================================================
source("scripts/01_preprocessing/GSE253502_settings.R")
suppressPackageStartupMessages({ library(DESeq2); library(edgeR) })

group <- read.csv(paste0(dir_ds, "GSE253502_group.csv"), row.names = 1, check.names = FALSE)
group$Condition <- factor(group$Condition, levels = c(condition_2, condition_1))
cts <- read.csv(paste0(dir_ds, "GSE253502_raw_counts_cleaned.csv"), row.names = 1, check.names = FALSE)
stopifnot(ncol(cts) == nrow(group), all(rownames(group) == colnames(cts)))   # same samples, same order

dds <- DESeqDataSetFromMatrix(countData = cts, colData = group, design = ~ Condition)
n_genes_before <- nrow(dds)
dds <- dds[rowSums(counts(dds)) >= 10, ]
n_genes_after <- nrow(dds)

# TMM logCPM (edgeR), gene IDs as row names
y <- DGEList(counts = counts(dds), group = group$Condition) |> calcNormFactors()
logcpm <- cpm(y, log = TRUE)
write.csv(logcpm, paste0(dir_dge, project, "_logcpm_geneid.csv"))

dds <- DESeq(dds)
res <- results(dds, contrast = c("Condition", condition_1, condition_2))
filt_thr <- metadata(res)$filterThreshold
res <- as.data.frame(res)
res$GeneId <- rownames(res)
res$GeneSymbol <- sym_of(res$GeneId)
res <- res[, c("GeneId", "GeneSymbol", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
res$change <- ifelse(is_deg(res$padj, res$log2FoldChange, cutoff_lfc_common),
                     ifelse(res$log2FoldChange > 0, "Up", "Down"), "NS")
write.csv(res, paste0(dir_dge, project, "_deseq2.csv"), row.names = FALSE)
deg <- res[res$change != "NS", ]
write.csv(deg[order(deg$padj), ], paste0(dir_dge, project, "_diff.csv"), row.names = FALSE)

lib <- colSums(cts)
qc <- data.frame(metric = c("samples_T2D", "samples_Control", "genes_in_count_matrix", "genes_after_filter_rowSums_ge_10",
                            "genes_padj_NA_total", "genes_padj_NA_low_count_filter", "genes_pvalue_NA_cooks_outlier",
                            "independent_filtering_threshold_baseMean", "min_library_size", "max_library_size"),
                 value = c(sum(group$Condition == "T2D"), sum(group$Condition == "Control"), n_genes_before, n_genes_after,
                           sum(is.na(res$padj)), sum(is.na(res$padj) & !is.na(res$pvalue)), sum(is.na(res$pvalue) & res$baseMean > 0),
                           round(as.numeric(filt_thr), 3), min(lib), max(lib)))
write.csv(qc, paste0(dir_dge, project, "_QC_summary.csv"), row.names = FALSE)
write.csv(data.frame(Sample = colnames(dds), GEO_ID = group$GEO_ID, Condition = group$Condition, library_size = lib[colnames(dds)],
                     DESeq2_size_factor = round(sizeFactors(dds), 4), TMM_norm_factor = round(y$samples$norm.factors, 4)),
          paste0(dir_dge, project, "_sample_QC.csv"), row.names = FALSE)
saveRDS(dds, paste0(dir_dge, project, "_dds.rds"))
writeLines(capture.output(sessionInfo()), paste0(dir_dge, project, "_sessionInfo.txt"))
print(qc)
