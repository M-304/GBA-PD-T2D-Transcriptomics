# =============================================================================
# Carrier_vs_Control : differential gene expression (DESeq2)
# Dataset: GSE184956 (monocyte-derived macrophages; GBA carriers, GBA-PD, controls)
#
# Uses the same Wald-test design and count filter as the legacy T2D and PD models.
# Run from the repository root.
# Positive log2FoldChange = higher expression in Carrier than in Control.
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(dplyr)
  library(tidyr)
})

#---------------------------------------------- parameters -----------------------------------------------
path_input_data    <- 'data/local/'
path_annotation    <- 'data/local/'
path_comparison    <- 'run/carrier/GBA_carrier_vs_control/'
path_datasets      <- paste0(path_comparison, 'datasets/')
path_output_raw    <- paste0(path_comparison, 'output_raw/')
path_output_report <- paste0(path_comparison, 'output_report/')
project     <- 'Carrier_vs_Control'
condition_1 <- 'Carrier'     # numerator: positive log2FC = higher in this group
condition_2 <- 'Control'     # denominator / reference group
cutoff_fdr   <- 0.05            # unchanged from the reference DGE scripts
cutoff_logFC <- 0.585

for (p in c(path_datasets, path_output_raw, path_output_report)) dir.create(p, recursive = TRUE, showWarnings = FALSE)

#---------------------------------------------- import ---------------------------------------------------
counts <- read.delim(paste0(path_input_data, "GSE184956_raw_counts_GRCh38.p13_NCBI.tsv.gz"),
                     header = TRUE, check.names = FALSE)
master_group <- read.delim("data/metadata/GSE184956_group.tsv", header = TRUE, check.names = FALSE)
geo_annot    <- read.delim(paste0(path_annotation, "GSE184956_GEO_sample_annotation.tsv"),
                           header = TRUE, check.names = FALSE)

#---------------------------------------------- validation -----------------------------------------------
stopifnot(setequal(colnames(counts)[-1], master_group$GEO_ID))       # same samples in both files
stopifnot(!any(duplicated(colnames(counts))), !any(duplicated(master_group$GEO_ID)))
stopifnot(!any(duplicated(counts$GeneID)), !any(is.na(counts$GeneID)))
stopifnot(!any(is.na(counts[, -1])), all(counts[, -1] >= 0), all(counts[, -1] == round(counts[, -1])))
chk <- merge(master_group, geo_annot, by = "GEO_ID")
stopifnot(nrow(chk) == nrow(master_group), all(chk$Condition == chk$Condition_groupfile))  # group file agrees with GEO

#------------- sample selection: Carrier samples first, then Control (as in the PD reference script) -----
Cond1_samples <- master_group$GEO_ID[master_group$Condition == condition_1]
Cond2_samples <- master_group$GEO_ID[master_group$Condition == condition_2]
selected_samples <- c(Cond1_samples, Cond2_samples)

cts_out <- counts[, c("GeneID", selected_samples)]
colnames(cts_out) <- c("GeneID", paste0("Sample_", seq_along(selected_samples)))
write.table(cts_out, paste0(path_datasets, project, "_raw_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

sample_metadata <- data.frame(
  Sample    = paste0("Sample_", seq_along(selected_samples)),
  GEO_ID    = selected_samples,
  Condition = c(rep(condition_1, length(Cond1_samples)), rep(condition_2, length(Cond2_samples)))
)
write.table(sample_metadata, paste0(path_datasets, project, "_group.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Covariates available on GEO (recorded only; the design stays ~ Condition as in the reference scripts)
covariates <- merge(sample_metadata, geo_annot[, c("GEO_ID", "GEO_title", "sex", "age", "GBA_mutation", "zygosity")],
                    by = "GEO_ID", sort = FALSE)
covariates <- covariates[match(sample_metadata$Sample, covariates$Sample), ]
write.csv(covariates, paste0(path_datasets, project, "_sample_covariates.csv"), row.names = FALSE)

#---------------------------------------Group file and annotation file--------------------------------------
group <- read.delim(paste0(path_datasets, project, '_group.tsv'), header = TRUE, check.names = FALSE, row.names = 1)
group$Condition <- factor(group$Condition, levels = c(condition_2, condition_1))

annotation <- read.delim(paste0(path_input_data, "Human.GRCh38.p13.annot.tsv"), header = TRUE, check.names = FALSE)
colnames(annotation)[colnames(annotation) == "Symbol"] <- "GeneSymbol"
gene_annotation <- annotation[, 1:2]

#-----------------------------------------dds----------------------------------------------------------
cts <- read.delim(paste0(path_datasets, project, "_raw_counts.tsv"), row.names = 1, header = TRUE, check.names = FALSE)

stopifnot(ncol(cts) == nrow(group))               # To validate
stopifnot(all(rownames(group) == colnames(cts)))  # To validate
dds <- DESeqDataSetFromMatrix(countData = cts, colData = group, design = ~ Condition)
n_genes_before <- nrow(dds)
keep <- rowSums(counts(dds)) >= 10                # same filter as the reference scripts
dds <- dds[keep, ]
n_genes_after <- nrow(dds)

#---------------------------------------------------logcpm------------------------------------------------------
y <- DGEList(counts = counts(dds), group = factor(group$Condition)) %>% calcNormFactors()
logcpm <- cpm(y, log = TRUE)   # gene IDs as row names (some symbols map to more than one GeneID)

row_name <- data.frame(GeneID = row.names(logcpm)) %>% merge(gene_annotation, by = "GeneID")
row_name <- row_name[order(row_name$GeneID), ]
n_dup_symbols <- sum(duplicated(row_name$GeneSymbol))
dup_symbols   <- unique(row_name$GeneSymbol[duplicated(row_name$GeneSymbol)])

logcpm <- logcpm[order(rownames(logcpm)), ]
stopifnot(identical(as.character(row_name$GeneID), rownames(logcpm)))

write.csv(logcpm, paste0(path_output_raw, project, '_logcpm_geneid.csv'))   # input for PCA (gene IDs)

logcpm_z <- t(scale(t(logcpm)))
write.csv(logcpm_z, paste0(path_output_raw, project, '_heatmap.csv'))      # input for heatmap (gene IDs)

logcpm_sym <- logcpm
row.names(logcpm_sym) <- row_name$GeneSymbol
write.csv(logcpm_sym, paste0(path_output_raw, project, '_logcpm.csv'))      # same as reference (symbols)

#--------------------------------------------Differential expressed genes-------------------------------
dds <- DESeq(dds)
res <- results(dds, contrast = c('Condition', condition_1, condition_2))   # default alpha (0.1) for independent filtering, as in the reference
summary(res)
res <- as.data.frame(res)
res$GeneId <- row.names(res)
res$GeneSymbol <- row_name$GeneSymbol[match(res$GeneId, row_name$GeneID)]
res <- res[, c("GeneId", "GeneSymbol", setdiff(colnames(res), c("GeneId", "GeneSymbol")))]

# DEG call: padj < 0.05 and |log2FC| >= 0.585
res$change <- ifelse(res$padj < cutoff_fdr & res$log2FoldChange >=  cutoff_logFC, 'Up',
              ifelse(res$padj < cutoff_fdr & res$log2FoldChange <= -cutoff_logFC, 'Down', 'NS'))

write.csv(res, paste0(path_output_raw, project, '_deseq2.csv'), row.names = FALSE)   # all tested genes
res_diff <- subset(res, change == 'Up' | change == 'Down')
write.csv(res_diff, paste0(path_output_raw, project, '_diff.csv'), row.names = FALSE)

#---------------------------------------------QC summary----------------------------------------------
lib <- colSums(cts)
qc <- data.frame(
  metric = c('samples_condition_1', 'samples_condition_2', 'genes_in_count_matrix',
             'genes_after_filter_rowSums_ge_10', 'duplicated_symbols_after_filter',
             'genes_padj_NA_total', 'genes_padj_NA_independent_filtering_or_low_count',
             'genes_pvalue_NA_cooks_outlier', 'independent_filtering_threshold_baseMean',
             'min_library_size', 'max_library_size'),
  value = c(sum(group$Condition == condition_1), sum(group$Condition == condition_2),
            n_genes_before, n_genes_after, n_dup_symbols,
            sum(is.na(res$padj)), sum(is.na(res$padj) & !is.na(res$pvalue)),
            sum(is.na(res$pvalue) & res$baseMean > 0),
            round(as.numeric(metadata(results(dds, contrast = c('Condition', condition_1, condition_2)))$filterThreshold), 3),
            min(lib), max(lib)))
write.csv(qc, paste0(path_output_raw, project, '_QC_summary.csv'), row.names = FALSE)
write.csv(data.frame(Sample = colnames(dds), GEO_ID = sample_metadata$GEO_ID, Condition = group$Condition,
                     library_size = lib[colnames(dds)], DESeq2_size_factor = round(sizeFactors(dds), 4),
                     TMM_norm_factor = round(y$samples$norm.factors, 4)),
          paste0(path_output_raw, project, '_sample_QC.csv'), row.names = FALSE)
print(qc)
if (length(dup_symbols)) message("Symbols mapped by more than one GeneID: ", paste(dup_symbols, collapse = ", "))

writeLines(capture.output(sessionInfo()), paste0(path_output_raw, project, '_sessionInfo.txt'))
