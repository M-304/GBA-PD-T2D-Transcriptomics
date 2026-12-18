# =============================================================================
# Shared settings and helpers for integrated_analysis (sourced by every script).
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggrepel)
})

base      <- "run/integrated/"
dir_in    <- paste0(base, "00_inputs/")
dir_qc    <- paste0(base, "01_QC_batch_confounding/")
dir_dge   <- paste0(base, "02_comparative_DGE/")
dir_gsea  <- paste0(base, "03_GSEA/")
dir_ora   <- paste0(base, "04_ORA/")
dir_path  <- paste0(base, "05_comparative_pathways/")
dir_fig   <- paste0(base, "06_final_figures/")
for (d in c(dir_qc, dir_dge, dir_gsea, dir_ora, dir_path, dir_fig)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ---- the four DGE result tables (unchanged originals) --------------------------------------
dge_files <- setNames(
  paste0("results/differential_expression/",
         c("original_t2d", "gba_pd", "carrier_control", "carrier_pd"), "_deseq2.csv.gz"),
  c("T2D_vs_Control", "PD_vs_Control", "Carrier_vs_Control", "Carrier_vs_PD"))
comparisons <- names(dge_files)

# Display labels. Carrier_vs_PD is shown sign-reversed as "GBA-PD vs Carrier" where disease
# direction matters; every such figure says so.
lab <- c(T2D_vs_Control = "T2D vs Control", PD_vs_Control = "GBA-PD vs Control",
         Carrier_vs_Control = "Carrier vs Control", Carrier_vs_PD = "Carrier vs GBA-PD",
         PD_vs_Carrier_rev = "GBA-PD vs Carrier (reversed)")
comp_cols <- c(T2D_vs_Control = "#B2182B", PD_vs_Control = "#2166AC",
               Carrier_vs_Control = "#1B9E77", Carrier_vs_PD = "#7570B3", PD_vs_Carrier_rev = "#7570B3")

# Common final threshold. Missing adjusted p-values are ineligible for DEG calls.
is_deg <- function(padj, lfc, thr = "lfc_0.585") {
  stopifnot(thr == "lfc_0.585")
  !is.na(padj) & is.finite(lfc) & padj < 0.05 & abs(lfc) >= 0.585
}

read_dge <- function(comp) {
  x <- read.csv(dge_files[[comp]], check.names = FALSE)
  x$GeneId <- as.character(x$GeneId)
  x
}

# ---- sample-level data ----------------------------------------------------------------------
annot <- read.delim("data/local/Human.GRCh38.p13.annot.tsv", check.names = FALSE)[, c("GeneID", "Symbol", "Description", "GeneType")]
annot$GeneID <- as.character(annot$GeneID)

gba_counts <- function() {
  x <- read.delim("data/local/GSE184956_raw_counts_GRCh38.p13_NCBI.tsv.gz", check.names = FALSE)
  m <- as.matrix(x[, -1]); rownames(m) <- as.character(x$GeneID); m
}
gba_meta <- function() {
  g <- read.delim("data/metadata/GSE184956_group.tsv")
  a <- read.delim("data/local/GSE184956_GEO_sample_annotation.tsv")
  m <- merge(g, a[, c("GEO_ID", "GEO_title", "sex", "age", "GBA_mutation")], by = "GEO_ID")
  m$Condition <- factor(m$Condition, levels = c("Control", "Carrier", "PD"))
  m[order(m$Condition, m$GEO_ID), ]
}
t2d_counts <- function() {
  x <- read.csv("run/legacy/T2D/datasets/GSE156061_raw_counts_cleaned.csv", row.names = 1, check.names = FALSE)
  m <- as.matrix(x); rownames(m) <- as.character(rownames(x)); m
}
t2d_meta <- function() {
  g <- read.csv("data/metadata/GSE156061_group.csv")
  a <- read.delim("data/metadata/GSE156061_GEO_sample_annotation.tsv")
  m <- merge(g, a[, c("Sample", "GEO_title", "library_description")], by = "Sample")
  m$Condition <- factor(m$Condition, levels = c("Control", "T2D"))
  m[order(m$Condition, as.numeric(sub("Sample_", "", m$Sample))), ]
}
# TMM logCPM as in the reference pipeline (genes with rowSums >= 10 within the sample set)
logcpm_tmm <- function(m) {
  m <- m[rowSums(m) >= 10, , drop = FALSE]
  y <- edgeR::calcNormFactors(edgeR::DGEList(counts = m))
  edgeR::cpm(y, log = TRUE)
}
sym_of <- function(ids) annot$Symbol[match(as.character(ids), annot$GeneID)]

save_plot <- function(p, file_stem, width, height) {
  ggsave(paste0(file_stem, ".pdf"), p, width = width, height = height)
  ggsave(paste0(file_stem, ".png"), p, width = width, height = height, dpi = 200)
}
theme_proj <- function() theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
set.seed(42)
