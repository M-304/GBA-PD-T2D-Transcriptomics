# =============================================================================
# GSE253502_analysis: shared settings (sourced by every script in this folder)
# Independent T2D dataset GSE253502 (CD14+ monocytes; Zhao et al., Circ Res 2024).
# Run from the repository root. Inputs are under data/ and results/, and outputs go under run/.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggrepel)
})

base      <- "run/independent/"
dir_inp   <- paste0(base, "input_data/")
dir_ds    <- paste0(base, "datasets/")
dir_qc    <- paste0(base, "01_QC/")
dir_dge   <- paste0(base, "02_DGE/")
dir_cmp   <- paste0(base, "03_comparative_DGE/")
dir_gsea  <- paste0(base, "04_GSEA/")
dir_rob   <- paste0(base, "05_robustness/")
for (d in c(dir_inp, dir_ds, dir_qc, dir_dge, dir_cmp, dir_gsea, dir_rob)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

project     <- "GSE253502_T2D_vs_Control"
condition_1 <- "T2D"       # numerator: positive log2FC = higher in T2D
condition_2 <- "Control"   # reference group
cutoff_fdr  <- 0.05
cutoff_lfc_common   <- 0.585   # common threshold of the comparative analysis (|log2FC| >= 0.585)

# Gene annotation: the same NCBI file as the earlier analyses (verified identical by checksum)
annot <- read.delim("data/local/Human.GRCh38.p13.annot.tsv", check.names = FALSE)[, c("GeneID", "Symbol", "Description", "GeneType")]
annot$GeneID <- as.character(annot$GeneID)
sym_of <- function(ids) annot$Symbol[match(as.character(ids), annot$GeneID)]

gene_sets_rds <- "data/local/MSigDB_v7.5.1_H_GOBP_REACTOME_entrez.rds"

# Marker sets: copied unchanged from integrated_analysis/scripts/02_QC_confounding.R
markers <- list(
  Erythrocyte  = c("HBB", "HBA1", "HBA2", "ALAS2", "CA1", "SLC4A1", "HBD"),
  Platelet     = c("PPBP", "PF4", "ITGA2B", "GP9", "GP1BB", "TUBB1"),
  Neutrophil   = c("FCGR3B", "CXCR2", "CSF3R", "FPR2", "MME", "CMTM2"),
  T_cell       = c("CD3E", "CD3D", "CD2", "TRAC", "IL7R"),
  B_cell       = c("MS4A1", "CD79A", "CD79B", "CD19"),
  NK_cell      = c("NKG7", "GNLY", "KLRD1", "PRF1"),
  Monocyte_classical    = c("CD14", "LYZ", "S100A8", "S100A9", "VCAN", "FCN1"),
  Monocyte_nonclassical = c("FCGR3A", "CDKN1C", "LILRB2", "CX3CR1"),
  Macrophage_maturation = c("CD68", "CD163", "MRC1", "APOE", "C1QA", "C1QB", "MSR1"),
  Immediate_early_stress = c("FOS", "FOSB", "JUN", "JUNB", "EGR1", "EGR2", "EGR3", "IER2", "IER3",
                             "DUSP1", "NR4A1", "NR4A2", "ATF3", "KLF2", "KLF6", "ZFP36"))

# 33 immediate-early / handling-sensitive genes: copied unchanged from integrated_analysis/scripts/08_pathway_robustness.R
ieg <- c("FOS", "FOSB", "JUN", "JUNB", "JUND", "EGR1", "EGR2", "EGR3", "IER2", "IER3", "IER5", "DUSP1", "DUSP2", "NR4A1", "NR4A2", "NR4A3",
         "ATF3", "KLF2", "KLF4", "KLF6", "ZFP36", "ZFP36L1", "PPP1R15A", "CCN1", "CCN2", "BTG2", "GADD45B", "SOCS3", "NFKBIA", "NFKBIZ", "TNFAIP3", "CD83", "MYC")

# Colors used in the earlier figures
col_cond <- c(Control = "grey45", T2D = "#B2182B")
comp_cols <- c(T2D_GSE253502 = "#E08214", T2D_GSE156061 = "#B2182B", PD_vs_Control = "#2166AC", Carrier_vs_Control = "#1B9E77")
lab <- c(T2D_GSE253502 = "T2D vs Control (GSE253502, new)", T2D_GSE156061 = "T2D vs Control (GSE156061)",
         PD_vs_Control = "GBA-PD vs Control (GSE184956)", Carrier_vs_Control = "Carrier vs Control (GSE184956)")

save_plot <- function(p, file, w, h) {   # PNG + PDF, as in integrated_analysis
  ggsave(paste0(file, ".png"), p, width = w, height = h, dpi = 300)
  ggsave(paste0(file, ".pdf"), p, width = w, height = h)
}
is_deg <- function(padj, lfc, fc) !is.na(padj) & padj < cutoff_fdr & abs(lfc) >= fc
