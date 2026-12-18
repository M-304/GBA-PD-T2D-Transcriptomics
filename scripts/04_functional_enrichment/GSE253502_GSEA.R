# =============================================================================
# 06  GSEA for GSE253502 and comparison with the earlier pathway results
#   Same setup as integrated_analysis/scripts/05_GSEA.R:
#     ranking : signed DESeq2 Wald statistic; genes with a non-missing p value
#     sets    : MSigDB v7.5.1 (msigdbr 7.5.1) Hallmark, GO:BP, Reactome, Entrez IDs; the very
#               same gene-set object (integrated_analysis/00_inputs/MSigDB_v7.5.1_H_GOBP_REACTOME_entrez.rds)
#     params  : fgsea multilevel, minSize 15, maxSize 500, eps 0, seed 42, BH within collection
# =============================================================================
source("scripts/01_preprocessing/GSE253502_settings.R")
suppressPackageStartupMessages({ library(fgsea); library(data.table) })
gs_all <- readRDS(gene_sets_rds)

x <- as.data.table(read.csv("results/differential_expression/independent_t2d_deseq2.csv.gz")); x[, GeneId := as.character(GeneId)]
stopifnot(!any(duplicated(x$GeneId)))
x <- x[!is.na(stat) & !is.na(pvalue)]
r <- sort(setNames(x$stat, x$GeneId), decreasing = TRUE)
fwrite(data.table(GeneId = names(r), GeneSymbol = sym_of(names(r)), stat = r), paste0(dir_gsea, project, "_ranked_genes.rnk.tsv"), sep = "\t")
res <- rbindlist(lapply(names(gs_all), function(col) {
  set.seed(42)
  f <- suppressWarnings(fgsea(gs_all[[col]], r, minSize = 15, maxSize = 500, eps = 0, nproc = 1))
  f$collection <- col
  f$leadingEdge_symbols <- sapply(f$leadingEdge, function(le) paste(sym_of(le), collapse = ";"))
  f$leadingEdge_n <- lengths(f$leadingEdge); f$leadingEdge <- sapply(f$leadingEdge, paste, collapse = ";")
  f }))
res[, comparison := "T2D_GSE253502"]
setcolorder(res, c("comparison", "collection", "pathway", "size", "ES", "NES", "pval", "padj", "log2err", "leadingEdge_n", "leadingEdge_symbols", "leadingEdge"))
res <- res[order(collection, pval)]
fwrite(res, paste0(dir_gsea, project, "_GSEA_all_results.csv"))
cnt <- res[, .(tested = .N, padj05 = sum(padj < 0.05, na.rm = TRUE), padj05_up = sum(padj < 0.05 & NES > 0, na.rm = TRUE),
               padj05_down = sum(padj < 0.05 & NES < 0, na.rm = TRUE)), by = collection]
fwrite(cnt, paste0(dir_gsea, project, "_GSEA_summary_counts.csv")); print(cnt)
saveRDS(r, paste0(dir_gsea, project, "_GSEA_rank.rds"))

