# =============================================================================
# 05  Ranked GSEA (fgsea) for all four comparisons with one consistent setup.
#   ranking : signed DESeq2 Wald statistic from the original (unchanged) DGE tables
#   genes   : all tested genes with a non-missing p-value (removes Cook's-outlier and all-zero
#             genes, whose statistic is unreliable); NOT restricted to DEGs. Entrez GeneIDs are
#             unique in every table, so no duplicate handling was needed (checked below).
#   sets    : MSigDB v7.5.1 (msigdbr 7.5.1): Hallmark (H), GO Biological Process (C5 GO:BP),
#             Reactome (C2 CP:REACTOME); Entrez IDs.
#   params  : minSize 15, maxSize 500, eps 0 (exact small p-values), fgsea multilevel, seed 42,
#             BH adjustment within each comparison x collection. Significant: padj < 0.05.
# =============================================================================
source("scripts/01_preprocessing/integrated_settings.R")
suppressPackageStartupMessages({ library(fgsea); library(data.table) })
gs_all <- readRDS("data/local/MSigDB_v7.5.1_H_GOBP_REACTOME_entrez.rds")

rank_info <- list(); res_all <- list(); ranks <- list()
for (cp in comparisons) {
  x <- read_dge(cp)
  stopifnot(!any(duplicated(x$GeneId)))
  x <- x[!is.na(x$stat) & !is.na(x$pvalue), ]
  r <- setNames(x$stat, x$GeneId); r <- sort(r, decreasing = TRUE)
  ranks[[cp]] <- r
  write.table(data.frame(GeneId = names(r), GeneSymbol = sym_of(names(r)), stat = r), paste0(dir_gsea, cp, "_ranked_genes.rnk.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  rank_info[[cp]] <- data.frame(comparison = cp, genes_in_table = nrow(read_dge(cp)), genes_ranked = length(r),
                                removed_pvalue_NA = nrow(read_dge(cp)) - length(r), tied_values = sum(duplicated(r)))
  for (col in names(gs_all)) {
    set.seed(42)
    f <- suppressWarnings(fgsea(gs_all[[col]], r, minSize = 15, maxSize = 500, eps = 0, nproc = 1))
    f$collection <- col; f$comparison <- cp
    f$leadingEdge_symbols <- sapply(f$leadingEdge, function(le) paste(sym_of(le), collapse = ";"))
    f$leadingEdge_n <- lengths(f$leadingEdge)
    f$leadingEdge <- sapply(f$leadingEdge, paste, collapse = ";")
    res_all[[paste(cp, col)]] <- f
    message(cp, " ", col, ": ", nrow(f), " sets tested, ", sum(f$padj < 0.05, na.rm = TRUE), " padj<0.05")
  }
}
res <- rbindlist(res_all)
setcolorder(res, c("comparison", "collection", "pathway", "size", "ES", "NES", "pval", "padj", "log2err", "leadingEdge_n", "leadingEdge_symbols", "leadingEdge"))
res <- res[order(comparison, collection, pval)]
fwrite(res, paste0(dir_gsea, "GSEA_all_results.csv"))
for (cp in comparisons) fwrite(res[comparison == cp], paste0(dir_gsea, cp, "_GSEA_results.csv"))
summ <- res[, .(tested = .N, padj05 = sum(padj < 0.05, na.rm = TRUE), padj05_up = sum(padj < 0.05 & NES > 0, na.rm = TRUE),
                padj05_down = sum(padj < 0.05 & NES < 0, na.rm = TRUE), padj25 = sum(padj < 0.25, na.rm = TRUE)), by = .(comparison, collection)]
fwrite(summ, paste0(dir_gsea, "GSEA_summary_counts.csv"))
fwrite(rbindlist(rank_info), paste0(dir_gsea, "GSEA_ranking_info.csv"))
saveRDS(ranks, paste0(dir_gsea, "GSEA_ranks.rds"))
writeLines(c("Gene sets: msigdbr 7.5.1 = MSigDB v7.5.1 (H, C5 GO:BP, C2 CP:REACTOME), Homo sapiens, Entrez IDs.",
             "msigdbr 7.5.1 (CRAN archive) ships MSigDB v7.5.1 inside the package, giving one consistent version for all three collections.",
             paste("fgsea", packageVersion("fgsea"), "| minSize 15, maxSize 500, eps 0, seed 42, BH within comparison x collection")),
           paste0(dir_gsea, "GSEA_methods_note.txt"))
print(summ)
