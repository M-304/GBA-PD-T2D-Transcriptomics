# =============================================================================
# 06  Over-representation analysis (ORA) of significant DEGs.
#   DEGs     : padj < 0.05 and |log2FC| >= 0.585 (common criterion), split into up / down
#              (and all DEGs together); direction as in each original contrast.
#   sets     : MSigDB v7.5.1 GO Biological Process and Reactome (same files as GSEA), size 15-500.
#   universe : genes with a non-missing padj in that comparison (i.e. tested after independent
#              filtering) that are annotated to at least one set of the collection.
#   test     : hypergeometric (fgsea::fora), BH within comparison x direction x collection.
#   minimum  : a list is analysed only if it has >= 10 annotated genes; otherwise it is reported
#              as not performed. Thresholds are never relaxed.
# =============================================================================
source("scripts/01_preprocessing/integrated_settings.R")
suppressPackageStartupMessages({ library(fgsea); library(data.table) })
gs_all <- readRDS("data/local/MSigDB_v7.5.1_H_GOBP_REACTOME_entrez.rds")[c("GOBP", "REACTOME")]
min_genes <- 10
out <- list(); log <- list()
for (cp in comparisons) {
  x <- read_dge(cp)
  tested <- x$GeneId[!is.na(x$padj)]
  deg <- is_deg(x$padj, x$log2FoldChange, "lfc_0.585")
  lists <- list(up = x$GeneId[deg & x$log2FoldChange > 0], down = x$GeneId[deg & x$log2FoldChange < 0], all = x$GeneId[deg])
  for (col in names(gs_all)) {
    annotated <- unique(unlist(gs_all[[col]]))
    universe <- intersect(tested, annotated)
    for (d in names(lists)) {
      g <- intersect(lists[[d]], universe)
      log[[paste(cp, col, d)]] <- data.frame(comparison = cp, collection = col, direction = d, DEGs = length(lists[[d]]),
                                             DEGs_annotated = length(g), universe = length(universe),
                                             performed = length(g) >= min_genes,
                                             note = ifelse(length(g) >= min_genes, "", sprintf("not performed: fewer than %d annotated DEGs", min_genes)))
      if (length(g) < min_genes) next
      f <- fora(gs_all[[col]], genes = g, universe = universe, minSize = 15, maxSize = 500)
      f$comparison <- cp; f$collection <- col; f$direction <- d; f$n_input <- length(g); f$universe <- length(universe)
      f$overlapGenes_symbols <- sapply(f$overlapGenes, function(z) paste(sym_of(z), collapse = ";"))
      f$overlapGenes <- sapply(f$overlapGenes, paste, collapse = ";")
      out[[paste(cp, col, d)]] <- f
    }
  }
}
res <- rbindlist(out, fill = TRUE)
res[, fold_enrichment := (overlap / n_input) / (size / universe)]
setcolorder(res, c("comparison", "collection", "direction", "pathway", "overlap", "size", "n_input", "universe", "fold_enrichment", "pval", "padj", "overlapGenes_symbols", "overlapGenes"))
res <- res[order(comparison, collection, direction, pval)]
fwrite(res, paste0(dir_ora, "ORA_all_results.csv"))
lg <- rbindlist(log); fwrite(lg, paste0(dir_ora, "ORA_input_lists_and_feasibility.csv"))
sm <- res[, .(sets_tested = .N, padj05 = sum(padj < 0.05)), by = .(comparison, collection, direction)]
fwrite(sm, paste0(dir_ora, "ORA_summary_counts.csv"))

