# Repository copy of the validated base R ORA calculation. Run from the repository root.
out <- "run/independent/ORA"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
paths <- c(T2D_GSE253502 = "results/differential_expression/independent_t2d_deseq2.csv.gz")
gs <- readRDS("data/local/MSigDB_v7.5.1_H_GOBP_REACTOME_entrez.rds")[c("GOBP", "REACTOME")]
annot <- read.delim("data/local/Human.GRCh38.p13.annot.tsv",
                    colClasses = "character", quote = "", comment.char = "")
symbols <- setNames(annot$Symbol, annot$GeneID)
calc <- function(comparison) {
  x <- read.csv(paths[[comparison]], colClasses = c(GeneId="character"))
  stopifnot(!anyDuplicated(x$GeneId))
  eligible <- x$GeneId[!is.na(x$padj)]
  deg <- !is.na(x$padj) & is.finite(x$log2FoldChange) & x$padj < .05 & abs(x$log2FoldChange) >= .585
  lists <- list(up=x$GeneId[deg & x$log2FoldChange > 0],
                down=x$GeneId[deg & x$log2FoldChange < 0], all=x$GeneId[deg])
  ans <- list()
  feasibility <- list()
  for (collection in names(gs)) {
    original <- gs[[collection]]
    universe <- intersect(eligible, unique(unlist(original, use.names = FALSE)))
    members <- lapply(original, intersect, y = universe)
    k <- lengths(members)
    members <- members[k >= 15 & k <= 500]
    k <- lengths(members)
    for (direction in names(lists)) {
      key <- paste(collection,direction)
      g <- intersect(lists[[direction]], universe)
      performed <- length(g) >= 10
      feasibility[[key]] <- data.frame(comparison,collection,direction,DEGs=length(lists[[direction]]),
        DEGs_annotated=length(g),universe=length(universe),performed,
        note=if (performed) "" else "fewer than ten annotated DEGs")
      if (!performed) next
      hits <- lapply(members, intersect, y = g)
      overlap <- lengths(hits)
      pval <- phyper(overlap-1L,k,length(universe)-k,length(g),lower.tail=FALSE)
      ans[[key]] <- data.frame(comparison,collection,direction,pathway=names(members),
        overlap=unname(overlap),size=unname(k),n_input=length(g),universe=length(universe),
        fold_enrichment=(overlap/length(g))/(k/length(universe)),pval,
        padj=p.adjust(pval,"BH"),
        overlapGenes_symbols=vapply(hits,function(ids) paste(symbols[ids],collapse=";"),""),
        overlapGenes=vapply(hits,paste,"",collapse=";"),row.names=NULL)
    }
  }
  list(results=do.call(rbind, ans), feasibility=do.call(rbind,feasibility))
}

new <- calc("T2D_GSE253502")
stopifnot(all(new$feasibility$DEGs == rep(c(384, 226, 610), 2)))
write.csv(new$feasibility, file.path(out, "feasibility.csv"), row.names = FALSE)
write.csv(new$results, file.path(out, "complete.csv"), row.names = FALSE)
write.csv(subset(new$results, padj < .05), file.path(out, "significant.csv"), row.names = FALSE)
