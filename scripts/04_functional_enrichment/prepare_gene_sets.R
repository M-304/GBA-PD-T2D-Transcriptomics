# Reconstruct and check the licensed input from a locally installed matching release.
stopifnot(requireNamespace("msigdbr", quietly = TRUE))
stopifnot(as.character(packageVersion("msigdbr")) == "7.5.1")
out <- "data/local/MSigDB_v7.5.1_H_GOBP_REACTOME_entrez.rds"
if (file.exists(out)) stop("The local gene-set RDS already exists.")
gene_sets <- function(category, subcategory = NULL) {
  rows <- msigdbr::msigdbr(species = "Homo sapiens", category = category, subcategory = subcategory)
  lapply(split(as.character(rows$entrez_gene), rows$gs_name), unique)
}
sets <- list(HALLMARK = gene_sets("H"), GOBP = gene_sets("C5", "GO:BP"),
             REACTOME = gene_sets("C2", "CP:REACTOME"))
stopifnot(identical(unname(lengths(sets)), c(50L, 7658L, 1615L)))
dir.create("data/local", recursive = TRUE, showWarnings = FALSE)
check <- file.path("data/local", "msigdb_membership_check.tsv")
if (file.exists(check)) stop("The local membership check already exists.")
rows <- unlist(lapply(sort(names(sets), method = "radix"), function(collection) {
  pathways <- sets[[collection]]
  vapply(sort(names(pathways), method = "radix"), function(pathway) {
    members <- sort(pathways[[pathway]], method = "radix")
    paste(collection, pathway, paste(members, collapse = ","), sep = "\t")
  }, "")
}), use.names = FALSE)
# Binary line endings keep the membership signature stable across platforms.
con <- file(check, open = "wb")
writeLines(rows, con, useBytes = TRUE)
close(con)
if (unname(tools::md5sum(check)) != "151c8efca125e38664476337d21f17e6") {
  stop("The gene-set membership does not match the original snapshot.")
}
saveRDS(sets, out)
