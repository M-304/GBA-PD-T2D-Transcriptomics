# =============================================================================
# 08  Pathway-level robustness (Hallmark collection):
#   a) GSEA on every leave-one-out and covariate-adjusted refit from script 03
#      (same fgsea settings; padj within the 50 Hallmark sets of each refit)
#   b) GSEA after removing immediate-early / handling-sensitive genes from every Hallmark set,
#      to test whether shared signals depend on that gene program
# =============================================================================
source("scripts/01_preprocessing/integrated_settings.R")
suppressPackageStartupMessages({ library(fgsea); library(data.table) })
gs_all <- readRDS("data/local/MSigDB_v7.5.1_H_GOBP_REACTOME_entrez.rds")
H <- gs_all$HALLMARK
fits <- as.data.table(readRDS(paste0(dir_qc, "sensitivity/all_sensitivity_fits.rds")))
fits <- fits[!is.na(stat) & !is.na(pvalue)]
fits[, fit_id := paste(comparison, model, ifelse(is.na(dropped), "", dropped), sep = "|")]
res <- rbindlist(lapply(split(fits, fits$fit_id), function(d) {
  r <- sort(setNames(d$stat, d$GeneId), decreasing = TRUE); set.seed(42)
  f <- suppressWarnings(fgsea(H, r, minSize = 15, maxSize = 500, eps = 0, nproc = 1))
  data.table(comparison = d$comparison[1], model = d$model[1], dropped = d$dropped[1], pathway = f$pathway, NES = f$NES, padj = f$padj)
}))
fwrite(res, paste0(dir_path, "Hallmark_GSEA_on_sensitivity_refits.csv"))
orig <- fread(paste0(dir_gsea, "GSEA_all_results.csv"))[collection == "HALLMARK", .(comparison, pathway, NES_orig = NES, padj_orig = padj)]
loo <- res[model == "LOO", .(n_LOO = .N, LOO_n_padj05 = sum(padj < 0.05), LOO_NES_min = round(min(NES), 2), LOO_NES_max = round(max(NES), 2),
                              LOO_same_sign = all(sign(NES) == sign(median(NES)))), by = .(comparison, pathway)]
cov <- dcast(res[model %in% c("sex_adjusted", "age_adjusted")], comparison + pathway ~ model, value.var = c("NES", "padj"))
rob <- merge(merge(orig, loo, by = c("comparison", "pathway")), cov, by = c("comparison", "pathway"), all.x = TRUE)
rob[, robust := padj_orig < 0.05 & LOO_n_padj05 == n_LOO & (is.na(padj_sex_adjusted) | padj_sex_adjusted < 0.05)]
fwrite(rob[order(comparison, padj_orig)], paste0(dir_path, "Hallmark_pathway_robustness_LOO_covariates.csv"))

# b) immediate-early gene exclusion
ieg <- c("FOS", "FOSB", "JUN", "JUNB", "JUND", "EGR1", "EGR2", "EGR3", "IER2", "IER3", "IER5", "DUSP1", "DUSP2", "NR4A1", "NR4A2", "NR4A3",
         "ATF3", "KLF2", "KLF4", "KLF6", "ZFP36", "ZFP36L1", "PPP1R15A", "CCN1", "CCN2", "BTG2", "GADD45B", "SOCS3", "NFKBIA", "NFKBIZ", "TNFAIP3", "CD83", "MYC")
ieg_ids <- annot$GeneID[annot$Symbol %in% ieg]
H_noieg <- lapply(H, setdiff, ieg_ids)
ranks <- readRDS(paste0(dir_gsea, "GSEA_ranks.rds"))
noieg <- rbindlist(lapply(comparisons, function(cp) { set.seed(42)
  f <- suppressWarnings(fgsea(H_noieg, ranks[[cp]], minSize = 15, maxSize = 500, eps = 0, nproc = 1))
  data.table(comparison = cp, pathway = f$pathway, NES_noIEG = f$NES, padj_noIEG = f$padj, size_noIEG = f$size) }))
ie <- merge(orig, noieg, by = c("comparison", "pathway"))
ie[, IEG_genes_removed := sapply(pathway, function(p) length(intersect(H[[p]], ieg_ids)))]
fwrite(ie[order(comparison, padj_orig)], paste0(dir_path, "Hallmark_GSEA_without_immediate_early_genes.csv"))
writeLines(c("Immediate-early / handling-sensitive genes removed from every Hallmark set (symbols):", paste(sort(ieg), collapse = ", "),
             "Chosen a priori as classic immediate-early, stress and NF-kB feedback genes known to respond to ex vivo handling; MYC included as an IEG."),
           paste0(dir_path, "immediate_early_gene_list_used.txt"))
key <- c("HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_IL6_JAK_STAT3_SIGNALING", "HALLMARK_HYPOXIA",
         "HALLMARK_APOPTOSIS", "HALLMARK_P53_PATHWAY", "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_MYC_TARGETS_V1", "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
         "HALLMARK_MTORC1_SIGNALING", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION")
print(rob[pathway %in% key, .(comparison, pathway, NES_orig = round(NES_orig, 2), padj_orig = signif(padj_orig, 2), LOO = paste0(LOO_n_padj05, "/", n_LOO), LOO_NES_min, LOO_NES_max,
                             sex = signif(padj_sex_adjusted, 2), age = signif(padj_age_adjusted, 2), robust)])
print(ie[pathway %in% key, .(comparison, pathway, NES_orig = round(NES_orig, 2), padj_orig = signif(padj_orig, 2), removed = IEG_genes_removed,
                            NES_noIEG = round(NES_noIEG, 2), padj_noIEG = signif(padj_noIEG, 2))])
