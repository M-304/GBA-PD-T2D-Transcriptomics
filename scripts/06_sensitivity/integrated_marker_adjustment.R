# =============================================================================
# 10  Composition check for the two strongest pathway signals.
#   Scores = mean z-scored TMM logCPM of the genes in a set (within study). Each score is
#   regressed on Condition with and without the composition score that best explains it,
#   to see whether the group effect survives. Exploratory (n = 8-13 per model).
# =============================================================================
source("scripts/01_preprocessing/integrated_settings.R")
qc <- readRDS(paste0(dir_qc, "sample_level_logCPM.rds"))
gs <- readRDS("data/local/MSigDB_v7.5.1_H_GOBP_REACTOME_entrez.rds")
zscore_set <- function(lc, ids) { m <- lc[intersect(rownames(lc), ids), , drop = FALSE]; colMeans(t(scale(t(m))), na.rm = TRUE) }
sets <- list(TNFA_NFKB = gs$HALLMARK$HALLMARK_TNFA_SIGNALING_VIA_NFKB,
             TNFA_NFKB_noIEG = setdiff(gs$HALLMARK$HALLMARK_TNFA_SIGNALING_VIA_NFKB,
                                      annot$GeneID[annot$Symbol %in% strsplit(readLines(paste0(dir_path, "immediate_early_gene_list_used.txt"))[2], ", ")[[1]]]),
             INFLAMMATORY_RESPONSE = gs$HALLMARK$HALLMARK_INFLAMMATORY_RESPONSE,
             IL6_JAK_STAT3 = gs$HALLMARK$HALLMARK_IL6_JAK_STAT3_SIGNALING,
             ribosomal_proteins = annot$GeneID[grepl("^RP[LS][0-9]+[AXY]?$", annot$Symbol)],
             REACTOME_TRANSLATION = gs$REACTOME$REACTOME_TRANSLATION)
out <- list(); scores <- list()
g <- qc$gba_s; t2 <- qc$t2d_s
for (s in names(sets)) {
  g[[s]] <- zscore_set(qc$gba_lc, sets[[s]])[g$GEO_ID]; t2[[s]] <- zscore_set(qc$t2d_lc, sets[[s]])[t2$Sample]
  for (cmp in list(c("PD", "Control"), c("Carrier", "Control"), c("Carrier", "PD"))) {
    d <- g[g$Condition %in% cmp, ]; d$Condition <- relevel(droplevels(d$Condition), ref = cmp[2])
    for (cov in c("none", "T_cell", "NK_cell", "Immediate_early_stress")) {
      f <- if (cov == "none") lm(d[[s]] ~ d$Condition) else lm(d[[s]] ~ d$Condition + d[[cov]])
      co <- summary(f)$coefficients[2, ]
      out[[paste(s, cmp[1], cmp[2], cov)]] <- data.frame(score = s, comparison = paste0(cmp[1], "_vs_", cmp[2]), adjusted_for = cov,
        group_effect = round(co[1], 3), p_value = signif(co[4], 3), n = nrow(d))
    }
  }
  for (cov in c("none", "Neutrophil", "Erythrocyte", "T_cell", "Immediate_early_stress", "library_size_M")) {
    f <- if (cov == "none") lm(t2[[s]] ~ t2$Condition) else lm(t2[[s]] ~ t2$Condition + t2[[cov]])
    co <- summary(f)$coefficients[2, ]
    out[[paste(s, "T2D", cov)]] <- data.frame(score = s, comparison = "T2D_vs_Control", adjusted_for = cov,
      group_effect = round(co[1], 3), p_value = signif(co[4], 3), n = nrow(t2))
  }
}
res <- do.call(rbind, out)
write.csv(res, paste0(dir_qc, "composition_adjusted_pathway_scores.csv"), row.names = FALSE)
write.csv(rbind(data.frame(study = "GBA", sample = g$GEO_title, Condition = g$Condition, g[, names(sets)]),
                data.frame(study = "T2D", sample = t2$GEO_title, Condition = t2$Condition, t2[, names(sets)])),
          paste0(dir_qc, "pathway_scores_per_sample.csv"), row.names = FALSE)
print(res, row.names = FALSE)
