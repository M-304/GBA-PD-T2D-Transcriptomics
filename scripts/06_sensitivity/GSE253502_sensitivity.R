# =============================================================================
# 07  Limited robustness assessment (GSE253502)
#   1. Marker scores (integrated_analysis marker sets) by group, next to the original T2D dataset.
#   2. Hallmark GSEA after removing the 33 immediate-early / handling-sensitive genes
#      (same gene list and method as integrated_analysis/scripts/08_pathway_robustness.R).
#   3. Four DESeq2 refits, each followed by Hallmark GSEA with the same settings (and Reactome,
#      from which the three translation / rRNA sets shared with GBA-PD are kept):
#        + neutrophil score, + immediate-early score, + inferred sex  (design ~ covariate + Condition)
#        and one refit without the five samples flagged by the outlier rule.
#      Scores are z-scored before entering the design. The sample with unclear inferred sex
#      is kept and coded with the female samples (its XIST level is female-typical).
#   4. Genome-wide Spearman correlation of each refit's log2FC with the earlier T2D and GBA-PD results.
#   Not done (by design): leave-one-out refits, gene-by-gene robustness.
# =============================================================================
source("scripts/01_preprocessing/GSE253502_settings.R")
suppressPackageStartupMessages({ library(DESeq2); library(fgsea); library(data.table); library(patchwork) })
gs <- readRDS(gene_sets_rds); H <- gs$HALLMARK
meta <- fread(paste0(dir_qc, "GSE253502_sample_covariates_marker_scores_PCs.csv"))
dds0 <- readRDS(paste0(dir_dge, project, "_dds.rds"))
stopifnot(identical(colnames(dds0), meta$Sample))

# ---- 1. marker scores: new vs original T2D dataset -------------------------------------------------------
old <- fread("run/integrated/01_QC_batch_confounding/T2D_sample_covariates_and_marker_scores.csv")
mk <- c(Immediate_early_stress = "Immediate-early / stress genes", Neutrophil = "Neutrophil genes", Erythrocyte = "Erythrocyte genes", T_cell = "T-cell genes")
long <- rbind(melt(meta[, c("Condition", names(mk)), with = FALSE], id.vars = "Condition")[, study := "GSE253502 (new): 22 Control, 21 T2D"],
              melt(old[, c("Condition", names(mk)), with = FALSE], id.vars = "Condition")[, study := "GSE156061 (original): 5 Control, 5 T2D"])
long[, marker := factor(mk[as.character(variable)], levels = mk)]
long[, study := factor(study, levels = unique(study))]
long[, Condition := factor(Condition, levels = c("Control", "T2D"))]
pt <- long[, .(p = wilcox.test(value ~ Condition, exact = FALSE)$p.value, y = max(value)), by = .(study, marker)]
pt[, lab := sprintf("Wilcoxon p = %.2g", p)]
fwrite(pt[, .(study, marker, wilcoxon_p = signif(p, 3))], paste0(dir_rob, "GSE253502_marker_score_tests.csv"))
th <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92"))
p1 <- ggplot(long, aes(Condition, value, colour = Condition)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, fill = NA) +
  geom_point(position = position_jitter(width = 0.12, seed = 1), size = 1.6) +
  geom_text(data = pt, aes(x = 1.5, y = Inf, label = lab), inherit.aes = FALSE, vjust = 1.4, size = 2.8) +
  facet_grid(marker ~ study, scales = "free_y", labeller = label_wrap_gen(24)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  scale_colour_manual(values = col_cond, guide = "none") + th +
  labs(x = NULL, y = "Marker score (mean logCPM of marker genes)", title = "Composition and handling markers: new vs original T2D dataset",
       subtitle = "Each point is one sample; scores are within-study and not comparable across studies")
save_plot(p1, paste0(dir_rob, "GSE253502_marker_scores_vs_GSE156061"), 7.2, 8.2)

# ---- helpers ---------------------------------------------------------------------------------------------
run_H <- function(res_df, sets = H) {
  x <- res_df[!is.na(res_df$stat) & !is.na(res_df$pvalue), ]
  r <- sort(setNames(x$stat, rownames(x)), decreasing = TRUE)
  set.seed(42); f <- suppressWarnings(fgsea(sets, r, minSize = 15, maxSize = 500, eps = 0, nproc = 1))
  data.table(pathway = f$pathway, NES = f$NES, padj = f$padj, size = f$size)
}
refit <- function(dds, design_formula) { design(dds) <- design_formula; dds <- DESeq(dds, quiet = TRUE)
  as.data.frame(results(dds, contrast = c("Condition", "T2D", "Control"))) }

res0 <- as.data.frame(results(dds0, contrast = c("Condition", "T2D", "Control")))
models <- list(original = list(res = res0, n = ncol(dds0), note = "~ Condition (main analysis)"))

# ---- 2. immediate-early gene exclusion ------------------------------------------------------------------
ieg_ids <- annot$GeneID[annot$Symbol %in% ieg]
H_noieg <- lapply(H, setdiff, ieg_ids)

# ---- 3. covariate and outlier refits ----------------------------------------------------------------------
cd <- colData(dds0)
cd$neutrophil_z <- as.numeric(scale(meta$Neutrophil)); cd$ieg_z <- as.numeric(scale(meta$Immediate_early_stress))
cd$sex <- factor(ifelse(meta$sex_inferred == "M", "M", "F"))
colData(dds0) <- cd
models$neutrophil_adjusted <- list(res = refit(dds0, ~ neutrophil_z + Condition), n = ncol(dds0), note = "~ neutrophil score + Condition")
models$IEG_adjusted        <- list(res = refit(dds0, ~ ieg_z + Condition),        n = ncol(dds0), note = "~ immediate-early score + Condition")
models$sex_adjusted        <- list(res = refit(dds0, ~ sex + Condition),          n = ncol(dds0), note = "~ inferred sex + Condition")
out <- fread(paste0(dir_qc, "GSE253502_outlier_assessment.csv"))[outlier_flags != "none", Sample]
dds_o <- dds0[, !colnames(dds0) %in% out]; dds_o$Condition <- droplevels(dds_o$Condition)
models$without_flagged_samples <- list(res = refit(dds_o, ~ Condition), n = ncol(dds_o),
                                       note = sprintf("~ Condition, without %d flagged samples (%s)", length(out), paste(out, collapse = ", ")))

hall <- rbindlist(lapply(names(models), function(m) run_H(models[[m]]$res)[, model := m]))
hall <- rbind(hall, run_H(res0, H_noieg)[, model := "without_33_IEG_genes"])
# the shared translation / mitochondrial-translation signal is in Reactome: rerun the whole Reactome
# collection per model (BH over all Reactome sets, as in the main GSEA) and keep the three key sets
key_r <- c("REACTOME_TRANSLATION", "REACTOME_MITOCHONDRIAL_TRANSLATION", "REACTOME_RRNA_PROCESSING")
R_noieg <- lapply(gs$REACTOME, setdiff, ieg_ids)
reac <- rbindlist(lapply(names(models), function(m) run_H(models[[m]]$res, gs$REACTOME)[pathway %in% key_r][, model := m]))
reac <- rbind(reac, run_H(res0, R_noieg)[pathway %in% key_r][, model := "without_33_IEG_genes"])
hall <- rbind(hall, reac)
hall[, model := factor(model, levels = c("original", "without_33_IEG_genes", "neutrophil_adjusted", "IEG_adjusted", "sex_adjusted", "without_flagged_samples"))]
wide <- dcast(hall, pathway ~ model, value.var = c("NES", "padj"))
fwrite(wide, paste0(dir_rob, "GSE253502_Hallmark_GSEA_sensitivity.csv"))   # 50 Hallmark sets + 3 key Reactome sets
key <- c(paste0("HALLMARK_", c("TNFA_SIGNALING_VIA_NFKB", "INFLAMMATORY_RESPONSE", "IL6_JAK_STAT3_SIGNALING", "INTERFERON_GAMMA_RESPONSE",
                               "INTERFERON_ALPHA_RESPONSE", "OXIDATIVE_PHOSPHORYLATION", "MYC_TARGETS_V1", "HYPOXIA")), key_r)
tk <- hall[pathway %in% key][order(pathway, model)]
tk[, `:=`(NES = round(NES, 2), padj = signif(padj, 2))]
fwrite(tk, paste0(dir_rob, "GSE253502_key_pathways_sensitivity_long.csv"))
print(dcast(tk, pathway ~ model, value.var = "NES")); print(dcast(tk, pathway ~ model, value.var = "padj"))

# ---- 4. gene-level correlation of each model with the earlier results --------------------------------------
prev_files <- c(T2D_GSE156061 = "results/differential_expression/original_t2d_deseq2.csv.gz",
                PD_vs_Control = "results/differential_expression/gba_pd_deseq2.csv.gz")
prev <- lapply(prev_files, function(f) { d <- read.csv(f); setNames(d$log2FoldChange, as.character(d$GeneId)) })
gcor <- rbindlist(lapply(names(models), function(m) { r <- models[[m]]$res; l <- setNames(r$log2FoldChange, rownames(r))
  rbindlist(lapply(names(prev), function(pn) { g <- intersect(names(l)[!is.na(l)], names(prev[[pn]])[!is.na(prev[[pn]])])
    data.table(model = m, model_design = models[[m]]$note, n_samples = models[[m]]$n, versus = pn, n_genes = length(g),
               spearman_rho = round(cor(l[g], prev[[pn]][g], method = "spearman"), 3),
               DEGs_lfc0.585 = sum(r$padj < 0.05 & abs(r$log2FoldChange) > 0.585, na.rm = TRUE)) })) }))
fwrite(gcor, paste0(dir_rob, "GSE253502_gene_level_sensitivity_correlations.csv")); print(gcor)
