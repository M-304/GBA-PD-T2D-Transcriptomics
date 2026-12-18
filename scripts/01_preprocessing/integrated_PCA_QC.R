# =============================================================================
# 02  Batch effects and confounding: PCA vs covariates, group balance, cell-composition
#     and immediate-early (handling/stress) marker scores.
# No samples are removed, no batch correction is applied, studies are never merged.
# =============================================================================
source("scripts/01_preprocessing/integrated_settings.R")
suppressPackageStartupMessages(library(ComplexHeatmap))

gm <- gba_meta(); gc <- gba_counts()[, gm$GEO_ID]
tm <- t2d_meta(); tc <- t2d_counts()[, tm$Sample]

# ---- marker sets (symbols) ------------------------------------------------------------------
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
score_sets <- function(lc) {
  sym <- sym_of(rownames(lc))
  sapply(markers, function(s) { i <- which(sym %in% s); if (length(i) == 0) return(rep(NA, ncol(lc))); colMeans(lc[i, , drop = FALSE]) })
}
sex_from_expr <- function(lc) {
  xist <- lc["7503", ]; rps4y1 <- lc["6192", ]
  data.frame(XIST_logCPM = round(xist, 2), RPS4Y1_logCPM = round(rps4y1, 2), sex_inferred = ifelse(rps4y1 > xist, "male", "female"))
}

# ---- per-dataset sample tables ----------------------------------------------------------------
gba_lc <- logcpm_tmm(gc)
gba_s <- data.frame(gm, library_size_M = colSums(gc) / 1e6, genes_detected = colSums(gc > 0),
                    sex_from_expr(gba_lc), round(score_sets(gba_lc), 3), check.names = FALSE)
stopifnot(all(gba_s$sex == gba_s$sex_inferred))   # Compare inferred sex with GEO annotations.
t2d_lc <- logcpm_tmm(tc)
t2d_s <- data.frame(tm, library_size_M = colSums(tc) / 1e6, genes_detected = colSums(tc > 0),
                    sex_from_expr(t2d_lc), round(score_sets(t2d_lc), 3), check.names = FALSE)
write.csv(gba_s, paste0(dir_qc, "GBA_sample_covariates_and_marker_scores.csv"), row.names = FALSE)
write.csv(t2d_s, paste0(dir_qc, "T2D_sample_covariates_and_marker_scores.csv"), row.names = FALSE)

# ---- PCA and PC-covariate associations ----------------------------------------------------------
pca_assoc <- function(lc, meta, vars, name, npc = 5) {
  pc <- prcomp(t(lc), center = TRUE, scale. = FALSE)
  ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  sc <- data.frame(meta, pc$x[, 1:npc], check.names = FALSE)
  res <- do.call(rbind, lapply(paste0("PC", 1:npc), function(p) do.call(rbind, lapply(vars, function(v) {
    d <- sc[!is.na(sc[[v]]), ]
    if (length(unique(d[[v]])) < 2) return(NULL)
    f <- lm(d[[p]] ~ d[[v]]); s <- summary(f)
    data.frame(analysis = name, PC = p, pct_var = round(ve[as.integer(sub("PC", "", p))], 1), variable = v,
               R2 = round(s$r.squared, 3), p_value = signif(anova(f)[1, "Pr(>F)"], 3), n = nrow(d))
  }))))
  list(assoc = res, scores = sc, ve = ve)
}
vars_gba <- c("Condition", "sex", "age", "library_size_M", "genes_detected", "GBA_mutation", names(markers))
vars_t2d <- c("Condition", "sex_inferred", "library_size_M", "genes_detected", names(markers))

pcs <- list()
pcs$GBA_all13 <- pca_assoc(gba_lc, gba_s, vars_gba, "GBA, all 13 samples")
sub_gba <- function(groups) { s <- gba_s[gba_s$Condition %in% groups, ]; s$Condition <- droplevels(s$Condition)
  lc <- logcpm_tmm(gc[, s$GEO_ID]); list(lc = lc, s = s) }
for (cmp in list(c("PD_vs_Control", "PD", "Control"), c("Carrier_vs_Control", "Carrier", "Control"), c("Carrier_vs_PD", "Carrier", "PD"))) {
  x <- sub_gba(cmp[2:3])
  pcs[[cmp[1]]] <- pca_assoc(x$lc, x$s, setdiff(vars_gba, if (all(x$s$GBA_mutation == "none" | x$s$Condition == "Control")) "GBA_mutation" else ""), cmp[1])
}
pcs$T2D_vs_Control <- pca_assoc(t2d_lc, t2d_s, vars_t2d, "T2D_vs_Control")
assoc <- do.call(rbind, lapply(pcs, `[[`, "assoc"))
write.csv(assoc, paste0(dir_qc, "PC_covariate_associations.csv"), row.names = FALSE)
for (n in names(pcs)) write.csv(pcs[[n]]$scores, paste0(dir_qc, "PCA_scores_", n, ".csv"), row.names = FALSE)

# Reuse check: independently computed carrier PC1/PC2 agree (sign of a PC is arbitrary)
reuse <- sapply(c("Carrier_vs_Control", "Carrier_vs_PD"), function(cp) {
  old <- read.csv(sprintf("run/carrier/GBA_%s/output_raw/%s_outlier_assessment.csv",
                          ifelse(cp == "Carrier_vs_Control", "carrier_vs_control", "carrier_vs_PD"), cp))
  new <- pcs[[cp]]$scores[match(old$GEO_ID, pcs[[cp]]$scores$GEO_ID), ]
  c(PC1 = abs(cor(old$PC1, new$PC1)), PC2 = abs(cor(old$PC2, new$PC2)))
})
writeLines(c("Reuse check: |r| between the carrier QC scores and the integrated PC scores", capture.output(print(round(reuse, 4)))),
           paste0(dir_qc, "carrier_PCA_score_agreement.txt"))

# ---- group balance ----------------------------------------------------------------------------
bal <- function(s, a, b, name, has_age = TRUE, has_mut = FALSE, sexvar = "sex") {
  d <- s[s$Condition %in% c(a, b), ]; d$Condition <- droplevels(d$Condition)
  out <- data.frame(comparison = name, variable = c(sexvar, "library_size_M", "genes_detected"), test = c("Fisher exact", "Wilcoxon", "Wilcoxon"),
                    summary = c(paste(capture.output(print(table(d$Condition, d[[sexvar]])))[-1], collapse = " | "),
                                paste(tapply(round(d$library_size_M, 1), d$Condition, function(v) paste(v, collapse = ",")), collapse = " vs "),
                                paste(tapply(d$genes_detected, d$Condition, median), collapse = " vs ")),
                    p_value = c(fisher.test(table(d$Condition, d[[sexvar]]))$p.value,
                                wilcox.test(library_size_M ~ Condition, d, exact = TRUE)$p.value,
                                wilcox.test(genes_detected ~ Condition, d, exact = TRUE)$p.value))
  if (has_age) out <- rbind(out, data.frame(comparison = name, variable = "age", test = "Wilcoxon",
                    summary = paste(tapply(d$age, d$Condition, function(v) paste(v, collapse = ",")), collapse = " vs "),
                    p_value = wilcox.test(age ~ Condition, d, exact = TRUE)$p.value))
  if (has_mut) out <- rbind(out, data.frame(comparison = name, variable = "GBA_mutation", test = "Fisher exact",
                    summary = paste(capture.output(print(table(d$Condition, d$GBA_mutation)))[-1], collapse = " | "),
                    p_value = fisher.test(table(d$Condition, d$GBA_mutation))$p.value))
  for (mk in names(markers)) out <- rbind(out, data.frame(comparison = name, variable = paste0("score_", mk), test = "Wilcoxon",
                    summary = paste(tapply(d[[mk]], d$Condition, function(v) sprintf("median %.2f", median(v))), collapse = " vs "),
                    p_value = wilcox.test(d[[mk]] ~ d$Condition, exact = TRUE)$p.value))
  out$p_value <- signif(out$p_value, 3); out
}
suppressWarnings({
  balance <- rbind(bal(gba_s, "PD", "Control", "PD_vs_Control"),
                   bal(gba_s, "Carrier", "Control", "Carrier_vs_Control"),
                   bal(gba_s, "Carrier", "PD", "Carrier_vs_PD", has_mut = TRUE),
                   bal(t2d_s, "T2D", "Control", "T2D_vs_Control", has_age = FALSE, sexvar = "sex_inferred"))
})
write.csv(balance, paste0(dir_qc, "group_balance_tests.csv"), row.names = FALSE)

# ---- figures ------------------------------------------------------------------------------------
a2 <- assoc[assoc$PC %in% paste0("PC", 1:4), ]
a2$cell <- ifelse(a2$p_value < 0.05, sprintf("%.2f*", a2$R2), sprintf("%.2f", a2$R2))
a2$analysis <- factor(a2$analysis, levels = names(pcs)[c(1, 5, 2, 3, 4)] |> (\(x) sapply(x, function(n) pcs[[n]]$assoc$analysis[1]))())
a2$PClab <- paste0(a2$PC, " (", a2$pct_var, "%)")
p <- ggplot(a2, aes(PC, variable, fill = R2)) + geom_tile(color = "white") +
  geom_text(aes(label = cell), size = 2.6) + facet_wrap(~ analysis, nrow = 1) +
  scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, 1)) + theme_proj() +
  labs(x = NULL, y = NULL, fill = "R2", title = "Association of principal components with sample variables",
       subtitle = "R2 from PC ~ variable; * p < 0.05 (nominal, small n). Sex for T2D is inferred from XIST/RPS4Y1; no batch variable exists in either study.")
save_plot(p, paste0(dir_qc, "PC_covariate_association_heatmap"), 15, 6)

sc <- pcs$GBA_all13$scores; ve <- pcs$GBA_all13$ve
p <- ggplot(sc, aes(PC1, PC2, color = Condition, shape = sex)) + geom_point(size = 3) +
  geom_text_repel(aes(label = paste0(GEO_title, " (", age, "y, ", GBA_mutation, ")")), size = 2.5, seed = 1, show.legend = FALSE) +
  scale_color_manual(values = c(Control = "grey40", Carrier = "#1B9E77", PD = "#2166AC")) +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]), title = "GBA dataset: PCA of all 13 samples") + theme_proj() + coord_fixed()
save_plot(p, paste0(dir_qc, "GBA_all13_PCA"), 8, 6)

long <- rbind(
  data.frame(dataset = "GBA (macrophages)", Condition = as.character(gba_s$Condition), sample = gba_s$GEO_title, gba_s[, names(markers)], check.names = FALSE),
  data.frame(dataset = "T2D (CD14+ monocytes)", Condition = as.character(t2d_s$Condition), sample = t2d_s$GEO_title, t2d_s[, names(markers)], check.names = FALSE)) |>
  pivot_longer(all_of(names(markers)), names_to = "marker_set", values_to = "mean_logCPM")
long$Condition <- factor(long$Condition, levels = c("Control", "Carrier", "PD", "T2D"))
p <- ggplot(long, aes(Condition, mean_logCPM, color = Condition)) + geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_point(position = position_jitter(width = 0.12, seed = 1), size = 1.6) +
  facet_grid(marker_set ~ dataset, scales = "free", space = "free_x") +
  scale_color_manual(values = c(Control = "grey40", Carrier = "#1B9E77", PD = "#2166AC", T2D = "#B2182B")) +
  theme_proj() + theme(legend.position = "none", strip.text.y = element_text(angle = 0, size = 7)) +
  labs(x = NULL, y = "mean logCPM of marker genes", title = "Cell-composition and handling/stress marker scores")
save_plot(p, paste0(dir_qc, "marker_scores_by_group"), 8, 14)

lib <- rbind(data.frame(dataset = "GBA", Condition = as.character(gba_s$Condition), library_size_M = gba_s$library_size_M),
             data.frame(dataset = "T2D", Condition = as.character(t2d_s$Condition), library_size_M = t2d_s$library_size_M))
p <- ggplot(lib, aes(Condition, library_size_M, color = Condition)) + geom_point(size = 2.5, position = position_jitter(width = 0.1, seed = 1)) +
  facet_wrap(~ dataset, scales = "free_x") + theme_proj() + theme(legend.position = "none") +
  scale_color_manual(values = c(Control = "grey40", Carrier = "#1B9E77", PD = "#2166AC", T2D = "#B2182B")) +
  labs(y = "Library size (million reads)", x = NULL, title = "Library sizes by group")
save_plot(p, paste0(dir_qc, "library_sizes_by_group"), 6, 3.5)

saveRDS(list(gba_lc = gba_lc, t2d_lc = t2d_lc, gba_s = gba_s, t2d_s = t2d_s), paste0(dir_qc, "sample_level_logCPM.rds"))
print(balance[balance$p_value < 0.1, ])
print(assoc[assoc$p_value < 0.05 & assoc$PC %in% c("PC1", "PC2", "PC3"), ])
print(round(reuse, 4))
