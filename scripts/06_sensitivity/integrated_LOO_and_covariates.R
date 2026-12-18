# =============================================================================
# 03  Sensitivity analyses (do NOT replace the original DGE results):
#   a) pipeline check: refit T2D vs Control from raw counts and compare with the uploaded table
#   b) covariate models: ~ sex + Condition and ~ age + Condition (GBA; GEO metadata),
#      ~ sex_inferred + Condition (T2D; sex inferred from XIST/RPS4Y1, not reported on GEO)
#   c) leave-one-out (LOO): refit each comparison dropping one sample at a time
# Same DESeq2 settings as the reference scripts (rowSums >= 10, Wald test, default alpha).
# GBA mutation type is not modelled: only one N370S sample per group, so it is not estimable.
# =============================================================================
source("scripts/01_preprocessing/integrated_settings.R")
suppressPackageStartupMessages({ library(DESeq2); library(parallel) })
dir_sens <- paste0(dir_qc, "sensitivity/"); dir.create(dir_sens, showWarnings = FALSE)

qc <- readRDS(paste0(dir_qc, "sample_level_logCPM.rds"))
gs <- qc$gba_s; ts <- qc$t2d_s
gcounts <- gba_counts(); tcounts <- t2d_counts()

fit <- function(cts, cd, design, num, den) {
  dds <- DESeqDataSetFromMatrix(cts, cd, design)
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))
  r <- as.data.frame(results(dds, contrast = c("Condition", num, den)))
  data.frame(GeneId = rownames(r), LFC = r$log2FoldChange, stat = r$stat, pvalue = r$pvalue, padj = r$padj)
}
setup <- list(
  T2D_vs_Control     = list(cts = tcounts, s = ts, id = "Sample", num = "T2D", den = "Control", sexvar = "sex_inferred", age = FALSE),
  PD_vs_Control      = list(cts = gcounts, s = gs, id = "GEO_ID", num = "PD", den = "Control", sexvar = "sex", age = TRUE),
  Carrier_vs_Control = list(cts = gcounts, s = gs, id = "GEO_ID", num = "Carrier", den = "Control", sexvar = "sex", age = TRUE),
  Carrier_vs_PD      = list(cts = gcounts, s = gs, id = "GEO_ID", num = "Carrier", den = "PD", sexvar = "sex", age = TRUE))

jobs <- list()
for (cp in names(setup)) {
  st <- setup[[cp]]
  s <- st$s[st$s$Condition %in% c(st$num, st$den), ]
  cd <- data.frame(row.names = s[[st$id]], Condition = factor(as.character(s$Condition), levels = c(st$den, st$num)),
                   sex = factor(s[[st$sexvar]]), age = if (st$age) as.numeric(scale(s$age)) else NA)   # age centred and scaled (DESeq2 advice)
  # sample order exactly as in the original scripts (condition_1 first for GBA; Sample_1..10 for T2D)
  ord <- if (cp == "T2D_vs_Control") rownames(cd) else c(rownames(cd)[cd$Condition == st$num], rownames(cd)[cd$Condition == st$den])
  cd <- cd[ord, , drop = FALSE]
  cts <- st$cts[, ord]
  jobs[[paste(cp, "full", sep = "|")]] <- list(cp = cp, type = "full", drop = NA, cts = cts, cd = cd, design = ~ Condition, num = st$num, den = st$den)
  jobs[[paste(cp, "sex", sep = "|")]]  <- list(cp = cp, type = "sex_adjusted", drop = NA, cts = cts, cd = cd, design = ~ sex + Condition, num = st$num, den = st$den)
  if (st$age) jobs[[paste(cp, "age", sep = "|")]] <- list(cp = cp, type = "age_adjusted", drop = NA, cts = cts, cd = cd, design = ~ age + Condition, num = st$num, den = st$den)
  for (smp in ord) jobs[[paste(cp, "LOO", smp, sep = "|")]] <- list(cp = cp, type = "LOO", drop = smp, cts = cts[, colnames(cts) != smp],
                                                                     cd = cd[rownames(cd) != smp, , drop = FALSE], design = ~ Condition, num = st$num, den = st$den)
}
cat("fits to run:", length(jobs), "\n")
res <- mclapply(jobs, function(j) { r <- fit(j$cts, j$cd, j$design, j$num, j$den); r$comparison <- j$cp; r$model <- j$type; r$dropped <- j$drop; r },
                mc.cores = 2, mc.preschedule = FALSE)
bad <- sapply(res, inherits, "try-error"); if (any(bad)) stop("failed fits: ", paste(names(res)[bad], collapse = ", "))
all_fits <- do.call(rbind, res)
saveRDS(all_fits, paste0(dir_sens, "all_sensitivity_fits.rds"))

# ---- a) pipeline check: refitted full models vs the original tables ---------------------------
chk <- do.call(rbind, lapply(names(setup), function(cp) {
  o <- read_dge(cp); n <- all_fits[all_fits$comparison == cp & all_fits$model == "full", ]
  m <- merge(o, n, by = "GeneId")
  data.frame(comparison = cp, genes_original = nrow(o), genes_refit = nrow(n), genes_matched = nrow(m),
             max_abs_diff_LFC = signif(max(abs(m$log2FoldChange - m$LFC), na.rm = TRUE), 3),
             median_abs_diff_LFC = signif(median(abs(m$log2FoldChange - m$LFC), na.rm = TRUE), 3),
             same_padj_NA_pattern = all(is.na(m$padj.x) == is.na(m$padj.y)),
             DEGs_0.585_original = sum(is_deg(o$padj, o$log2FoldChange, "lfc_0.585")),
             DEGs_0.585_refit = sum(is_deg(n$padj, n$LFC, "lfc_0.585")))
}))
write.csv(chk, paste0(dir_sens, "refit_vs_original_check.csv"), row.names = FALSE)

# ---- b) covariate-adjusted models vs original ----------------------------------------------------
cov_sum <- do.call(rbind, lapply(names(setup), function(cp) {
  o <- read_dge(cp); o$deg <- is_deg(o$padj, o$log2FoldChange, "lfc_0.585")
  do.call(rbind, lapply(c("sex_adjusted", "age_adjusted"), function(md) {
    n <- all_fits[all_fits$comparison == cp & all_fits$model == md, ]
    if (!nrow(n)) return(NULL)
    m <- merge(o, n, by = "GeneId"); nd <- is_deg(m$padj.y, m$LFC, "lfc_0.585")
    data.frame(comparison = cp, model = md,
               spearman_LFC_vs_original = round(cor(m$log2FoldChange, m$LFC, method = "spearman", use = "complete"), 3),
               spearman_stat_vs_original = round(cor(m$stat.x, m$stat.y, method = "spearman", use = "complete"), 3),
               DEGs_original_0.585 = sum(m$deg), DEGs_adjusted_0.585 = sum(nd),
               original_DEGs_still_DEG = sum(m$deg & nd), original_DEGs_same_sign = sum(m$deg & sign(m$log2FoldChange) == sign(m$LFC)),
               new_DEGs_only_in_adjusted = sum(!m$deg & nd))
  }))
}))
write.csv(cov_sum, paste0(dir_sens, "covariate_adjusted_models_summary.csv"), row.names = FALSE)
for (md in c("sex_adjusted", "age_adjusted")) {
  x <- all_fits[all_fits$model == md, c("comparison", "GeneId", "LFC", "stat", "pvalue", "padj")]
  x$GeneSymbol <- sym_of(x$GeneId)
  write.csv(x, paste0(dir_sens, "DGE_", md, "_all_comparisons.csv"), row.names = FALSE)
}

# ---- c) leave-one-out robustness per gene ----------------------------------------------------------
loo <- all_fits[all_fits$model == "LOO", ]
loo_sum <- loo |> group_by(comparison, GeneId) |>
  summarise(n_LOO = n(), LOO_n_padj05 = sum(padj < 0.05, na.rm = TRUE),
            LOO_min_LFC = min(LFC, na.rm = TRUE), LOO_max_LFC = max(LFC, na.rm = TRUE),
            LOO_sign_consistent = all(sign(LFC) == sign(median(LFC, na.rm = TRUE)), na.rm = TRUE),
            LOO_drop_losing_padj05 = paste(dropped[is.na(padj) | padj >= 0.05], collapse = ";"), .groups = "drop")
write.csv(loo_sum, paste0(dir_sens, "LOO_per_gene_summary.csv"), row.names = FALSE)
print(chk); print(cov_sum)
