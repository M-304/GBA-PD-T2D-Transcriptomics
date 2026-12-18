# Shared and Distinct Transcriptomic Changes in GBA-Associated Parkinson's Disease, GBA Mutation Carriers and Type 2 Diabetes

This course project compares within-study transcriptomic effects in GBA-associated Parkinson's disease (GBA-PD), asymptomatic GBA mutation carriers and type 2 diabetes (T2D). The independent T2D cohort provides a cross-cohort check of the original T2D findings.

| GEO series | Material | Analyzed samples |
|---|---|---|
| [GSE156061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156061) | CD14+ monocytes | 5 original T2D, 5 control |
| [GSE184956](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184956) | Monocyte-derived macrophages | 5 GBA-PD, 4 carriers, 4 control |
| [GSE253502](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253502) | CD14+ monocytes | 21 independent T2D, 22 control |

There were **66 analyzed samples**. GSM8021805 is listed in GEO but absent from the available GSE253502 count matrix. The five contrasts are original T2D vs Control, GBA-PD vs Control, Carrier vs Control, Carrier vs GBA-PD, and independent T2D vs Control. Positive log₂ fold change means higher expression in the first group.

## Workflow

GEO counts and sample groups feed the original R preprocessing, TMM logCPM and PCA, and DESeq2 Wald analysis. Numeric DESeq2 exports feed the Entrez GeneID comparisons, over-representation analysis (ORA), KLF2 effect lookup and volcano panels. GSEA uses eligible signed Wald statistics. The common DEG rule is **adjusted p < 0.05 and absolute log₂ fold change ≥ 0.585**. Spearman correlations use all shared finite log₂ fold changes. Python renders the final figures using saved R PCA coordinates and the archived model and enrichment outputs.

| Directory | Contents |
|---|---|
| [data](data/README.md) | GEO source instructions, expected input names, accession-to-group maps |
| [scripts](REPRODUCIBILITY.md) | Original R analysis code adapted for local paths, standardization, KLF2 and final Python plotting |
| [results](results/) | Numerical DESeq2 exports, final DEG and pathway tables, KLF2 values and required plotting inputs |
| [figures](figures/) | Six main figures and combined supplementary volcano figure, each as PDF and PNG |
| [environment](environment/README.md) | R dependencies and tested Python versions |

## Start with the archived analytical outputs

From the repository root, use an existing Python environment with the [listed packages](environment/requirements.txt). Each command creates a fresh destination and preserves the shipped tables and figures.

```sh
python scripts/03_comparative_analysis/standardize.py run/rebuilt_tables
python scripts/07_figures/figures.py run/rebuilt_figures
```

These commands reproduce the reported numerical summaries and redraw figures from archived results. To trace the underlying R stages or prepare raw inputs, use [REPRODUCIBILITY.md](REPRODUCIBILITY.md) and the [data instructions](data/README.md).

## Principal findings

- DEG totals were 6,432, 48, 1, 60 and 610 in the contrast order above. Original T2D and GBA-PD shared 19 DEGs (10 concordant, nine discordant), with conditional OR 1.688 and two-sided Fisher p = 0.10356 over 15,263 genes with jointly valid adjusted p-values. [DEG summary](results/differential_expression/deg_summary.csv) · [Pairwise statistics](results/comparative_analysis/disease_pairs.csv)
- The T2D cohorts shared 264 DEGs, including 218 with opposite directions. Independent T2D and GBA-PD shared five DEGs and 48 significantly enriched gene sets with the same NES direction. TNFα signaling via NF-κB reversed enrichment direction between the two T2D cohorts. [Overlap](results/comparative_analysis/disease_pairs.csv) · [Matched pathways](results/functional_enrichment/gsea_shared_significant.csv)
- KLF2 was the only three-way shared DEG and was lower in each disease contrast. It retained its negative sign in nine existing GBA-PD leave-one-out fits, with significance in six, below the combined robustness criterion. [Expression and effects](results/KLF2/) · [Figure 4](figures/main/Figure_4_KLF2.pdf)

Cross-cohort interpretation is limited by sample size, cell material, sequencing protocol and cohort heterogeneity. The GBA contrasts reuse samples. Ranked enrichment and the KLF2 association describe transcriptional patterns and do not establish causality or pathway activity.
