# Data and sample mapping

| Series | Material and analyzed groups | Original study |
|---|---|---|
| [GSE156061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156061) | CD14+ monocytes, 5 T2D and 5 controls | [Reddy et al., JCI Insight (2021)](https://doi.org/10.1172/jci.insight.143289) |
| [GSE184956](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184956) | Monocyte-derived macrophages, 5 GBA-PD, 4 asymptomatic carriers and 4 controls | [Usenko et al., Genes (2021)](https://doi.org/10.3390/genes12101545) |
| [GSE253502](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253502) | CD14+ monocytes, 21 T2D and 22 controls | [Zhao et al., Circulation Research (2024)](https://doi.org/10.1161/CIRCRESAHA.123.323622) |

[Sample membership](metadata/sample_membership.csv) records GEO sample accessions, groups and inclusion. `PD` means GBA-PD. The three cohort-specific group files include the sample aliases used by the original scripts. GSE253502 has 44 GEO sample records. GSM8021805 was absent from the NCBI count matrix. All 43 available samples entered the primary fit.

## Inputs for a fresh R run

Create `data/local/` and save the following inputs under the exact filenames. This directory is ignored by Git. Public GEO accessions and analysis groups are included. Keep the three count matrices and the independent Series Matrix compressed. Decompress only the gene annotation. These inputs are for the optional R workflow. The archived-output Python workflow requires no external data downloads. See the [software requirements](../environment/README.md).

| Filename | Obtain and prepare |
|---|---|
| `GSE156061_raw_counts_GRCh38.p13_NCBI.tsv.gz` | [NCBI-generated counts](https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE156061&format=file&file=GSE156061_raw_counts_GRCh38.p13_NCBI.tsv.gz). First column `GeneID`, followed by GSM columns with integer counts. The legacy original uncleaned download was unavailable for checksum comparison. Group membership was reconciled against the cleaned project matrix. |
| `GSE184956_raw_counts_GRCh38.p13_NCBI.tsv.gz` | [NCBI-generated counts](https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE184956&format=file&file=GSE184956_raw_counts_GRCh38.p13_NCBI.tsv.gz), same format. |
| `GSE253502_raw_counts_GRCh38.p13_NCBI.tsv.gz` | [NCBI-generated counts](https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE253502&format=file&file=GSE253502_raw_counts_GRCh38.p13_NCBI.tsv.gz), same format. Use the 43-sample snapshot for replication if GEO changes its matrix. |
| `GSE253502_series_matrix.txt.gz` | [GEO Series Matrix download](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253502/matrix/GSE253502_series_matrix.txt.gz). The group preparation script checks GEO disease state against count availability. |
| `Human.GRCh38.p13.annot.tsv` | [NCBI annotation](https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&format=file&file=Human.GRCh38.p13.annot.tsv.gz). Save the download as `Human.GRCh38.p13.annot.tsv.gz` in `data/local/`, then use `gzip -dc data/local/Human.GRCh38.p13.annot.tsv.gz > data/local/Human.GRCh38.p13.annot.tsv`. Required fields include `GeneID`, `Symbol`, `Description`, and `GeneType`. |
| `GSE184956_GEO_sample_annotation.tsv` | For the carrier DGE and GBA covariate/QC scripts, transcribe the required fields from the [public GSE184956 records](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184956) or the [GSE184956 Series Matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE184nnn/GSE184956/matrix/GSE184956_series_matrix.txt.gz). Use a header with `GEO_ID`, `GEO_title`, `Condition_groupfile` (Control, Carrier or PD), `sex`, `age` (numeric where available), `GBA_mutation` and `zygosity`. Use one row for each of the 13 GSMs. Take `GEO_ID` from the GSM accession and `GEO_title` from the sample title. Use the [bundled group map](metadata/GSE184956_group.tsv) for `Condition_groupfile`, and transcribe the remaining fields from GEO sample characteristics. Use `NA` for unavailable characteristics without inferring missing values. For the expression-based QC comparison, use lowercase `male` and `female`. Keep the prepared file local. |
| `MSigDB_v7.5.1_H_GOBP_REACTOME_entrez.rds` | Use the original snapshot if available to you under its terms. The object is a named list `HALLMARK`, `GOBP`, `REACTOME`, each containing named gene sets of character Entrez IDs. Alternatively build it locally with the command below. |

Use the NCBI-generated count matrices from the GEO RNA-seq counts section, rather than similarly named submitter-supplied files. The R scripts match GSM IDs to sample groups, clean and relabel the matrices within each study, filter low-count rows, and save intermediate outputs under `run/`. The R scripts do not require FASTQ files. [NCBI count generation and annotation instructions](https://www.ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html).

For the count matrices, compare column accessions with the bundled metadata before fitting models. The expected numbers of distinct GSM columns are 10, 13 and 43. The independent Series Matrix has 44 records. A changed download may represent a different snapshot.

### Snapshot checksums

| Input | SHA-256 |
|---|---|
| GSE184956 counts, decompressed TSV | `80c894326ff8e8a32e61333c071fbe0e3ce4537087223c4dec0322a9ba1bb7f4` |
| GSE253502 counts, compressed download | `dcac508116ffcafe0c20f8ce2b557b57a860c16d113c7ecae32635006de1a1b3` |
| GSE253502 Series Matrix, compressed | `4e6e23f03556350664dd395eafd8f47d9ec91bd77b55689afcd30db726e9ec57` |
| Human annotation, decompressed TSV | `621380f5bfa885ca079ea1772ceecdbd5f4fdbb9d9fcc8fd825dab7f09a83cd8` |

### Gene-set resource

With the archived [msigdbr 7.5.1](https://zenodo.org/records/6397303) already installed, run `Rscript --vanilla scripts/04_functional_enrichment/prepare_gene_sets.R` from the repository root. This checks the set membership fingerprint against the study snapshot before writing the local RDS. Consult the [MSigDB terms](https://www.gsea-msigdb.org/gsea/msigdb/license_terms_list.jsp). Raw data, the full annotation file and the MSigDB object are not redistributed here.
