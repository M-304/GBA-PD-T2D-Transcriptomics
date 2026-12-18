# =============================================================================
# 01  Group file and sample metadata for GSE253502, from the GEO Series Matrix file.
#   Input : input_data/GSE253502_series_matrix.txt.gz  (GEO Series Matrix, downloaded from
#             https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253502/matrix/ on 2026-12-04;
#             4,390 bytes, SHA-256 4e6e23f03556350664dd395eafd8f47d9ec91bd77b55689afcd30db726e9ec57)
#           input_data/GSE253502_raw_counts_GRCh38.p13_NCBI.tsv.gz  (NCBI-generated counts)
#   The Series Matrix is parsed with base R, which reads the same !Sample_ fields as
#   GEOquery::getGEO(filename = ..., GSEMatrix = TRUE); GEOquery is used instead when installed.
#   Output: input_data/GSE253502_GEO_sample_annotation.tsv (all sample fields, one row per GEO sample)
#           datasets/GSE253502_group.csv            (same structure as GSE156061_group.csv)
#           datasets/GSE253502_raw_counts_cleaned.csv (same structure as GSE156061_raw_counts_cleaned.csv)
#           datasets/GSE253502_sample_metadata.csv  (clinical/technical metadata kept separately)
#           datasets/GSE253502_GEO_samples_not_in_count_matrix.csv, datasets/GSE253502_group_file_checks.txt
#   Groups come only from the GEO field "disease state" (control -> Control, T2DM -> T2D).
#   Nothing is inferred from sample order or expression. Sex is inferred from XIST and
#   Y-chromosome genes for QC only, because GEO does not report it.
# =============================================================================
source("scripts/01_preprocessing/GSE253502_settings.R")
log <- c()
chk <- function(ok, msg) { log <<- c(log, sprintf("[%s] %s", ifelse(ok, "PASS", "FLAG"), msg)); invisible(ok) }

# ---- 1. sample annotations from the Series Matrix ---------------------------------------------
sm_file <- "data/local/GSE253502_series_matrix.txt.gz"
if (requireNamespace("GEOquery", quietly = TRUE)) {
  pd <- Biobase::pData(GEOquery::getGEO(filename = sm_file, GSEMatrix = TRUE, getGPL = FALSE))
  geo <- data.frame(GEO_ID = pd$geo_accession, GEO_title = pd$title, disease_state = pd$`disease state:ch1`,
                    tissue = pd$`tissue:ch1`, cell_type = pd$`cell type:ch1`, source_name = pd$source_name_ch1,
                    extracted_molecule = pd$molecule_ch1, library_strategy = pd$library_strategy, instrument_model = pd$instrument_model,
                    platform = pd$platform_id, submission_date = pd$submission_date,
                    BioSample = sub(".*biosample/", "", pd$relation), SRA = sub(".*term=", "", pd$relation.1))
} else {
  sm <- readLines(gzfile(sm_file))
  smp <- sm[startsWith(sm, "!Sample_")]
  fields <- lapply(strsplit(smp, "\t"), function(x) gsub('^"|"$', "", x))
  key <- sapply(fields, `[`, 1)
  val <- function(k, i = 1) fields[which(key == k)[i]][[1]][-1]
  ch <- fields[key == "!Sample_characteristics_ch1"]
  char <- function(tag) { for (f in ch) { v <- f[-1]; if (all(startsWith(v, paste0(tag, ": ")))) return(sub(paste0("^", tag, ": "), "", v)) }
                          stop("characteristic not found: ", tag) }
  rel <- fields[key == "!Sample_relation"]
  relv <- function(tag) { for (f in rel) { v <- f[-1]; if (all(startsWith(v, tag))) return(v) }; stop("relation not found: ", tag) }
  geo <- data.frame(GEO_ID = val("!Sample_geo_accession"), GEO_title = val("!Sample_title"), disease_state = char("disease state"),
                    tissue = char("tissue"), cell_type = char("cell type"), source_name = val("!Sample_source_name_ch1"),
                    extracted_molecule = val("!Sample_molecule_ch1"), library_strategy = val("!Sample_library_strategy"),
                    instrument_model = val("!Sample_instrument_model"), platform = val("!Sample_platform_id"),
                    submission_date = val("!Sample_submission_date"),
                    BioSample = sub(".*biosample/", "", relv("BioSample: ")), SRA = sub(".*term=", "", relv("SRA: ")))
  ser_ids <- strsplit(gsub('"', "", sub("^!Series_sample_id\t", "", sm[startsWith(sm, "!Series_sample_id")])), " ")[[1]]
  chk(setequal(ser_ids[ser_ids != ""], geo$GEO_ID), sprintf("Series Matrix: %d samples, matching !Series_sample_id", nrow(geo)))
}
chk(!any(duplicated(geo$GEO_ID)), "no duplicated GEO sample IDs in the Series Matrix")
write.table(geo, paste0(dir_inp, "GSE253502_GEO_sample_annotation.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 2. count matrix integrity ---------------------------------------------------------------
counts <- read.delim("data/local/GSE253502_raw_counts_GRCh38.p13_NCBI.tsv.gz", check.names = FALSE)
m <- as.matrix(counts[, -1]); rownames(m) <- counts$GeneID
chk(!any(duplicated(counts$GeneID)) && !any(is.na(counts$GeneID)), sprintf("%d GeneIDs, none duplicated or missing", nrow(m)))
chk(!any(is.na(m)) && all(m >= 0) && all(m == round(m)), "no missing, negative or non-integer counts")
chk(!any(duplicated(colnames(m))), sprintf("%d sample columns, none duplicated", ncol(m)))
chk(all(rownames(m) %in% annot$GeneID), "every GeneID is in Human.GRCh38.p13.annot.tsv")

# ---- 3. group assignment from GEO 'disease state' only -----------------------------------------
map <- c(control = "Control", T2DM = "T2D")
amb <- geo$GEO_ID[!geo$disease_state %in% names(map)]
chk(length(amb) == 0, sprintf("every GEO 'disease state' is 'control' or 'T2DM' (ambiguous: %s)", ifelse(length(amb), paste(amb, collapse = ", "), "none")))
geo$Condition <- unname(map[geo$disease_state])
not_in_counts <- setdiff(geo$GEO_ID, colnames(m))
not_in_geo    <- setdiff(colnames(m), geo$GEO_ID)
chk(length(not_in_geo) == 0, "every count-matrix column is a GSE253502 sample in the Series Matrix")
chk(length(not_in_counts) == 0, sprintf("GEO samples missing from the NCBI count matrix: %s",
    ifelse(length(not_in_counts), paste(sprintf("%s (%s, %s)", not_in_counts, geo$GEO_title[match(not_in_counts, geo$GEO_ID)],
                                                 geo$Condition[match(not_in_counts, geo$GEO_ID)]), collapse = "; "), "none")))
pref_ok <- all((substr(geo$GEO_title, 1, 2) == "N-") == (geo$Condition == "Control"))
chk(pref_ok, "GEO titles agree with disease state (N-x = control, G-x = T2DM)")

# ---- 4. group file: count-matrix column order; Sample_k = k-th column (as GSE156061) -------------
group <- data.frame(Sample = paste0("Sample_", seq_len(ncol(m))), GEO_ID = colnames(m),
                    Condition = geo$Condition[match(colnames(m), geo$GEO_ID)])
chk(identical(group$GEO_ID, colnames(m)), "group file GEO_ID column is identical to the count-matrix columns, in the same order")
chk(!any(is.na(group$Condition)), sprintf("groups: %s", paste(names(table(group$Condition)), table(group$Condition), sep = " = ", collapse = ", ")))
write.csv(group, paste0(dir_ds, "GSE253502_group.csv"), row.names = FALSE)

cts <- m; colnames(cts) <- group$Sample
write.csv(cts, paste0(dir_ds, "GSE253502_raw_counts_cleaned.csv"))
back <- read.csv(paste0(dir_ds, "GSE253502_raw_counts_cleaned.csv"), row.names = 1, check.names = FALSE)
chk(identical(colnames(back), group$Sample) && all(as.matrix(back) == m), "cleaned count file re-read: same values, columns match the group file in order")

# ---- 5. sample metadata kept separately for QC / confounding -------------------------------------
sym <- sym_of(rownames(m))
gene_count <- function(s) { i <- which(sym == s); if (length(i)) colSums(m[i, , drop = FALSE]) else rep(NA, ncol(m)) }
xist <- gene_count("XIST"); ygenes <- gene_count("RPS4Y1") + gene_count("DDX3Y") + gene_count("KDM5D") + gene_count("UTY")
sex_inf <- ifelse(xist > 500 & ygenes < 50, "F", ifelse(xist < 50 & ygenes > 500, "M", "unclear"))
meta <- merge(group, geo, by = "GEO_ID", sort = FALSE, suffixes = c("", "_geo"))
meta <- meta[match(group$Sample, meta$Sample), ]
meta$library_size   <- colSums(m)[meta$GEO_ID]
meta$genes_detected <- colSums(m > 0)[meta$GEO_ID]
meta$XIST_counts    <- xist[meta$GEO_ID]
meta$Ygenes_counts  <- ygenes[meta$GEO_ID]
meta$sex_inferred   <- sex_inf[meta$GEO_ID]
meta$sex_on_GEO <- "not reported"; meta$age_on_GEO <- "not reported"; meta$batch_on_GEO <- "not reported"
meta <- meta[, c("Sample", "GEO_ID", "GEO_title", "Condition", "disease_state", "tissue", "cell_type", "source_name",
                 "extracted_molecule", "library_strategy", "instrument_model", "platform", "submission_date", "BioSample", "SRA",
                 "library_size", "genes_detected", "XIST_counts", "Ygenes_counts", "sex_inferred", "sex_on_GEO", "age_on_GEO", "batch_on_GEO")]
write.csv(meta, paste0(dir_ds, "GSE253502_sample_metadata.csv"), row.names = FALSE)
if (length(not_in_counts)) write.csv(geo[geo$GEO_ID %in% not_in_counts, ], paste0(dir_ds, "GSE253502_GEO_samples_not_in_count_matrix.csv"), row.names = FALSE)
chk(all(sex_inf != "unclear"), sprintf("expression-based sex is clear for every sample: %s", paste(names(table(sex_inf)), table(sex_inf), sep = " = ", collapse = ", ")))
log <- c(log, "", "Inferred sex by group:", capture.output(print(table(meta$Condition, meta$sex_inferred))),
         "", "Library size (million reads) by group:", capture.output(print(tapply(meta$library_size / 1e6, meta$Condition, summary))))
writeLines(log, paste0(dir_ds, "GSE253502_group_file_checks.txt"))
cat(log, sep = "\n")
