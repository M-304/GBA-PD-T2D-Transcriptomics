# Repository copy of the original DESeq2 script. Run from the repository root.
library(DESeq2)
library(edgeR)
library(dplyr)
#library(clusterProfiler)
library(tidyverse)


path_input_data <- 'run/legacy/PD/datasets/' 
path_output_raw <- 'run/legacy/PD/output_raw/' 
path_output_report <- 'run/legacy/PD/output_report/'
project<-'PD_vs_Control'
condition_1 <- 'PD'
condition_2 <- 'Control'
cutoff_fdr <- 0.05 
cutoff_logFC <- 0.585
cutoff_gsea <- 0.25

for (path in c(path_input_data, path_output_raw, path_output_report)) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

# Import raw count matrix
counts <- read.delim("data/local/GSE184956_raw_counts_GRCh38.p13_NCBI.tsv.gz",
  header = TRUE,
  check.names = FALSE
)

#------------- Creating raw counts for two separate analysis, PD vs Control and Carrier vs Control
PD_samples <- c(
  "GSM5602427",
  "GSM5602429",
  "GSM5602431",
  "GSM5602432",
  "GSM5602434"
)

Control_samples <- c(
  "GSM5602426",
  "GSM5602428",
  "GSM5602433",
  "GSM5602436"
)

# Select PD followed by Control
selected_samples <- c(PD_samples, Control_samples)

# Extract GeneID and selected samples
PD_Control_counts <- counts[, c("GeneID", selected_samples)]

# Rename sample columns
colnames(PD_Control_counts) <- c(
  "GeneID",
  paste0("Sample_", seq_along(selected_samples))
)

write.table(
  PD_Control_counts,paste0(path_input_data,project,"_raw_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Define carrier samples
Carrier_samples <- c(
  "GSM5602425",
  "GSM5602430",
  "GSM5602435",
  "GSM5602437"
)

# Carrier followed by Control
selected_samples_carrier <- c(
  Carrier_samples,
  Control_samples
)

# Extract GeneID and selected samples
Carrier_Control_counts <- counts[
  , c("GeneID", selected_samples_carrier)
]

# Rename sample columns
colnames(Carrier_Control_counts) <- c(
  "GeneID",
  paste0("Sample_", seq_along(selected_samples_carrier))
)

write.table(
  Carrier_Control_counts,paste0(path_input_data,"Carrier_vs_Control_raw_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ----------------- Metadata for both comparisons---
PD_Control_metadata <- data.frame(
  Sample = paste0("Sample_", seq_along(selected_samples)),
  GEO_ID = selected_samples,
  Condition = c(
    rep("PD", length(PD_samples)),
    rep("Control", length(Control_samples))
  )
)
write.table(
  PD_Control_metadata, paste0(path_input_data,"PD_vs_Control_group.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)



Carrier_Control_metadata <- data.frame(
  Sample = paste0("Sample_", seq_along(selected_samples_carrier)),
  GEO_ID = selected_samples_carrier,
  Condition = c(
    rep("Carrier", length(Carrier_samples)),
    rep("Control", length(Control_samples))
  )
)
write.table(
  Carrier_Control_metadata,paste0(path_input_data,"Carrier_vs_Control_group.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)




#---------------------------------------Group file and annotation file--------------------------------------
group <- read.delim(paste0(path_input_data,'PD_vs_Control_group.tsv'),header = TRUE, check.names = FALSE,
                    row.names=1)

annotation <- read.delim("data/local/Human.GRCh38.p13.annot.tsv", header = TRUE, check.names = FALSE)
colnames(annotation)[colnames(annotation) == "Symbol"] <- "GeneSymbol"
gene_annotation <- annotation[, 1:2]

#-----------------------------------------dds----------------------------------------------------------
cts=read.delim(paste0(path_input_data,"PD_vs_Control_raw_counts.tsv"),row.names = 1,
                header = TRUE,
                check.names = FALSE)

ncol(cts)==nrow(group) # To validate
all(rownames(group)== colnames(cts)) # To validate
dds <- DESeqDataSetFromMatrix(countData = cts,
                              colData = group,
                              design = ~ Condition)
keep <- rowSums(counts(dds)) >= 10 
dds <- dds[keep,]


#---------------------------------------------------logcpm------------------------------------------------------
y <- DGEList(counts = counts(dds), group = factor(group$Condition)) %>%
  calcNormFactors()
logcpm <- cpm(y, log=TRUE) #------------------Proceed for PCA first with logcpm containing gene IDs, since there were same gene symbols for more than one GeneIDs

row_name <- data.frame(GeneID = row.names(logcpm)) %>%
  merge(gene_annotation, by = "GeneID")
row_name <- row_name[order(row_name$GeneID), ]

# Check for duplicated gene symbols
sum(duplicated(row_name$GeneSymbol))
unique(row_name$GeneSymbol[duplicated(row_name$GeneSymbol)])

logcpm=logcpm[order(rownames(logcpm)),]
identical(row_name$GeneID, rownames(logcpm))

logcpm_z <- t(scale(t(logcpm)))
write.csv(logcpm_z, paste0(path_output_raw,project,'_heatmap.csv'))

write.csv(logcpm, paste0(path_output_raw,project,'_logcpm_geneid.csv'))
row.names(logcpm) = row_name$GeneSymbol
write.csv(logcpm, paste0(path_output_raw,project,'_logcpm.csv'))



#--------------------------------------------Differential expressed genes-------------------------------
dds <- DESeq(dds)
res <- results(dds, contrast = c('Condition',condition_1,condition_2))
res <- as.data.frame(res)
res$GeneId <- row.names(res)

res$GeneSymbol <- row_name$GeneSymbol[match(res$GeneId, row_name$GeneID)]

res <- res[, c("GeneId", "GeneSymbol",
               setdiff(colnames(res), c("GeneId", "GeneSymbol")))]
  
res$change = ifelse(res$padj < cutoff_fdr & res$log2FoldChange >= cutoff_logFC,'Up',
                    ifelse(res$padj < cutoff_fdr & res$log2FoldChange <= -cutoff_logFC,'Down','NS'))
#gsea <- dplyr::select(res,'gene_name','stat') 
#write.table(gsea,paste0(path_output_raw,project,'_gsea.rnk'), row.names = FALSE, sep='\t') #Remove the column names in this file for GSEA 
write.csv(res, paste0(path_output_raw,project,'_deseq2.csv'), row.names = FALSE)
res_diff = subset(res, change == 'Up' | change == 'Down')
write.csv(res_diff,paste0(path_output_raw,project,'_diff_.585_log2fc.csv'), row.names=FALSE)
