# Repository copy of the original DESeq2 script. Run from the repository root.
library(DESeq2)
library(edgeR)
library(dplyr)
#library(clusterProfiler)
library(tidyverse)


path_input_data <- 'run/legacy/T2D/datasets/' 
path_output_raw <- 'run/legacy/T2D/output_raw/' 
path_output_report <- 'run/legacy/T2D/output_report/'
project<-'T2D_vs_Control'
condition_1 <- 'T2D'
condition_2 <- 'Control'
cutoff_fdr <- 0.05 
cutoff_logFC <- 0.585
cutoff_gsea <- 0.25

for (path in c(path_input_data, path_output_raw, path_output_report)) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}



# Import raw count matrix
counts <- read.delim(
  "data/local/GSE156061_raw_counts_GRCh38.p13_NCBI.tsv.gz",
  header = TRUE,
  check.names = FALSE
)


# Match published GEO accessions explicitly to the archived analysis order.
metadata <- read.csv("data/metadata/GSE156061_group.csv")
stopifnot(setequal(names(counts)[-1], metadata$GEO_ID))
group <- metadata
rownames(group) <- group$Sample
group$Condition <- factor(group$Condition, levels = c("Control", "T2D"))
annotation <- read.delim("data/local/Human.GRCh38.p13.annot.tsv", check.names = FALSE)
gene_annotation <- data.frame(GeneID = annotation$GeneID, GeneSymbol = annotation$Symbol)

#-----------------------------------------dds----------------------------------------------------------
cts <- counts[, metadata$GEO_ID, drop = FALSE]
rownames(cts) <- counts$GeneID
colnames(cts) <- metadata$Sample
write.csv(
  cts,
  "run/legacy/T2D/datasets/GSE156061_raw_counts_cleaned.csv",
  row.names = TRUE
)

ncol(cts)==nrow(group) # To validate, it should be TRUE
all(rownames(group)== colnames(cts)) # To validate, should be TRUE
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
write.csv(res_diff,paste0(path_output_raw,project,'_diff.csv'), row.names=FALSE)
