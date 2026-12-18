out <- "run/KLF2"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
x <- readRDS("run/integrated/01_QC_batch_confounding/sample_level_logCPM.rds")
ind_path <- "run/independent/02_DGE/GSE253502_T2D_vs_Control_logcpm_geneid.csv"
ind <- as.matrix(read.csv(ind_path,row.names=1,check.names=FALSE))
metadata <- read.csv("run/independent/datasets/GSE253502_sample_metadata.csv")
extract <- function(dataset,mat,meta,key,source) {
  ids <- as.character(meta[[key]])
  stopifnot(!anyDuplicated(ids),setequal(ids,colnames(mat)), "10365" %in% rownames(mat))
  data.frame(dataset,GeneId="10365",analysis_sample=ids,GEO_ID=meta$GEO_ID,
             Condition=meta$Condition,logCPM=as.numeric(mat["10365",ids]),source)
}
rds <- "run/integrated/01_QC_batch_confounding/sample_level_logCPM.rds"
result <- rbind(extract("GSE156061",x$t2d_lc,x$t2d_s,"Sample",paste(rds,"t2d_lc")),
                extract("GSE184956",x$gba_lc,x$gba_s,"GEO_ID",paste(rds,"gba_lc")),
                extract("GSE253502",ind,metadata,"Sample",ind_path))
stopifnot(nrow(result)==66,all(is.finite(result$logCPM)))
write.csv(result,file.path(out,"sample_expression.csv"),row.names=FALSE)
