# Primary historical PCA block. Run after the corresponding original DESeq2 script.
library(ggplot2)
library(mmalign)
library(io)

input_group <- read.delim("run/legacy/PD/datasets/PD_vs_Control_group.tsv")
input_matrix <- as.matrix(read.csv("run/legacy/PD/output_raw/PD_vs_Control_logcpm_geneid.csv",
                                  row.names = 1, check.names = FALSE))
stopifnot(setequal(colnames(input_matrix), input_group$Sample))
input_group <- input_group[match(colnames(input_matrix), input_group$Sample), ]
rownames(input_group) <- input_group$Sample
filename <- "run/legacy/PD/output_raw/PD_vs_Control"
width <- 6

#---- pca function--------------------------------------------------------------
pca <- function(input_matrix,input_group,width,filename){
  pc <- mmalign::pca(input_matrix)
  qdraw(
    #mmalign::pca_plot(pc, input_group, aes(color=Condition) ) +
    mmalign::pca_text_plot(pc, input_group, aes(label=Sample) ) +  
      coord_fixed(),
    width = width,
    file = insert(filename, tag=c("pca"), ext="pdf")
  )
}

#---- NEW PCA pca -----------------------------------------------------------------------
pca(input_matrix,input_group,width,filename)
