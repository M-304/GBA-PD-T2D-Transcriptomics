# Software environment

The archived-output scripts were tested with Python 3.14.6 and the versions in [requirements.txt](requirements.txt). Use those versions in a compatible existing environment for the closest match. The Python path for regenerating plots does not require R packages.

The preserved R scripts use the packages in [R_packages.txt](R_packages.txt). The carrier and independent DESeq2 session records identify R 4.6.2, DESeq2 1.52.0 and edgeR 4.10.7. The integrated GSEA methods record identifies fgsea 1.38.0 and the MSigDB input is from msigdbr 7.5.1. The independent ORA ran in base R 4.6.1, and the repository syntax check used R 4.6.1. The original T2D and PD run sessions do not establish a complete historical package environment. Legacy `mmalign` and `io` versions are not recorded.

Install dependencies only in an environment you manage. R scripts do not install packages. Bioconductor provides DESeq2, edgeR, fgsea, ComplexHeatmap, clusterProfiler and optional GEOquery/Biobase. The legacy PCA helpers are only needed by `legacy_*_pca.R`; `mmalign` was referenced from `djhshih/mmalign` on Bitbucket. The exact MSigDB retrieval version and local input layout are described in the [data instructions](../data/README.md).
