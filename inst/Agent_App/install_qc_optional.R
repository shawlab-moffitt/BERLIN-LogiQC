# Optional, only needed for actual scDblFinder doublet scoring.
if(!requireNamespace("BiocManager",quietly=TRUE)) install.packages("BiocManager",repos="https://cloud.r-project.org")
BiocManager::install(c("SingleCellExperiment","scDblFinder","BiocParallel"),ask=FALSE,update=FALSE)
