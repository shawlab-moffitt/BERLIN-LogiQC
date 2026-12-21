# Run separately only for the optional method(s) requested.
# Rscript install_reference_optional.R singler scgate
# Rscript install_reference_optional.R azimuth
args<-commandArgs(trailingOnly=TRUE)
if(!length(args)) args<-c("singler","scgate")
stopifnot(all(args %in% c("singler","scgate","azimuth")))
if("singler" %in% args||"scgate" %in% args) {
  if(!requireNamespace("BiocManager",quietly=TRUE)) install.packages("BiocManager",repos="https://cloud.r-project.org")
}
if("singler" %in% args) BiocManager::install(c("SingleR","celldex","SummarizedExperiment","scran"),ask=FALSE,update=FALSE)
if("scgate" %in% args) BiocManager::install("scGate",ask=FALSE,update=FALSE)
if("azimuth" %in% args) {
  if(!requireNamespace("remotes",quietly=TRUE)) install.packages("remotes",repos="https://cloud.r-project.org")
  if(!requireNamespace("SeuratData",quietly=TRUE)) remotes::install_github("satijalab/seurat-data",upgrade="never")
  if(!requireNamespace("Azimuth",quietly=TRUE)) remotes::install_github("satijalab/azimuth",upgrade="never")
}
message("Optional method installation attempted. Check package loading and reference download compatibility before deployment.")
