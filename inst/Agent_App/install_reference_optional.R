# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Run separately only for the optional method(s) requested.
# Rscript install_reference_optional.R singler scgate
# Rscript install_reference_optional.R azimuth
# Rscript install_reference_optional.R cellchat   (cell-cell communication, Connectivity tab)
# Rscript install_reference_optional.R gsea       (fgsea, GSEA tab)
# Rscript install_reference_optional.R trajectory (slingshot, Trajectory tab)
# Rscript install_reference_optional.R umapstyles (Embedding tab > UMAP styles)
args<-commandArgs(trailingOnly=TRUE)
if(!length(args)) args<-c("singler","scgate")
stopifnot(all(args %in% c("singler","scgate","azimuth","cellchat","gsea","trajectory","umapstyles")))
if("singler" %in% args||"scgate" %in% args||"cellchat" %in% args||"gsea" %in% args||"trajectory" %in% args||"umapstyles" %in% args) {
  if(!requireNamespace("BiocManager",quietly=TRUE)) install.packages("BiocManager",repos="https://cloud.r-project.org")
}
if("singler" %in% args) BiocManager::install(c("SingleR","celldex","SummarizedExperiment","scran"),ask=FALSE,update=FALSE)
if("scgate" %in% args) BiocManager::install("scGate",ask=FALSE,update=FALSE)
if("azimuth" %in% args) {
  if(!requireNamespace("remotes",quietly=TRUE)) install.packages("remotes",repos="https://cloud.r-project.org")
  if(!requireNamespace("SeuratData",quietly=TRUE)) remotes::install_github("satijalab/seurat-data",upgrade="never")
  if(!requireNamespace("Azimuth",quietly=TRUE)) remotes::install_github("satijalab/azimuth",upgrade="never")
}
if("cellchat" %in% args) {
  cran <- c("NMF","circlize","ggalluvial","sna","ggnetwork","svglite","ggpubr","collapse","RSpectra","FNN","shape","irlba","future.apply","pbapply","remotes")
  miss <- cran[!vapply(cran,requireNamespace,TRUE,quietly=TRUE)]; if(length(miss)) install.packages(miss,repos="https://cloud.r-project.org")
  BiocManager::install(c("ComplexHeatmap","BiocNeighbors","BiocGenerics"),ask=FALSE,update=FALSE)
  if(!requireNamespace("CellChat",quietly=TRUE)) remotes::install_github("jinworks/CellChat",upgrade="never")
}
if("gsea" %in% args) BiocManager::install("fgsea",ask=FALSE,update=FALSE)
if("trajectory" %in% args) BiocManager::install("slingshot",ask=FALSE,update=FALSE)
if("umapstyles" %in% args) {
  cran <- c("SCpubr","scCustomize","ggforce","ggbeeswarm","ggshadow","tidydr","MetBrewer","scico","ggsci","paletteer","ggpointdensity","ggdensity","ks","hexbin","viridis","patchwork","alphahull","dbscan","remotes")
  miss <- cran[!vapply(cran,requireNamespace,TRUE,quietly=TRUE)]; if(length(miss)) install.packages(miss,repos="https://cloud.r-project.org")
  bioc <- c("dittoSeq","Nebulosa","schex"); miss <- bioc[!vapply(bioc,requireNamespace,TRUE,quietly=TRUE)]
  if(length(miss)) BiocManager::install(miss,ask=FALSE,update=FALSE)
  if(!requireNamespace("ggunchull",quietly=TRUE)) remotes::install_github("sajuukLyu/ggunchull",upgrade="never")
  # SCP is large (many dependencies); install it only if you want its CellDimPlot style:
  # remotes::install_github("zhanghao-njmu/SCP",upgrade="never")
}
message("Optional method installation attempted. Check package loading and reference download compatibility before deployment.")
