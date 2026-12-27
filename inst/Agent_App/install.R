# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
required <- c("shiny","Seurat","SeuratObject","Matrix","ggplot2","DT","httr2","jsonlite","htmltools","base64enc","openxlsx","officer")
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) install.packages(missing,repos="https://cloud.r-project.org")
if(packageVersion("Seurat") < "5.0.0") stop("BERLIN requires Seurat >= 5.0.0. Update Seurat.")
# scFlowGate (flow-cytometry-style gating) is its own package; the app also carries a bundled copy, used when it is not installed.
if(!requireNamespace("scFlowGate",quietly=TRUE) || packageVersion("scFlowGate") < "0.4.0") {
  if(!requireNamespace("remotes",quietly=TRUE)) install.packages("remotes",repos="https://cloud.r-project.org")
  ok <- tryCatch({remotes::install_github("shawlab-moffitt/scFlowGate",upgrade="never",quiet=TRUE); TRUE},error=function(e) FALSE)
  message(if(ok) "scFlowGate installed from GitHub." else "scFlowGate could not be installed from GitHub; the copy in the app's scFlowGate folder will be used.")
}
message("Dependencies ready. Optional: install.packages('hdf5r') for 10x H5.")
