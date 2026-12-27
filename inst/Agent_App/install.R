# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
required <- c("shiny","Seurat","SeuratObject","Matrix","ggplot2","DT","httr2","jsonlite","htmltools","base64enc","openxlsx","officer")
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) install.packages(missing,repos="https://cloud.r-project.org")
if(packageVersion("Seurat") < "5.0.0") stop("BERLIN requires Seurat >= 5.0.0. Update Seurat.")
message("Dependencies ready. Optional: install.packages('hdf5r') for 10x H5.")
