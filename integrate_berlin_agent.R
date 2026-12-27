#!/usr/bin/env Rscript
# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Apply only new BERLIN app and package launcher files to a local BERLIN clone.
# No network, no git push, no package installation, no destructive replacements.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1) stop("Usage: Rscript integrate_berlin_agent.R /path/to/BERLIN")
script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
if(is.na(script)) stop("Run this integration helper with Rscript.")
src <- dirname(normalizePath(script,mustWork=TRUE))
dest <- normalizePath(args[1],mustWork=TRUE)
desc <- file.path(dest,"DESCRIPTION")
if(!file.exists(desc)||!file.exists(file.path(dest,"NAMESPACE"))) stop("Destination is not a package root.")
dcf <- read.dcf(desc)
if(!identical(unname(dcf[1,"Package"]),"BERLIN")) stop("Destination DESCRIPTION must identify BERLIN.")
add <- c("inst/Agent_App","R/berlin_agent_app.R","man/berlin_agent_app.Rd")
if(any(file.exists(file.path(dest,add))|dir.exists(file.path(dest,add)))) stop("Agent app or launcher already exists. Review and merge manually; nothing overwritten.")
if(!all(file.exists(file.path(src,add)))) stop("Incomplete update bundle.")
for(d in c("inst","R","man")) if(!dir.exists(file.path(dest,d))) stop("Missing package folder: ",d)
# Build dependency amendments in memory prior to any file operation.
dcf <- as.list(dcf[1,])
append_deps <- function(current,more) {
 old<-if(is.null(current)||is.na(current)||!nzchar(current)) character() else trimws(strsplit(current,",",fixed=TRUE)[[1]])
 pkg<-trimws(sub("\\s*\\(.*$","",old))
 paste(c(old,more[!more %in% pkg]),collapse=",\n    ")
}
dcf$Imports <- append_deps(dcf$Imports,c("httr2","jsonlite","htmltools","base64enc"))
dcf$Suggests <- append_deps(dcf$Suggests,c("scDblFinder","SummarizedExperiment","hdf5r","Azimuth","SeuratData","Rtsne","scFlowGate"))
# scFlowGate is on GitHub, not CRAN: Remotes lets remotes::install_local(dependencies=TRUE) find it.
dcf$Remotes <- append_deps(dcf$Remotes,"shawlab-moffitt/scFlowGate")
if(identical(dcf$Version,"0.0.0.9000")) dcf$Version <- "0.0.0.9001"
old_namespace<-readLines(file.path(dest,"NAMESPACE"),warn=FALSE)
new_namespace<-if(any(grepl("^export\\(berlin_agent_app\\)",old_namespace)))old_namespace else c(old_namespace,"export(berlin_agent_app)")
if(!file.copy(file.path(src,"inst","Agent_App"),file.path(dest,"inst"),recursive=TRUE,overwrite=FALSE)) stop("App copy failed.")
if(!file.copy(file.path(src,"R","berlin_agent_app.R"),file.path(dest,"R"),overwrite=FALSE)) stop("Launcher copy failed.")
if(!file.copy(file.path(src,"man","berlin_agent_app.Rd"),file.path(dest,"man"),overwrite=FALSE)) stop("Manual copy failed.")
write.dcf(as.data.frame(dcf,stringsAsFactors=FALSE),desc)
writeLines(new_namespace,file.path(dest,"NAMESPACE"))
rd<-file.path(dest,"README.md")
intro<-c("","## BERLIN agent-assisted workbench","","The new agent-assisted app is available at `inst/Agent_App`. See [the integration guide](inst/Agent_App/BERLIN_INTEGRATION.md).","","```r","BERLIN::berlin_agent_app()","```","","The original functions and UMAP app remain intact. The API is optional and all QC/identity approvals are human-only.")
if(file.exists(rd)&&!any(grepl("^## BERLIN agent-assisted workbench",readLines(rd,warn=FALSE)))) cat(paste(intro,collapse="\n"),"\n",file=rd,append=TRUE)
cat("BERLIN agent source integrated locally. Review git diff, install dependencies, run tests, then launch BERLIN::berlin_agent_app().\n")
