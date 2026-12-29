# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# BERLIN-LogiQC: check which R packages this computer has, which are missing, and how to install them.
#
# Run from inst/Agent_App (Terminal):
#   Rscript check_packages.R                 # report only; installs nothing
#   Rscript check_packages.R install         # also install what is missing in the required + recommended groups
#   Rscript check_packages.R install umapstyles trajectory   # ...plus the optional groups you name ("all" = every group)
# Or from RStudio / R:  source("check_packages.R")
#
# It writes package_check_<YYYYMMDD_HHMM>.csv next to this script and prints install commands for what is missing.
# It never reads or prints API keys; it only says whether OPENAI_API_KEY / ANTHROPIC_API_KEY are set.

pk <- function(pkg,group,source="CRAN",repo=NA,min=NA,feature="") data.frame(package=pkg,group=group,source=source,repo=repo,min_version=min,feature=feature,stringsAsFactors=FALSE)
catalog <- rbind(
  # ---- required: the app does not start without these ----
  pk("shiny","required",feature="the app"), pk("Seurat","required",min="5.0.0",feature="single-cell analysis"),
  pk("SeuratObject","required",min="5.0.0",feature="Seurat objects"), pk("Matrix","required",feature="sparse matrices"),
  pk("ggplot2","required",feature="figures"), pk("DT","required",feature="tables"), pk("httr2","required",feature="model connection"),
  pk("jsonlite","required",feature="agent messages"), pk("htmltools","required",feature="reports"), pk("base64enc","required",feature="figures in reports"),
  pk("openxlsx","required",feature="Excel downloads"), pk("officer","required",feature="PowerPoint / Word downloads"),
  pk("nlme","required",feature="replicate-aware mixed model"), pk("ggrepel","required",feature="plot labels"), pk("scales","required"),
  pk("patchwork","required",feature="multi-panel figures"),
  # ---- recommended: features switch off or fall back without them ----
  pk("harmony","recommended",feature="Harmony integration"), pk("svglite","recommended",feature="SVG downloads"),
  pk("data.table","recommended"), pk("viridis","recommended"), pk("forcats","recommended"),
  pk("SCpubr","recommended",feature="nicer dot heatmaps / UMAPs"), pk("hdf5r","recommended",feature="reading .h5 files"),
  pk("mgcv","recommended",feature="smooth trends"), pk("cluster","recommended",feature="silhouette checks"), pk("knitr","recommended",feature="Quarto report"),
  pk("UCell","recommended","Bioconductor",feature="pathway scores"), pk("edgeR","recommended","Bioconductor",feature="pseudobulk DE"),
  pk("scDblFinder","recommended","Bioconductor",feature="doublet detection"), pk("glmGamPoi","recommended","Bioconductor",feature="faster SCTransform"),
  pk("SingleCellExperiment","recommended","Bioconductor"), pk("BiocParallel","recommended","Bioconductor"),
  pk("presto","recommended","GitHub","immunogenomics/presto",feature="faster marker tests"),
  pk("DoubletFinder","recommended","GitHub","chris-mcginnis-ucsf/DoubletFinder",feature="second doublet method"),
  pk("scFlowGate","recommended","GitHub","shawlab-moffitt/scFlowGate",min="0.4.0",feature="flow-style gating (bundled copy used if not installed)"),
  # ---- optional groups (install_reference_optional.R <group>) ----
  pk("SingleR","singler","Bioconductor",feature="SingleR reference mapping"), pk("celldex","singler","Bioconductor",feature="SingleR references"),
  pk("SummarizedExperiment","singler","Bioconductor"), pk("scran","singler","Bioconductor"),
  pk("scGate","scgate","Bioconductor",feature="scGate gating"),
  pk("SeuratData","azimuth","GitHub","satijalab/seurat-data"), pk("Azimuth","azimuth","GitHub","satijalab/azimuth",feature="Azimuth mapping"),
  pk("CellChat","cellchat","GitHub","jinworks/CellChat",feature="cell-cell communication"), pk("ComplexHeatmap","cellchat","Bioconductor"),
  pk("circlize","cellchat"), pk("NMF","cellchat"), pk("ggalluvial","cellchat"),
  pk("fgsea","gsea","Bioconductor",feature="GSEA tab"),
  pk("slingshot","trajectory","Bioconductor",feature="Trajectory tab"),
  pk("SeuratDisk","h5seurat","GitHub","mojaveazure/seurat-disk",feature="h5Seurat download"),
  pk("scCustomize","umapstyles",feature="UMAP style"), pk("ggforce","umapstyles",feature="UMAP hulls"), pk("ggshadow","umapstyles",feature="UMAP glow"),
  pk("tidydr","umapstyles",feature="corner axes"), pk("ggbeeswarm","umapstyles",feature="cells as dots in box and violin plots"), pk("MetBrewer","umapstyles",feature="palettes"), pk("scico","umapstyles",feature="palettes"),
  pk("ggsci","umapstyles",feature="palettes"), pk("paletteer","umapstyles",feature="palettes"), pk("ggpointdensity","umapstyles",feature="cell density"),
  pk("ggdensity","umapstyles",feature="HDR contours"), pk("ks","umapstyles",feature="expression density fallback"), pk("hexbin","umapstyles",feature="hexagon fallback"),
  pk("alphahull","umapstyles",feature="needed by ggunchull"), pk("dbscan","umapstyles",feature="needed by ggunchull"),
  pk("dittoSeq","umapstyles","Bioconductor",feature="UMAP style"), pk("Nebulosa","umapstyles","Bioconductor",feature="expression density"),
  pk("schex","umapstyles","Bioconductor",feature="hexagon bins"), pk("ggunchull","umapstyles","GitHub","sajuukLyu/ggunchull",feature="smooth outlines"),
  pk("SCP","umapstyles_extra","GitHub","zhanghao-njmu/SCP",feature="CellDimPlot style (large)"),
  # ---- for running the unit tests ----
  pk("testthat","tests",feature="unit tests"))

`%||%` <- function(a,b) if(is.null(a) || is.na(a)) b else a
core_groups <- c("required","recommended")
args <- commandArgs(trailingOnly=TRUE); do_install <- "install" %in% args
want <- setdiff(args,"install"); if("all" %in% want) want <- unique(catalog$group)
bad <- setdiff(want,unique(catalog$group)); if(length(bad)) stop("Unknown group(s): ",paste(bad,collapse=", "),". Groups: ",paste(unique(catalog$group),collapse=", "))

# where the app is (this script's folder when run with Rscript; else the working directory)
app_dir <- tryCatch({f <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)); if(length(f)) dirname(normalizePath(f)) else getwd()},error=function(e) getwd())

# packages named in the app's code but missing from the catalog (so this list cannot silently go stale)
scan_code <- function(dir) {
  files <- c(file.path(dir,"app.R"),list.files(file.path(dir,c("R","plugins")),pattern="\\.R$",full.names=TRUE)); files <- files[file.exists(files)]
  if(!length(files)) return(character())
  txt <- unlist(lapply(files,readLines,warn=FALSE)); txt <- sub("#.*$","",txt)
  code <- gsub("\"[^\"]*\"|'[^']*'","\"\"",txt)   # ignore names inside text strings
  a <- unlist(regmatches(code,gregexpr("\\b[A-Za-z][A-Za-z0-9.]*(?=:::?)",code,perl=TRUE)))
  b <- unlist(regmatches(txt,gregexpr("(requireNamespace|library|require|ref_require)\\(\"[A-Za-z][A-Za-z0-9.]*",txt)))
  b <- sub(".*\\(\"","",b)
  base <- c("base","stats","utils","methods","grid","grDevices","graphics","tools","parallel","splines","BiocManager","remotes","rlang")
  setdiff(unique(c(a,b)),base)
}
extra <- setdiff(scan_code(app_dir),catalog$package)
if(length(extra)) catalog <- rbind(catalog,pk(extra,"used_in_code_unlisted","unknown",feature="named in the app code"))

# ---- check ----
ip <- utils::installed.packages(fields="Version")
ver <- function(p) if(p %in% rownames(ip)) ip[p,"Version"] else NA_character_
catalog$installed_version <- vapply(catalog$package,ver,"")
catalog$status <- ifelse(is.na(catalog$installed_version),"MISSING","ok")
old <- !is.na(catalog$min_version) & !is.na(catalog$installed_version) &
  mapply(function(v,m) utils::compareVersion(v,m)<0,ifelse(is.na(catalog$installed_version),"0",catalog$installed_version),ifelse(is.na(catalog$min_version),"0",catalog$min_version))
catalog$status[old] <- "TOO OLD"
# an installed package can still fail to load (broken build, missing system library): try the core ones
chk <- which(catalog$status=="ok" & catalog$group %in% core_groups)
for(i in chk) {e <- tryCatch({suppressPackageStartupMessages(loadNamespace(catalog$package[i])); ""},error=function(e) conditionMessage(e))
  if(nzchar(e)) catalog$status[i] <- paste("INSTALLED BUT FAILS TO LOAD:",substr(gsub("\\s+"," ",e),1,120))}
# scFlowGate: the app falls back to its bundled copy, so a missing package is not a problem
i <- which(catalog$package=="scFlowGate" & catalog$status %in% c("MISSING","TOO OLD"))
if(length(i) && dir.exists(file.path(app_dir,"scFlowGate"))) catalog$status[i] <- "ok"
if(length(i)) catalog$feature[i] <- paste0(catalog$feature[i],if(catalog$status[i]=="ok") " - using the bundled copy" else "")

# ---- report ----
line <- function(...) cat(...,"\n",sep="")
line("\nBERLIN-LogiQC package check  (",format(Sys.time(),"%Y-%m-%d %H:%M"),")")
line("R ",R.version$major,".",R.version$minor,if(getRversion()<"4.3.0") "   <- R 4.3 or newer is recommended" else "","   on ",R.version$platform)
line("Bioconductor: ",if(requireNamespace("BiocManager",quietly=TRUE)) as.character(BiocManager::version()) else "BiocManager not installed")
line("Quarto CLI (to render the Quarto report): ",if(nzchar(Sys.which("quarto"))) "found" else "not found (optional; https://quarto.org)")
line("OPENAI_API_KEY set: ",nzchar(Sys.getenv("OPENAI_API_KEY")),"   ANTHROPIC_API_KEY set: ",nzchar(Sys.getenv("ANTHROPIC_API_KEY")),
  "   (keys can also be pasted in the app's 'Connect a model' dialog)")
for(g in unique(catalog$group)) {
  d <- catalog[catalog$group==g,]; nm <- sum(d$status!="ok")
  line("\n== ",g,": ",nrow(d)-nm,"/",nrow(d)," ok",if(g %in% core_groups && nm) "   <- needed" else "")
  for(i in which(d$status!="ok")) line(sprintf("   %-22s %-10s %s%s",d$package[i],d$status[i],d$feature[i],
    if(!is.na(d$min_version[i])) paste0(" (needs >= ",d$min_version[i],", have ",d$installed_version[i] %||% "none",")") else ""))
}

out <- file.path(app_dir,paste0("package_check_",format(Sys.time(),"%Y%m%d_%H%M"),".csv"))
ok_write <- tryCatch({utils::write.csv(catalog,out,row.names=FALSE); TRUE},error=function(e) FALSE)
if(ok_write) line("\nFull table: ",out)

# ---- install commands for what is missing ----
cmds <- function(d) {
  d <- d[d$status!="ok" & d$source!="unknown",]; if(!nrow(d)) return(character())
  c(if(any(d$source=="CRAN")) sprintf('install.packages(c(%s))',paste0('"',d$package[d$source=="CRAN"],'"',collapse=",")),
    if(any(d$source=="Bioconductor")) sprintf('BiocManager::install(c(%s), update=FALSE, ask=FALSE)',paste0('"',d$package[d$source=="Bioconductor"],'"',collapse=",")),
    if(any(d$source=="GitHub")) sprintf('remotes::install_github("%s", upgrade="never")',d$repo[d$source=="GitHub"]))
}
missing <- catalog[catalog$status!="ok",]
if(!nrow(missing)) line("\nEverything listed is installed.") else {
  line("\nTo install what is missing, paste into R (one group at a time is easiest):")
  if(any(missing$source %in% c("Bioconductor"))) line('  if(!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")')
  if(any(missing$source %in% c("GitHub"))) line('  if(!requireNamespace("remotes", quietly=TRUE)) install.packages("remotes")')
  for(g in unique(missing$group)) {c <- cmds(catalog[catalog$group==g,]); if(length(c)) {line("  # ",g); for(x in c) line("  ",x)}}
  if(any(missing$source=="unknown")) line("  # used_in_code_unlisted: check these names by hand (may be optional): ",paste(missing$package[missing$source=="unknown"],collapse=", "))
  line("A package that is 'INSTALLED BUT FAILS TO LOAD' usually needs reinstalling: install.packages(\"<name>\") or BiocManager::install(\"<name>\", force=TRUE).")
}

# ---- optional: install ----
if(do_install) {
  groups <- unique(c(core_groups,want)); todo <- catalog[catalog$group %in% groups & catalog$status!="ok" & catalog$source!="unknown",]
  if(!nrow(todo)) line("\nNothing to install for: ",paste(groups,collapse=", ")) else {
    line("\nInstalling for: ",paste(groups,collapse=", "))
    repos <- "https://cloud.r-project.org"
    if(any(todo$source=="Bioconductor") && !requireNamespace("BiocManager",quietly=TRUE)) install.packages("BiocManager",repos=repos)
    if(any(todo$source=="GitHub") && !requireNamespace("remotes",quietly=TRUE)) install.packages("remotes",repos=repos)
    cr <- todo$package[todo$source=="CRAN"]; if(length(cr)) install.packages(cr,repos=repos)
    bc <- todo$package[todo$source=="Bioconductor"]; if(length(bc)) BiocManager::install(bc,update=FALSE,ask=FALSE)
    for(r in todo$repo[todo$source=="GitHub"]) tryCatch(remotes::install_github(r,upgrade="never"),error=function(e) line("  could not install ",r,": ",conditionMessage(e)))
    still <- todo$package[!vapply(todo$package,requireNamespace,TRUE,quietly=TRUE)]
    line(if(length(still)) paste("\nStill missing after install:",paste(still,collapse=", ")) else "\nAll requested packages now load. Restart R before running the app.")
  }
}
invisible(catalog)
