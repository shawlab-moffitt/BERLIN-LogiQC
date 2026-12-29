# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Quarto export: a ZIP with an executable Quarto document that re-runs this session's analysis from the input file,
# the exact BERLIN-LogiQC source used (R/, plugins/, knowledge/), and the recorded decisions that cannot be recomputed
# (model outputs, researcher-entered context and design). The data file itself is not included.
#
# Replay rules (in audit-log order):
#  - every successful tool call that changes the analysis is re-run with its recorded arguments (step());
#  - researcher settings that are not tools (annotation context, QC configuration, comparison design, expression
#    values, playbook context, saved cell subsets) are re-applied as explicit R calls;
#  - model steps (agent marker reading, three-agent debate, AI-harmonized annotation, report summaries) are restored
#    from recorded_decisions.rds, because a model will not give the same answer twice; the deterministic parts
#    around them (rule-based harmonization, staging) are re-run.
# The document ends by comparing the replayed clusters and labels with the ones recorded in the app.

qx_r <- function(x) paste(deparse(x,width.cutoff=500L,control=c("keepNA","niceNames","showAttributes")),collapse="\n")
qx_read_only <- function(tool) exists(tool,registry,inherits=FALSE) && !isTRUE(registry[[tool]]$mutates)
qx_model_steps <- c(agent_marker_annotation="Agent marker reading (language model)",annotation_debate="Three-agent debate (language model)",
  annotation_harmonize="AI review of the harmonized annotation (language model)",report_summaries="AI-written report summaries (language model)")

qx_recorded <- function(s) {
  ca <- s$cell_annotation; h <- ca$harmonized; if(!is.null(h)) h$gene_evidence <- NULL
  runs <- s$reference$runs %||% list(); am <- runs[vapply(runs,function(r) identical(r$method,"Agent marker reading"),TRUE)]
  sub <- Filter(function(g) identical(g$source,"subset"),s$condition$groupings %||% list())
  list(created=format(Sys.time(),tz="UTC",usetz=TRUE),berlin_revision=s$revision,source=s$source,
    annotation_context=ca$context,playbook_context=s$playbook$context,condition_design=s$condition$design,
    agent_markers=list(cell_annotation=ca$agent_markers,runs=am),debate=ca$debate,harmonized=h,harmonized_levels=ca$harmonized_levels,reports_ai=s$reports$ai,subsets=sub,
    check=list(clusters=if(!is.null(s$object)) setNames(as.character(s$object$seurat_clusters),colnames(s$object)) else NULL,
      harmonized=if(!is.null(h)) (h$final %||% h$rules)[,c("cluster","harmonized_label")] else NULL,n_cells=if(!is.null(s$object)) ncol(s$object) else NA))
}

# One chunk per replayed event.
qx_chunks <- function(s) {
  ev <- Filter(function(e) identical(e$status,"OK"),s$audit %||% list()); out <- list(); i <- 0L
  add <- function(title,code,note="") {i <<- i+1L; out[[i]] <<- list(title=title,code=code,note=note)}
  for(e in ev) {
    t <- e$tool; a <- e$args %||% list()
    if(t=="load_data") next
    if(exists(t,registry,inherits=FALSE)) {
      if(qx_read_only(t)) next
      add(paste0("`",t,"`"),paste0("s <- step(s, \"",t,"\", ",qx_r(a),")"),registry[[t]]$description)
    } else if(t=="confirm_annotation_context") {
      add("Annotation context (researcher)","c0 <- recorded$annotation_context\ns <- ann_configure(s, c0$organism, c0$specimen, c0$enrichment, c0$model,\n  paste(c0$expected, collapse = \",\"), paste(c0$unexpected, collapse = \",\"), c0$notes)",
        "Study context entered or confirmed by the researcher (organism, specimen, sorted population, expected cell types).")
    } else if(t=="configure_qc") {
      add("QC configuration (researcher)",paste0("s <- do.call(qc_configure, c(list(s), ",qx_r(a),"))"),"Capture field, preparation, data kind and expected doublet rate.")
    } else if(t=="configure_playbook") {
      add("Study context for the QC playbook (researcher)","s <- pb_configure(s, recorded$playbook_context)","")
    } else if(t=="configure_condition_design") {
      add("Comparison design (researcher)",paste0("d0 <- recorded$condition_design\ns <- cmp_set_design(s, ",qx_r(a$condition)," , ",qx_r(a$reference),", ",qx_r(a$test),", ",qx_r(a$replicate %||% "none"),", d0$descriptions %||% \"\")"),"")
    } else if(t=="set_expression_values") {
      add("Expression values for markers and plots (researcher)",paste0("s <- set_expression_values(s, ",qx_r(a$values),")"),"")
    } else if(t=="save_cell_subset") {
      add(paste0("Saved cell subset '",a$name,"' (researcher)"),paste0("s$condition$groupings[[",qx_r(paste0("subset:",a$name)),"]] <- recorded$subsets[[",qx_r(paste0("subset:",a$name)),"]] %||% recorded$subsets[[",qx_r(a$name),"]]"),
        paste("Cells chosen in the metadata explorer:",a$filter %||% ""))
    } else if(t=="agent_marker_annotation") {
      add(qx_model_steps[[t]],"s$cell_annotation$agent_markers <- recorded$agent_markers$cell_annotation\nfor(nm in names(recorded$agent_markers$runs)) s$reference$runs[[nm]] <- recorded$agent_markers$runs[[nm]]",
        "Restored from the recorded model output (not re-run).")
    } else if(t=="annotation_debate") {
      add(qx_model_steps[[t]],"s$cell_annotation$debate <- recorded$debate\ns <- ann_stage_debate(s)","Debate result restored from the recording; staging re-run.")
    } else if(t=="annotation_harmonize") {
      add(qx_model_steps[[t]],"s <- harmonize_annotation(s)            # rule-based step, re-run\ns$cell_annotation$harmonized$final  <- recorded$harmonized$final   # model review, restored\ns$cell_annotation$harmonized$source <- recorded$harmonized$source\ns <- harm_write(s)\ns <- ann_stage_harmonized(s)",
        "Rule-based harmonization re-run; the model's review restored from the recording.")
    } else if(t=="annotation_harmonize_levels") {
      add("Harmonized annotation at every resolution, with AI review (language model)","s$cell_annotation$harmonized_levels <- recorded$harmonized_levels
for(nm in names(s$cell_annotation$harmonized_levels)) s <- level_write(s, nm)",
        "Per-resolution labels restored from the recording (the model review is not re-run).")
    } else if(t=="report_summaries") {
      add(qx_model_steps[[t]],"s$reports$ai <- recorded$reports_ai","Restored from the recording.")
    }
  }
  out
}

qx_figure_chunks <- function(s) {
  f <- list(); add <- function(lbl,cap,code,w=8,h=5) f[[length(f)+1]] <<- list(label=lbl,cap=cap,code=code,w=w,h=h)
  if(!is.null(s$qc_diagnostics)) {add("fig-qc-depth","UMI counts against detected genes per cell.","qc_depth_plot(s)",9,5.5)
    add("fig-qc-mito","Mitochondrial read fraction against depth.","qc_mito_depth_plot(s)",9,5.5); add("fig-qc-capture","QC metrics per capture.","qc_capture_plot(s)",10,5.5)}
  if(!is.null(s$qc_diagnostics$cell_cycle)) add("fig-qc-cell-cycle","Cell-cycle phase per capture and S/G2M scores per cell.","qc_cell_cycle_plot(s)",11,4.8)
  if(!is.null(s$qc_applied)) add("fig-qc-retention","Cells retained per capture.","qc_retention_plot(s)",9,5)
  if(at_least(s,"clustered")) {add("fig-umap",paste0("UMAP (embedding: ",fp_emb_desc(s,"umap"),") coloured by metadata column ",fp_col_desc(s,"seurat_clusters"),"."),"Seurat::DimPlot(s$object, reduction = \"umap\", label = TRUE, pt.size = .5) + plot_style() + ggplot2::theme(aspect.ratio = 1)",8,7)
    if(!is.null(s$clustering)) add("fig-tree","Cluster tree across the kept resolutions.","cl_tree_plot(s)",9,6)}
  if(!is.null(s$integration)) add("fig-integration","UMAP before and after integration.","integration_umaps(s, \"batch\")",11,5.5)
  if(!is.null(s$berlin$dotplot)) {z <- be_dot_size(s); add("fig-markers","Top upregulated markers per cluster.","be_dot_fig(s, \"scaled\", style = \"scpubr\")",z[["width"]],z[["height"]])}
  ge <- s$cell_annotation$harmonized$gene_evidence
  if(!is.null(s$cell_annotation$harmonized)) add("fig-harm-umap",paste0("UMAP (embedding: ",fp_emb_desc(s,"umap"),") coloured by metadata column harmonized_label."),"Seurat::DimPlot(s$object, reduction = \"umap\", group.by = \"harmonized_label\", pt.size = .5) + plot_style() + ggplot2::theme(aspect.ratio = 1)",11,7)
  if(!is.null(ge)) {z <- harm_gene_dot_size(s); add("fig-gene-evidence","Genes supporting each cluster's harmonized label.","harm_gene_dotplot(s)",z[["width"]],z[["height"]])
    if(!identical(ge$split,"none")) {z <- harm_gene_dot_size(s,TRUE); add("fig-gene-evidence-split",paste("Same genes split by",ge$split,"."),"harm_gene_dotplot_split(s)",z[["width"]],z[["height"]])}}
  if(!is.null(s$gsea$results)) add("fig-gsea","GSEA per cell type (NES; ring = FDR < 0.05).","gsea_fig_dot(s, top = 25)",gsea_dot_size(s,NULL,25)[["width"]],gsea_dot_size(s,NULL,25)[["height"]])
  if(!is.null(s$cellchat)) {add("fig-cellchat-circle","CellChat: number and strength of interactions between annotated cell types.","cc_fig_circle(s)",11,5.5)
    add("fig-cellchat-roles","CellChat: outgoing and incoming strength per cell type.","cc_fig_role_scatter(s)",7,6)
    if(!is.null(s$cellchat$merged)) {add("fig-cellchat-diff","CellChat: change in interactions between conditions.","cc_fig_diff_circle(s)",11,5.5)
      add("fig-cellchat-flow","CellChat: information flow per pathway in each condition.","cc_fig_flow(s)",12,cc_fig_size(s,"flow")[["height"]])}}
  if(length(s$cell_annotation$harmonized_levels)) add("fig-levels","Harmonized label per cluster at each kept resolution.","level_umap_grid(s)",16,6*ceiling(length(s$cell_annotation$harmonized_levels)/2))
  if(!is.null(s$programs)) add("fig-programs","Functional program scores (UCell), z-scored across clusters.","prog_heatmap(s)",10,2.5+0.4*length(unique(s$object$seurat_clusters)))
  if(!is.null(s$condition$composition)) add("fig-composition","Cluster proportions per replicate.","cmp_composition_plot(s, \"bars\")",9,5.5)
  x <- s$condition$diffexp
  if(!is.null(x)) {top <- head(x$summary$group[order(-(x$summary$up_in_test+x$summary$down_in_test))],2)
    for(g in top) add(paste0("fig-volcano-",gsub("[^A-Za-z0-9]","-",g)),paste0("Volcano plot, ",cmp_group_title(x,g),"."),paste0("cmp_volcano(s, ",qx_r(g),")"),7,5.5)}
  f
}

quarto_document <- function(s,input_name) {
  ch <- qx_chunks(s); fg <- qx_figure_chunks(s); m <- tryCatch(methods_text(s),error=function(e) NULL)
  src <- qx_source_files()
  yaml <- c("---",paste0("title: \"BERLIN-LogiQC analysis: ",gsub("\"","'",s$upload_name %||% s$source %||% "single-cell data"),"\""),
    paste0("subtitle: \"Executable record of the analysis exported ",format(Sys.time(),"%Y-%m-%d %H:%M %Z"),"\""),
    "format:","  html:","    toc: true","    toc-depth: 2","    code-fold: show","    code-tools: true","    embed-resources: true","    df-print: paged",
    "execute:","  warning: false","  message: false","  cache: false",
    "params:",paste0("  input: \"",gsub("\"","",input_name),"\""),"  berlin_dir: \"berlin\"","  recorded: \"recorded_decisions.rds\"","---","")
  b <- c(
    "This document re-runs the analysis performed in BERLIN-LogiQC, step by step, from the input data file.",
    "It uses the exact BERLIN-LogiQC source code of the session (folder `berlin/`), so every function called below can be read there.",
    "Steps that depended on a language model are not re-run (a model does not give the same answer twice): their recorded outputs are restored from `recorded_decisions.rds` and marked as such.",
    "The section *Reproducibility check* compares the replayed clusters and labels with those recorded in the app.","",
    "Render with:","","```bash",paste0("quarto render BERLIN_analysis.qmd -P input:/path/to/",basename(input_name)),"```","",
    "# Setup","",
    "```{r}","#| label: setup",
    "input_file <- normalizePath(params$input, mustWork = TRUE)",
    "berlin_dir <- normalizePath(params$berlin_dir, mustWork = TRUE)",
    "recorded   <- readRDS(normalizePath(params$recorded, mustWork = TRUE))",
    "suppressPackageStartupMessages({library(shiny); library(Seurat); library(ggplot2)})",
    "Sys.setenv(BERLIN_APP_DIR = berlin_dir)",
    "old_wd <- setwd(berlin_dir)   # BERLIN reads its knowledge files relative to its own folder",
    "berlin_files <- c(",paste0("  \"",src,"\"",c(rep(",",length(src)-1),"")),")",
    "for(f in berlin_files) source(f)",
    "for(f in sort(list.files(\"plugins\", pattern = \"\\\\.R$\", full.names = TRUE))) source(f)",
    "set.seed(42)",
    "# Re-run one BERLIN tool with its recorded arguments; stop if it fails.",
    "step <- function(s, tool, args = list()) {",
    "  r <- dispatch(s, tool, args, \"replay\")",
    "  if(!isTRUE(r$result$ok)) stop(\"Step \", tool, \" failed: \", r$result$error)",
    "  r$state",
    "}",
    "```","",
    "# Load data","",
    "```{r}","#| label: load",
    "z <- read_input(list(name = basename(input_file), datapath = input_file))",
    paste0("s <- load_counts(new_state(), z$counts, ",qx_r(s$source %||% "uploaded count data"),", z$meta)"),
    "cat(ncol(s$raw), \"cells x\", nrow(s$raw), \"genes\\n\")","```","",
    "# Analysis steps","",
    "Each chunk is one step of the session, in the order it was run.","")
  for(j in seq_along(ch)) {c <- ch[[j]]
    b <- c(b,paste0("## ",j,". ",c$title),"",if(nzchar(c$note)) c(c$note,"") else NULL,"```{r}",paste0("#| label: step-",sprintf("%02d",j)),c$code,"```","")}
  if(length(fg)) {b <- c(b,"# Figures","")
    for(x in fg) b <- c(b,"```{r}",paste0("#| label: ",x$label),paste0("#| fig-cap: \"",gsub("\"","'",x$cap),"\""),paste0("#| fig-width: ",round(x$w,1)),paste0("#| fig-height: ",round(x$h,1)),x$code,"```","")}
  b <- c(b,"# Tables","",
    "```{r}","#| label: tables",
    "if(!is.null(s$cell_annotation$harmonized)) knitr::kable(harm_current(s)[, c(\"cluster\", \"n_cells\", \"harmonized_label\", \"confidence\", \"identity_basis\", \"state_basis\")])",
    "if(!is.null(s$condition$diffexp)) knitr::kable(s$condition$diffexp$summary)",
    "if(!is.null(s$condition$composition$stats)) knitr::kable(s$condition$composition$stats)",
    "```","",
    "# Reproducibility check","",
    "```{r}","#| label: check",
    "rc <- recorded$check",
    "same <- intersect(names(rc$clusters), colnames(s$object))",
    "tab <- table(recorded = rc$clusters[same], replayed = as.character(s$object$seurat_clusters[same]))",
    "ari <- function(t) {n <- sum(t); a <- sum(choose(rowSums(t), 2)); b <- sum(choose(colSums(t), 2)); e <- a * b / choose(n, 2); (sum(choose(t, 2)) - e) / ((a + b) / 2 - e)}",
    "cat(\"Cells in both:\", length(same), \"of\", rc$n_cells, \"recorded\\n\")",
    "cat(\"Cluster agreement (adjusted Rand index):\", round(ari(tab), 4), \"\\n\")",
    "tab",
    "if(!is.null(rc$harmonized) && !is.null(s$cell_annotation$harmonized)) {",
    "  h <- harm_current(s); m <- merge(rc$harmonized, h[, c(\"cluster\", \"harmonized_label\")], by = \"cluster\", suffixes = c(\"_recorded\", \"_replayed\"), all = TRUE)",
    "  m$identical <- m$harmonized_label_recorded == m$harmonized_label_replayed; knitr::kable(m)",
    "}",
    "```","",
    "Small differences can come from package versions or from multithreaded steps; the cluster numbers themselves may be permuted.","")
  if(!is.null(m)) b <- c(b,"# Methods","",paste0("**",names(m$sections),".** ",unlist(m$sections),"\n"),"","## References","",paste0(seq_along(m$refs),". ",m$refs),"")
  b <- c(b,"# Session information","","```{r}","#| label: session-info","setwd(old_wd)","sessionInfo()","```")
  paste(c(yaml,b),collapse="\n")
}

qx_source_files <- function() {
  a <- if(file.exists("app.R")) readLines("app.R",warn=FALSE) else character()
  f <- sub('^source\\("(.*)"\\)\\s*$',"\\1",grep('^source\\("R/[^"]+"\\)\\s*$',a,value=TRUE))
  if(!length(f)) f <- file.path("R",sort(list.files("R",pattern="\\.R$"))); f
}

write_quarto_bundle <- function(s,zipfile,input_name=s$upload_name %||% "your_data.rds") {
  need(s,"loaded")
  d <- tempfile("berlin_quarto_"); dir.create(file.path(d,"berlin"),recursive=TRUE); on.exit(unlink(d,recursive=TRUE),add=TRUE)
  for(sub in c("R","plugins","knowledge")) if(dir.exists(sub)) file.copy(sub,file.path(d,"berlin"),recursive=TRUE)
  if(file.exists("app.R")) file.copy("app.R",file.path(d,"berlin","app.R"))
  writeLines(c(quarto_document(s,input_name),rf_quarto_files(s,d)),file.path(d,"BERLIN_analysis.qmd"),useBytes=TRUE)
  saveRDS(qx_recorded(s),file.path(d,"recorded_decisions.rds"))
  pk <- c("Seurat","SeuratObject","sctransform","harmony","SingleR","celldex","scGate","UCell","edgeR","limma","scDblFinder","SCpubr","ggplot2","patchwork","Matrix","jsonlite","knitr","rmarkdown","shiny")
  ver <- vapply(pk,function(p) tryCatch(as.character(utils::packageVersion(p)),error=function(e) "not installed"),"")
  writeLines(c("# BERLIN-LogiQC: executable analysis record","",
    "Contents:","- `BERLIN_analysis.qmd`: Quarto document that re-runs the analysis from your input file.",
    "- `berlin/`: the BERLIN-LogiQC source code used in this session (R/, plugins/, knowledge/).",
    "- `recorded_decisions.rds`: settings you entered and outputs of model steps, which are restored instead of re-run.","",
    "Your data file is not included. To render:","","```bash",paste0("quarto render BERLIN_analysis.qmd -P input:/path/to/",basename(input_name)),"```","",
    "Requirements: Quarto (https://quarto.org) and R with the packages below (versions used in the session):","",
    paste0("- ",pk," ",ver),"","R ",paste(R.version$major,R.version$minor,sep="."),". Reference downloads (celldex, Azimuth) need the same local cache or internet access."),
    file.path(d,"README.md"))
  old <- setwd(d); on.exit(setwd(old),add=TRUE)
  z <- Sys.getenv("R_ZIPCMD"); if(!nzchar(z)) z <- "zip"
  utils::zip(zipfile,files=list.files(".",recursive=TRUE,all.files=FALSE),flags="-q -r",zip=z)
  invisible(zipfile)
}
