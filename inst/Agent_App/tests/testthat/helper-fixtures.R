# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Shared fixtures for the BERLIN unit-test suite. testthat sources helper-*.R before the tests.
# The working directory is set to the app directory by the runner (tests/run_unit_tests.R).
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(ggplot2)})
# Tests use paths relative to the app directory (R/, plugins/, knowledge/, app.R).
BERLIN_APP_DIR <- Sys.getenv("BERLIN_APP_DIR",normalizePath(file.path(getwd(),"..","..")))
setwd(BERLIN_APP_DIR)
# testthat resets the working directory for every file; each file calls use_app_dir() first.
use_app_dir <- function(env=parent.frame()) withr::local_dir(BERLIN_APP_DIR,.local_envir=env)
if(!exists("BERLIN_APP_LOADED",envir=globalenv())) {
  for(f in c("ui_helpers","engine","qc","playbook","annotation","reference","berlin_extensions","registry","agent","agent_live","agent_gate","views",
             "qc_views","berlin_views","report","de_export","integration","context_extract","scflowgate","survey","autopilot","consensus","live_log","session_log","expression_plots","condition","cluster_levels","annotation_agents","metadata_explorer","programs","figure_export","gene_symbols","harmonize","harmonize_levels","cellchat","cellchat_views","gsea","gsea_views","figure_explain","flowchart","pptx_report","bio_findings","feature_explorer","trajectory","subset","import_existing","umap_styles","plot_pretty","sex_check","label_editor","fig_provenance","ai_trust","report_figures","supp_methods","cell_cycle","manuscript_reports","quarto_export","fig_provenance_wrap")) source(file.path("R",paste0(f,".R")),local=globalenv())
  for(f in sort(list.files("plugins",pattern="\\.R$",full.names=TRUE))) source(f,local=globalenv())
  assign("BERLIN_APP_LOADED",TRUE,envir=globalenv())
}

# Run one tool through the shared dispatcher (the path used by both UI and agent).
fx_run <- function(s,tool,...,origin="test") {
  z <- dispatch(s,tool,list(...),origin)
  if(!isTRUE(z$result$ok)) stop(tool," failed: ",z$local_error)
  z$state
}
.fx <- new.env()
fx_loaded <- function() {
  if(is.null(.fx$loaded)) {d<-demo_data(); .fx$truth<-d$meta$simulated_truth
    .fx$loaded<-qc_configure(load_counts(new_state(),d$counts,"simulated demo",d$meta),"sample_id","scRNA","called_cells")}
  .fx$loaded
}
fx_diagnosed <- function() {
  if(is.null(.fx$diagnosed)) .fx$diagnosed<-fx_run(fx_loaded(),"qc_diagnose",mad_k=3)
  .fx$diagnosed
}
fx_filtered <- function() {
  if(is.null(.fx$filtered)) {s<-fx_run(fx_loaded(),"qc_diagnose",mad_k=3)
    s<-fx_run(s,"preview_qc_global",min_features=20,max_features=500,max_mt=20,use_mt=1)
    .fx$filtered<-fx_run(s,"apply_qc_preview",preview_id=s$qc_preview$id)}
  .fx$filtered
}
fx_clustered <- function() {
  if(is.null(.fx$clustered)) {s<-fx_run(fx_filtered(),"normalize",nfeatures=200,method="lognorm")
    s<-fx_run(s,"pca",npcs=15); s<-fx_run(s,"cluster_umap",dims=12,resolution=.5,k=15)
    .fx$clustered<-fx_run(s,"find_markers",min_pct=.1,logfc=.25,max_cells=300)}
  .fx$clustered
}
fx_annotated <- function() {
  if(is.null(.fx$annotated)) .fx$annotated<-fx_run(ann_configure(fx_clustered(),"human","blood","unselected","Simulated PBMC-like fixture"),"rank_cell_identities")
  .fx$annotated
}
fx_truth <- function(s) as.character(s$object$simulated_truth)
majority <- function(cl,truth) vapply(split(truth,cl),function(v) names(which.max(table(v))),"")

# Scripted model for the Responses API: a list of output lists, one per model round.
mock_responses <- function(rounds,record=NULL) {
  i<-0L
  function(config,body) {i<<-i+1L; if(!is.null(record)) record(body)
    if(i>length(rounds)) stop("mock exhausted"); list(output=rounds[[i]])}
}
fcall <- function(name,args="{}",id=paste0("c",sample.int(1e6,1))) list(type="function_call",name=name,arguments=args,call_id=id)
fmsg <- function(text) list(type="message",content=list(list(type="output_text",text=text)))
freason <- function(text,enc="ENC") list(type="reasoning",summary=list(list(type="summary_text",text=text)),encrypted_content=enc)
mock_cfg <- function(...) modifyList(list(style="responses",model="mock",max_rounds=6L,max_calls=8L,history_chars=600000,reasoning_summary=""),list(...))
item_types <- function(xs) vapply(xs,function(i) if(!is.null(i$type)) i$type else paste0("role:",i$role),"")
fx_mouse_annotated <- function() {
  if(is.null(.fx$mouse)) {
    d<-demo_data(); g<-rownames(d$counts)
    mg<-ifelse(startsWith(g,"MT-"),paste0("mt-",substring(g,4)),paste0(substr(g,1,1),tolower(substring(g,2))))
    mg[g=="CD8B"]<-"Cd8b1"; mg[g=="LYZ"]<-"Lyz2"; mg[g=="FCGR3A"]<-"Fcgr4"
    rownames(d$counts)<-make.unique(mg)
    s<-qc_configure(load_counts(new_state(),d$counts,"simulated mouse demo",d$meta),"sample_id","scRNA","called_cells")
    s<-fx_run(s,"qc_diagnose",mad_k=3); s<-fx_run(s,"preview_qc_global",min_features=20,max_features=500,max_mt=20,use_mt=1)
    s<-fx_run(s,"apply_qc_preview",preview_id=s$qc_preview$id); s<-fx_run(s,"normalize",nfeatures=200,method="lognorm")
    s<-fx_run(s,"pca",npcs=15); s<-fx_run(s,"cluster_umap",dims=12,resolution=.5,k=15)
    s<-fx_run(s,"find_markers",min_pct=.1,logfc=.25,max_cells=300)
    .fx$mouse<-ann_configure(s,"mouse","tumor","unselected","Simulated mouse-gene fixture")
  }
  .fx$mouse
}
