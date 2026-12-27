# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Run from the project directory: Rscript tests/smoke.R
library(Seurat);library(Matrix);library(ggplot2)
source("R/engine.R");source("R/gene_symbols.R");source("R/cell_cycle.R");source("R/qc.R");source("R/playbook.R");source("R/annotation.R");source("R/reference.R");source("R/berlin_extensions.R");source("R/registry.R");source("R/agent.R");source("R/views.R");source("R/qc_views.R");source("R/berlin_views.R");source("R/report.R")
source("plugins/ligand_receptor.R");source("plugins/qc_tools.R");source("plugins/playbook_tools.R");source("plugins/annotation_tools.R");source("plugins/reference_tools.R");source("plugins/berlin_tools.R")
s <- new_state(); d <- demo_data(); s <- load_counts(s,d$counts,"simulated demo",d$meta)
stopifnot(ncol(s$object)==400, s$stage=="loaded")
run <- function(tool,...) {
  z <- dispatch(s,tool,list(...),"test")
  if(!isTRUE(z$result$ok)) stop(z$local_error)
  s <<- z$state
}
bad <- dispatch(s,"cluster_umap")
stopifnot(!bad$result$ok,bad$state$stage=="loaded")
bad <- dispatch(s,"preview_qc_global",list(min_features=-1))
stopifnot(!bad$result$ok)
bad <- dispatch(s,"preview_qc_global",list(unknown=1))
stopifnot(!bad$result$ok)
bad <- dispatch(s,"system",list(command="echo bad"))
stopifnot(!bad$result$ok)
s <- qc_configure(s,"sample_id","scRNA","called_cells")
run("qc_diagnose",mad_k=3)
run("preview_qc_global",min_features=20,max_features=500,max_mt=20,use_mt=1)
stopifnot(s$stage=="loaded" || s$stage=="clustered", !is.null(s$qc_preview))
blocked <- dispatch(s,"apply_qc_preview",list(preview_id=s$qc_preview$id),"agent")
stopifnot(!blocked$result$ok,blocked$state$stage==s$stage)
run("apply_qc_preview",preview_id=s$qc_preview$id)
run("normalize",nfeatures=200)
run("pca",npcs=15)
run("cluster_umap",dims=12,resolution=.5,k=15)
stopifnot(s$stage=="clustered",nrow(cluster_table(s))>=2)
run("review_cluster_qc",detail=1)
stopifnot(nrow(s$qc_post$clusters)>=2,nrow(s$qc_post$correlations)>0)
run("find_markers",min_pct=.1,logfc=.25,max_cells=300)
run("inspect_gene",gene="CD3D")
s<-ann_configure(s,"synthetic","blood","unselected","Simulated PBMC-like fixture")
run("rank_cell_identities")
cl<-as.character(s$object$seurat_clusters[1])
run("propose_cell_identity",cluster=cl,candidate_id="unassigned")
p<-s$cell_annotation$proposals[[cl]]
bad<-dispatch(s,"review_cell_identity",list(cluster=cl,proposal_id=p$proposal_id,plausibility="uncertain",decision="unassigned",user_note="Synthetic test"),"agent")
stopifnot(!bad$result$ok,is.null(bad$state$annotation))
run("review_cell_identity",cluster=cl,proposal_id=p$proposal_id,plausibility="uncertain",decision="unassigned",user_note="Synthetic test")
stopifnot(s$annotation[[cl]]=="Unassigned")
run("screen_connectivity",min_pct=.1,top_n=50)
stopifnot(!is.null(s$connectivity),!is.null(s$feature),!is.null(s$markers))
r <- tempfile(fileext=".html");write_report(s,r);stopifnot(file.info(r)$size>1000)
stopifnot(grepl("data:image/png;base64",paste(readLines(r),collapse=""),fixed=TRUE))
unlink(r)
# Mock both API protocols: verify a function result becomes input for the next model round.
for(style in c("chat","responses")) {
  calls <- 0L
  mock <- function(config,body) {
    calls <<- calls+1L
    stopifnot(length(body$tools)>0)
    if(style=="chat") {
      if(calls==1) return(list(choices=list(list(message=list(role="assistant",content=NULL,
        tool_calls=list(list(id="call1",type="function",`function`=list(name="inspect_dataset",arguments='{"detail":1}'))))))))
      stopifnot(tail(body$messages,1)[[1]]$role=="tool")
      return(list(choices=list(list(message=list(content="Mock interpretation")))))
    }
    if(calls==1) return(list(output=list(list(type="function_call",name="inspect_dataset",arguments='{"detail":1}',call_id="call1"))))
    stopifnot(tail(body$input,1)[[1]]$type=="function_call_output")
    list(output=list(list(type="message",content=list(list(type="output_text",text="Mock interpretation")))))
  }
  cfg <- list(style=style,model="mock",max_rounds=3L,max_calls=3L)
  ans <- agent_plan("inspect",s,cfg,execute=function(n,a) dispatch(s,n,a)$result,api=mock)
  stopifnot(ans=="Mock interpretation",calls==2L)
}
s <- qc_configure(s,"sample_id","scRNA","called_cells")
run("qc_diagnose",mad_k=3)
run("preview_qc_global",min_features=20,max_features=500,max_mt=20,use_mt=1)
stopifnot(s$stage=="loaded" || s$stage=="clustered", !is.null(s$qc_preview))
blocked <- dispatch(s,"apply_qc_preview",list(preview_id=s$qc_preview$id),"agent")
stopifnot(!blocked$result$ok,blocked$state$stage==s$stage)
run("apply_qc_preview",preview_id=s$qc_preview$id)
stopifnot(s$stage=="filtered",is.null(s$markers),is.null(s$connectivity),is.null(s$annotation),is.null(s$narrative))
cat("BERLIN smoke tests passed.\n")
