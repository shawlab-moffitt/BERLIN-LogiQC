# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Run from project root: Rscript tests/qc_smoke.R
library(Seurat);library(Matrix);library(ggplot2)
source("R/engine.R");source("R/gene_symbols.R");source("R/cell_cycle.R");source("R/qc.R");source("R/playbook.R");source("R/annotation.R");source("R/reference.R");source("R/berlin_extensions.R");source("R/registry.R");source("R/agent.R");source("R/views.R");source("R/qc_views.R");source("R/berlin_views.R");source("R/report.R")
source("plugins/qc_tools.R");source("plugins/playbook_tools.R");source("plugins/annotation_tools.R");source("plugins/reference_tools.R");source("plugins/berlin_tools.R")
d<-qc_demo_data()
s<-load_counts(new_state(),d$counts,"simulated QC challenge",d$meta)
s<-qc_configure(s,"sample_id","scRNA","called_cells")
run<-function(name,args=list(),origin="manual") {
 z<-dispatch(s,name,args,origin)
 if(!z$result$ok) stop(z$local_error)
 s<<-z$state;z$result
}
run("qc_diagnose")
q<-s$qc_diagnostics
stopifnot(nrow(q$cells)==400, q$dataset$zero_cells>=8, nrow(q$groups)==2,nrow(q$sensitivity)==6)
stopifnot(all(q$cells$umis>=0), all(q$cells$features<=q$cells$umis), all(q$thresholds$source %in% c("capture","pooled","pooled fallback","unavailable")))
stopifnot(!any(grepl("demo_[AB]",json(qc_agent_summary(s)),fixed=FALSE)))
stopifnot(!grepl("demo_1",json(qc_agent_summary(s)),fixed=TRUE))
# Preview must be nondestructive, and group/reason accounting must add up.
run("preview_qc_adaptive",list(mad_k=3,by_group=1,use_mt=1))
p<-s$qc_preview
stopifnot(s$stage=="loaded",ncol(s$object)==400,p$summary$before==400,
  sum(p$summary$groups$retained)==p$summary$retained,p$summary$retained+p$summary$removed==400,
  sum(p$keep)==p$summary$retained,sum(!p$keep)>=8)
# Explicitly deny API application, and wrong preview IDs, even with valid arguments.
schemas<-tool_schemas("responses")
stopifnot(!"apply_qc_preview" %in% vapply(schemas,function(t)t$name,character(1)))
denied<-dispatch(s,"apply_qc_preview",list(preview_id=p$id),"agent")
stopifnot(!denied$result$ok,ncol(denied$state$object)==400)
stale<-dispatch(s,"apply_qc_preview",list(preview_id=p$id+100),"manual")
stopifnot(!stale$result$ok)
run("apply_qc_preview",list(preview_id=p$id))
stopifnot(s$stage=="filtered",ncol(s$object)==p$summary$retained,is.null(s$qc_preview),!is.null(s$qc_applied))
# Reconfiguration and subsequent diagnostic review keep applied provenance but clear preview.
s<-qc_configure(s,"sample_id","snRNA","called_cells")
stopifnot(is.null(s$qc_diagnostics),is.null(s$qc_preview),!is.null(s$qc_applied))
run("qc_diagnose")
stopifnot(all(!s$qc_diagnostics$sensitivity$mt_filter))
# Unknown status must not allow filtering; raw droplet mode must not produce a plan.
a<-qc_configure(s,"sample_id","unknown","unknown")
a<-qc_diagnose(a)
a<-qc_preview(a,"global",min_features=0,max_features=100000,use_mt=0)
blocked<-dispatch(a,"apply_qc_preview",list(preview_id=a$qc_preview$id),"manual")
stopifnot(!blocked$result$ok)
a<-qc_configure(s,"sample_id","unknown","unfiltered_droplets")
a<-qc_diagnose(a)
stopifnot(!dispatch(a,"preview_qc_adaptive",list(),"manual")$result$ok)
# Mitochondrial metrics unavailable (not zero) with Ensembl-like IDs.
mtless<-d$counts[!grepl("^MT-",rownames(d$counts)),]
x<-load_counts(new_state(),mtless,"test",d$meta)
x<-qc_configure(x,"sample_id","unknown","called_cells")
x<-qc_diagnose(x)
stopifnot(all(is.na(x$qc_diagnostics$cells$mt_pct)))
x<-qc_preview(x,"global",min_features=0,max_features=100000,max_mt=10,use_mt=1)
stopifnot(x$qc_preview$summary$reasons$count[x$qc_preview$summary$reasons$reason=="high_mito"]==0)
# Report has findings and no unescaped content; actual scDblFinder test is optional.
f<-tempfile(fileext=".html");write_report(s,f,qc_only=TRUE)
txt<-paste(readLines(f,warn=FALSE),collapse="")
stopifnot(grepl("QC configuration and findings",txt),grepl("Approved filtering plan",txt),grepl("data:image/png;base64",txt,fixed=TRUE))
unlink(f)
# User-confirmed rate is enforced (no external packages needed for this negative test).
stopifnot(!dispatch(s,"score_doublets",list(expected_rate=.05),"agent")$result$ok)
cat("QC smoke tests passed.\n")
