# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Run from project root: Rscript tests/playbook_smoke.R
library(Seurat);library(Matrix);library(ggplot2)
source("R/engine.R");source("R/gene_symbols.R");source("R/cell_cycle.R");source("R/qc.R");source("R/playbook.R");source("R/annotation.R");source("R/reference.R");source("R/berlin_extensions.R");source("R/registry.R");source("R/agent.R");source("R/views.R");source("R/qc_views.R");source("R/berlin_views.R");source("R/report.R")
source("plugins/qc_tools.R");source("plugins/playbook_tools.R");source("plugins/annotation_tools.R");source("plugins/reference_tools.R");source("plugins/berlin_tools.R")
stopifnot(length(pb_records)==68,length(pb_kb$steps)==17)
stopifnot(all(vapply(pb_records,function(r) any(vapply(r$fixes,function(f)f$fix_id=="flag_only",logical(1))),logical(1))))
d<-pb_demo_data()
s<-load_counts(new_state(),d$counts,"simulated playbook challenge",d$meta)
s<-qc_configure(s,"sample_id","scRNA","called_cells")
c<-s$playbook$context;c$donor_field<-"donor_id";c$condition_field<-"condition";c$batch_field<-"batch";s<-pb_configure(s,c)
before<-get_counts(s)
run<-function(name,args=list(),origin="manual") {
 z<-dispatch(s,name,args,origin)
 if(!z$result$ok) stop(z$local_error)
 s<<-z$state;z$result
}
run("run_playbook_audit")
r<-s$playbook$run
stopifnot(length(r$records)==68,pb_is_current(s),r$records$design_confounding$status=="flagged",
          r$design$confounding$rank_deficiency,r$records$seq_barcode$status=="unavailable",
          r$records$pca_number$status=="not_yet",r$records$multi_atac$status=="not_applicable")
stopifnot(!grepl("synthetic_donor_",json(pb_agent_summary(s)),fixed=TRUE))
# Import measured upstream data; do not expose original capture labels.
f<-tempfile(fileext=".csv");write.csv(data.frame(capture=c("demo_A","demo_B"),q30_rna_pct=c(95,92),valid_barcode_pct=c(89,55),reference=c("genome_A","genome_A")),f,row.names=FALSE)
s<-pb_import_upstream(s,f);unlink(f)
run("run_playbook_audit")
stopifnot(s$playbook$run$records$seq_barcode$status=="flagged",s$playbook$run$records$seq_q30$status=="review")
stopifnot(!grepl("demo_A|demo_B|genome_A",json(pb_get_check(s,"seq_barcode"))))
# Validate structured decision: exactly all KB causes and evidence keys.
k<-pb_records[["design_confounding"]]
hs<-lapply(k$causes,function(c) list(cause_id=c$cause_id,assessment="neutral",evidence_refs=list()))
obj<-list(hypotheses=hs,recommendation_id="flag_only",confidence="high",rationale="Investigate the confounded design before condition inference.")
bad<-obj;bad$hypotheses<-head(hs,1)
stopifnot(!dispatch(s,"record_playbook_decision",list(check_id=k$check_id,decision_json=as.character(json(bad))),"agent")$result$ok)
bad<-obj;bad$hypotheses[[1]]$assessment<-"supports";bad$hypotheses[[1]]$evidence_refs<-list("fabricated")
stopifnot(!dispatch(s,"record_playbook_decision",list(check_id=k$check_id,decision_json=as.character(json(bad))),"agent")$result$ok)
run("record_playbook_decision",list(check_id=k$check_id,decision_json=as.character(json(obj))),"agent")
stopifnot(s$playbook$run$records[[k$check_id]]$decision$needs_human,pb_is_current(s),s$playbook$run$records[[k$check_id]]$decision$confidence=="medium")
# Simulated filters keep the active object and original counts unchanged; human-only apply.
run("compare_qc_candidates",list(target="low_depth",use_mt=0,remove_doublets=0))
stopifnot(nrow(s$playbook$comparison$ranking)==7,identical(before,get_counts(s)), "flag_only" %in% s$playbook$comparison$ranking$candidate)
id<-"capture_mad_3"
run("preview_ranked_candidate",list(candidate=id))
stopifnot(s$stage=="loaded",identical(before,get_counts(s)),!is.null(s$qc_preview))
denied<-dispatch(s,"apply_qc_preview",list(preview_id=s$qc_preview$id),"agent")
stopifnot(!denied$result$ok)
run("apply_qc_preview",list(preview_id=s$qc_preview$id))
stopifnot(length(s$playbook$versions)==1,s$stage=="filtered",pb_is_current(s),identical(before,SeuratObject::LayerData(s$raw,assay="RNA",layer="counts")))
run("restore_qc_version_preview",list(version="v1"))
stopifnot(!is.null(s$qc_preview),s$stage=="filtered")
# Report and recheck coverage.
f<-tempfile(fileext=".html");write_report(s,f,qc_only=TRUE)
txt<-paste(readLines(f,warn=FALSE),collapse="")
stopifnot(grepl("Full ordered check ledger",txt),grepl("design_confounding",txt),grepl("Approved QC mask versions",txt))
unlink(f)
# Planted problem metrics are evaluated, not passed into agent evidence.
m<-s$qc_diagnostics$cells
truth<-d$meta[m$cell,"qc_truth"]
low<-s$qc_diagnostics$flags[,"low_umi"]|s$qc_diagnostics$flags[,"low_features"]
if(sum(truth=="low-depth")>0) cat("Low-depth challenge recall:",mean(low[truth=="low-depth"]),"\n")
cat("Baseline low-depth false-flag rate:",mean(low[truth=="baseline"]),"\n")
cat("Playbook smoke tests passed.\n")
