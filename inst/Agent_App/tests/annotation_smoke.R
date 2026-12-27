# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Run from project root. Controlled synthetic labels only in test fixture, not ranked using truth.
library(Seurat);library(Matrix);library(ggplot2)
source("R/engine.R");source("R/gene_symbols.R");source("R/cell_cycle.R");source("R/qc.R");source("R/playbook.R");source("R/annotation.R");source("R/reference.R");source("R/berlin_extensions.R");source("R/registry.R");source("R/agent.R");source("R/views.R");source("R/qc_views.R");source("R/berlin_views.R");source("R/report.R")
source("plugins/qc_tools.R");source("plugins/playbook_tools.R");source("plugins/annotation_tools.R");source("plugins/reference_tools.R");source("plugins/berlin_tools.R")
s<-new_state();d<-demo_data();s<-load_counts(s,d$counts,"synthetic annotation fixture",d$meta)
s<-qc_configure(s,"sample_id","scRNA","called_cells")
s$stage<-"filtered";s<-normalize_cells(s,200,10000);s<-embed_cells(s,15);s<-cluster_cells(s,12,.5,15)
# Controlled graph cluster IDs for testing inference from expression, not labels from metadata.
truth<-d$meta[ colnames(s$object),"simulated_truth"]
ids<-as.character(match(truth,c("T","NK","B","Mono")))
s$object$seurat_clusters<-ids;s$object<-SeuratObject::`Idents<-`(s$object,value=ids);s$stage<-"clustered"
s<-find_markers(s,.1,.25,300)
stopifnot(!dispatch(s,"rank_cell_identities")$result$ok)
s<-ann_configure(s,"synthetic","blood","unselected","PBMC-like fixture",expected="T,B,NK,Myeloid")
s<-ann_rank(s)
x<-s$cell_annotation$ranking$clusters[["1"]]
stopifnot(any(x$ranking$lineage[1:5]=="T"),any(x$ranking$upregulated_markers>0))
stopifnot(any(s$cell_annotation$ranking$clusters[["3"]]$ranking$lineage[1:5]=="B"))
stopifnot(!exists("label_cluster",registry,inherits=FALSE),!registry$review_cell_identity$agent_allowed)
# Stage candidate using evidence from deterministic ranked panel.
candidate<-x$suggested_candidate
stopifnot(candidate!="unassigned")
z<-dispatch(s,"propose_cell_identity",list(cluster="1",candidate_id=candidate),"agent")
stopifnot(z$result$ok,is.null(z$state$annotation));s<-z$state;p<-s$cell_annotation$proposals[["1"]]
stopifnot(p$needs_human,grepl("experimental design",p$question))
args<-list(cluster="1",proposal_id=p$proposal_id,plausibility="expected",decision="approve",user_note="Consistent with PBMC-like fixture; validate markers.")
stopifnot(!dispatch(s,"review_cell_identity",args,"agent")$result$ok)
stale<-args;stale$proposal_id<-"not-current";stopifnot(!dispatch(s,"review_cell_identity",stale)$result$ok)
uncertain<-args;uncertain$plausibility<-"uncertain";stopifnot(!dispatch(s,"review_cell_identity",uncertain)$result$ok)
bad<-dispatch(s,"propose_cell_identity",list(cluster="1",candidate_id="custom",label="Invented cell",support_genes="NOT_A_GENE,ALSO_NOT_A_GENE"),"agent")
stopifnot(!bad$result$ok)
unexp<-args;unexp$plausibility<-"unexpected";stopifnot(!dispatch(s,"review_cell_identity",unexp)$result$ok)
if(p$requires_exception)args$decision<-"approve_exception"
reviewed<-dispatch(s,"review_cell_identity",args,"manual")
stopifnot(reviewed$result$ok,identical(as.character(reviewed$state$object$seurat_clusters),ids),
          reviewed$state$annotation[["1"]]==p$cell_type,length(reviewed$state$cell_annotation$reviews)==1)
s<-reviewed$state
s<-ann_configure(s,"synthetic","blood","t_cell","Sorted T cells",unexpected="B")
stopifnot(is.null(s$annotation),is.null(s$cell_annotation$ranking),length(s$cell_annotation$reviews)==1,
          !"cluster_label" %in% names(s$object[[]]))
s<-ann_rank(s);xb<-s$cell_annotation$ranking$clusters[["3"]]$ranking
stopifnot(all(xb$context_fit[xb$lineage=="B"]=="explicitly unexpected"))
s<-ann_propose(s,"3","unassigned")
stopifnot(grepl("remain unassigned",s$cell_annotation$proposals[["3"]]$question))
f<-tempfile(fileext=".html");write_report(s,f)
stopifnot(grepl("Human annotation review history",paste(readLines(f),collapse=""),fixed=TRUE));unlink(f)
cat("Annotation smoke checks passed.\n")
