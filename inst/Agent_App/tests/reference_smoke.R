# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Rscript tests/reference_smoke.R
# Real local reference data built from disjoint subsets of synthetic demo; no network/API.
library(Seurat);library(Matrix);library(ggplot2)
source("R/engine.R");source("R/gene_symbols.R");source("R/cell_cycle.R");source("R/qc.R");source("R/playbook.R");source("R/annotation.R");source("R/reference.R");source("R/berlin_extensions.R")
source("R/registry.R");source("R/agent.R");source("R/views.R");source("R/qc_views.R");source("R/berlin_views.R");source("R/report.R")
source("plugins/annotation_tools.R");source("plugins/reference_tools.R");source("plugins/berlin_tools.R");source("plugins/playbook_tools.R");source("plugins/qc_tools.R")
d<-demo_data();l<-d$meta$simulated_truth
ri<-unlist(lapply(split(seq_along(l),l),head,40))
qi<-setdiff(seq_along(l),ri)
s<-load_counts(new_state(),d$counts[,qi,drop=FALSE],"synthetic query",d$meta[qi,,drop=FALSE])
s<-qc_configure(s,"sample_id","scRNA","called_cells")
s$stage<-"filtered";s<-normalize_cells(s,200,10000);s<-embed_cells(s,15);s<-cluster_cells(s,10,.5,15)
ids<-as.character(match(l[qi],c("T","NK","B","Mono")))
s$object$seurat_clusters<-ids;s$object<-SeuratObject::`Idents<-`(s$object,value=ids)
s<-find_markers(s,.1,.25,500)
s<-ann_configure(s,"synthetic","blood","unselected","Synthetic test cohort")
s<-ann_rank(s)
stopifnot(!s$reference$allow_download)
stopifnot(inherits(try(ref_builtin(s,"hpca","SingleR"),silent=TRUE),"try-error"))
q0<-get_counts(s);cl0<-as.character(s$object$seurat_clusters);emb0<-Seurat::Embeddings(s$object,"umap")
r<-Seurat::CreateSeuratObject(counts=d$counts[,ri,drop=FALSE]);r$cell_type<-l[ri]
f<-tempfile(fileext=".rds");saveRDS(r,f)
stopifnot(inherits(try(ref_register(s,f,"cell_type","synthetic","blood","trusted fixture",FALSE),silent=TRUE),"try-error"))
s<-ref_register(s,f,"cell_type","synthetic","blood","trusted fixture",TRUE);unlink(f)
stopifnot(length(s$reference$custom)==1, nrow(s$reference$custom$custom1$label_counts)==4)
stopifnot(!"counts" %in% names(ref_list(s)$custom$custom1))
# Fixture for summarization, never presented as measured classification.
cells<-colnames(s$object);raw<-l[qi];screened<-raw;screened[1:10]<-NA_character_
rows<-ref_cell_rows(s,cells,raw,screened,rep(.7,length(cells)))
s<-ann_propose(s,"1","unassigned");old<-s$cell_annotation$proposals[["1"]]$proposal_id
s<-ref_store(s,"fixture_test","Test fixture","synthetic",rows,"cell",list(score_type="fixture",context_fit="fixture",caution="test fixture"))
stopifnot(nrow(ref_compare(s,"1"))==1, sum(s$reference$runs$fixture_test$summary$n_cells)==length(cells))
stopifnot(s$cell_annotation$proposals[["1"]]$status=="invalidated_new_reference_evidence")
bad<-dispatch(s,"review_cell_identity",list(cluster="1",proposal_id=old,plausibility="uncertain",decision="unassigned",user_note="test"),"manual")
stopifnot(!bad$result$ok)
s<-ann_propose(s,"1","unassigned")
p<-s$cell_annotation$proposals[["1"]]
stopifnot(nrow(p$reference_evidence$methods)>0)
# No label or reference data path appears in the agent's aggregate response.
a<-json(ref_agent_summary(s));stopifnot(!grepl(cells[1],a,fixed=TRUE))
# Test cell-level and cluster-level scopes using real SingleR if installed, without public downloads.
if(requireNamespace("SingleR",quietly=TRUE)) {
  s<-ref_singler(s,"custom1","main","cell")
  stopifnot(nrow(s$reference$runs$singler_custom1_main_cell$predictions)==ncol(s$object))
  s<-ref_singler(s,"custom1","main","cluster")
  stopifnot(all(is.na(s$reference$runs$singler_custom1_main_cluster$summary$top_pct)))
} else message("SingleR not installed; real method test skipped.")
# Seurat transfer uses the core installed package; test against a disjoint labeled reference.
s<-ref_seurat(s,"custom1",dims=8,min_score=.3)
stopifnot(nrow(s$reference$runs$seurat_custom1$predictions)==length(cells))
if(requireNamespace("scGate",quietly=TRUE)) {
  s<-ref_scgate(s,"t_cell",.2,.2)
  stopifnot(s$reference$runs$scgate_t_cell$scope=="gate")
} else message("scGate not installed; real gate test skipped.")
stopifnot(identical(get_counts(s),q0),identical(as.character(s$object$seurat_clusters),cl0),identical(Seurat::Embeddings(s$object,"umap"),emb0))
stopifnot(!"review_cell_identity" %in% vapply(tool_schemas("responses"),function(x)x$name,character(1)))
out<-tempfile(fileext=".html");write_report(s,out)
stopifnot(grepl("Reference mapping evidence",paste(readLines(out),collapse=""),fixed=TRUE));unlink(out)
s<-ann_configure(s,"synthetic","blood","t_cell","Changed context")
stopifnot(!length(s$reference$runs),length(s$reference$custom)==1,length(s$reference$history)>0)
cat("Reference smoke test completed.\n")
