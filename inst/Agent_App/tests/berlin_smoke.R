# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Run from inst/Agent_App: Rscript tests/berlin_smoke.R
# Deterministic offline tests: no API, no atlas downloads.
library(Seurat);library(Matrix);library(ggplot2)
for(f in c("engine","qc","playbook","annotation","reference","berlin_extensions","registry","agent","views","qc_views","berlin_views","report")) source(paste0("R/",f,".R"))
for(f in sort(list.files("plugins",pattern="\\.R$",full.names=TRUE))) source(f)
for(t in berlin_tissues) {z<-be_tissue(t);stopifnot(length(z$pos)>0,!anyDuplicated(names(z$pos)))}
stopifnot(length(be_original_signatures())>0,be_ari(c(1,1,2,2),c(2,2,1,1))==1)
d<-demo_data();s<-load_counts(new_state(),d$counts,"synthetic",d$meta)
s<-qc_configure(s,"sample_id","scRNA","called_cells");s$stage<-"filtered"
s<-normalize_cells(s,200,10000);s<-embed_cells(s,15);s<-cluster_cells(s,10,.5,15)
# Force known simulated clusters to test marker workflow independently of graph stochasticity.
ids<-as.character(match(d$meta$simulated_truth,c("T","NK","B","Mono")))
s$object$seurat_clusters<-ids;s$object<-SeuratObject::`Idents<-`(s$object,value=ids)
s<-find_markers(s,.1,.25,500);s<-ann_configure(s,"synthetic","blood","unselected","Synthetic test")
original<-get_counts(s);cl<-as.character(s$object$seurat_clusters)
s<-be_overlap(s,"panels","all");stopifnot(nrow(s$berlin$overlap$table)>0)
s<-be_dotplot(s,"CD3D,MS4A1,ZZ_MISSING");stopifnot("ZZ_MISSING" %in% s$berlin$dotplot$missing)
s<-be_resolution(s,"0.2,0.5");stopifnot(nrow(s$berlin$resolutions$table)==2)
s<-be_regression_preview(s,"nCount_RNA",5);stopifnot(nrow(s$berlin$regression$table)==5)
s<-be_sctype(s,"immune",2,.25);stopifnot(length(s$reference$runs)==2,nrow(ref_compare(s,"all"))==2*length(unique(cl)))
stopifnot(identical(get_counts(s),original),identical(as.character(s$object$seurat_clusters),cl))
q<-be_export(s);stopifnot(any(grepl("^BERLIN_sctype_",names(q[[]]))))
stopifnot(inherits(try(be_sctype(ann_configure(s,"mouse","blood","unselected"),"immune"),silent=TRUE),"try-error"))
stopifnot(inherits(try(be_sets(s,"berlin_pathways","all"),silent=TRUE),"try-error"))
s<-be_custom_sets(s,data.frame(set=c("T","T"),gene=c("CD3D","CD3E")))
stopifnot(length(s$berlin$custom_sets$T)==2)
m<-be_merge_mtx(list(d$counts[,1:100],d$counts[,101:200]));stopifnot(ncol(m$counts)==200, length(unique(m$meta$capture_id))==2)
stopifnot(!anyDuplicated(colnames(m$counts)))
bad<-dispatch(s,"review_cell_identity",list(cluster="1",proposal_id="bad",plausibility="uncertain",decision="approve",user_note="test"),"agent")
stopifnot(!bad$result$ok)
f<-tempfile(fileext=".html");write_report(s,f);stopifnot(grepl("BERLIN analyses",paste(readLines(f),collapse=""),fixed=TRUE));unlink(f)
cat("BERLIN extension smoke tests completed.\n")
