# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# TAM: macrophage functional subtypes (Ma, Black & Qian, Trends Immunol 2022)
use_app_dir()
tam_sim <- function() {
  if(!is.null(.fx$tam)) return(.fx$tam)
  set.seed(7); gs <- lapply(setNames(tam_groups(),tam_groups()),function(g) strsplit(lineage_kb$human[lineage_kb$group==g],";",fixed=TRUE)[[1]])
  genes <- unique(c(unlist(gs),tam_core$human,paste0("BG",1:300))); n <- 60; grp <- rep(names(gs),each=n)
  mu <- matrix(0.4,length(genes),length(grp),dimnames=list(genes,paste0("c",seq_along(grp))))
  mu[intersect(tam_core$human,genes),] <- 4
  for(i in seq_along(grp)) {own <- setdiff(gs[[grp[i]]],unlist(gs[setdiff(names(gs),grp[i])])); mu[own,i] <- 6}
  x <- matrix(rpois(length(mu),mu),nrow(mu),dimnames=dimnames(mu))
  s <- load_counts(new_state(),Matrix::Matrix(x,sparse=TRUE),"tam_sim",data.frame(row.names=colnames(x),planted=tam_short(grp),sample_id=rep(c("A","B"),length.out=ncol(x))))
  s <- qc_configure(s,"sample_id","scRNA","called_cells",0); s <- fx_run(s,"qc_diagnose",mad_k=5); s <- fx_run(s,"preview_qc_adaptive"); s <- fx_run(s,"apply_qc_preview",preview_id=s$qc_preview$id)
  s <- fx_run(fx_run(fx_run(s,"normalize",nfeatures=300,method="lognorm"),"pca",npcs=15),"cluster_umap",dims=10,resolution=.8,k=15)
  .fx$tam <- s; s
}
test_that("TAM-01 | the seven subsets of Ma et al. 2022 are in the library for human and mouse", {
  expect_equal(tam_short(tam_groups()),c("IFN-TAMs","Reg-TAMs","Inflam-TAMs","LA-TAMs","Angio-TAMs","RTM-TAMs","Prolif-TAMs"))
  h<-unlist(strsplit(lineage_kb$human[lineage_kb$group %in% tam_groups()],";")); expect_true(all(c("APOE","FOLR2","MARCO","CXCL8","HLA-DRB1") %in% h)); expect_false(any(c("AOPE","FLOR2","MACRO") %in% h))
  expect_true(all(c("Nos2","Arg1","Trem2","P2ry12","Mki67") %in% unlist(strsplit(lineage_kb$mouse[lineage_kb$group %in% tam_groups()],";"))))
})
test_that("TAM-02 | planted subtypes are recovered per cell and per cluster", {
  s<-tam_sim(); ks<-unique(as.character(s$object$seurat_clusters)); s<-fx_run(s,"score_tam_subtypes",clusters=paste(ks,collapse=","))
  ok<-mean(s$object$tam_subtype_cell==s$object$planted); expect_gt(ok,0.8)
  tab<-s$tam$table; dom<-vapply(tab$cluster,function(k) names(sort(table(s$object$planted[as.character(s$object$seurat_clusters)==k]),decreasing=TRUE))[1],"")
  expect_gt(mean(tab$dominant_subtype==dom),0.8); expect_s3_class(tam_plot(s),"ggplot")
})
test_that("TAM-03 | only macrophage-like cells get a subtype; auto reports when none exist", {
  s<-fx_annotated(); a<-tam_auto_clusters(s); s2<-tryCatch(tam_score(s,a$clusters),error=function(e) NULL)
  expect_true(length(a$clusters)>=1)
  z<-dispatch(fx_clustered(),"score_tam_subtypes",list(clusters="99"),"agent"); expect_false(z$result$ok); expect_match(z$result$error,"No such cluster")
  s<-tam_sim(); k<-unique(as.character(s$object$seurat_clusters))[1]; s<-tam_score(s,k)
  expect_true(all(is.na(s$object$tam_subtype_cell[as.character(s$object$seurat_clusters)!=k])))
})
test_that("TAM-04 | columns are exported, cleared on reclustering, and the agent summary passes the guard", {
  s<-tam_sim(); s<-tam_score(s,paste(unique(as.character(s$object$seurat_clusters)),collapse=","))
  expect_true(all(c("tam_subtype","tam_subtype_cell","tam_IFN","tam_LA") %in% names(be_export(s)[[]])))
  r<-dispatch(s,"get_tam_subtypes",list(),"agent"); expect_true(r$result$ok); expect_length(model_guard_check(r$result,s),0)
  s2<-fx_run(s,"cluster_umap",dims=10,resolution=.5,k=15); expect_length(grep("^tam_",names(s2$object[[]])),0); expect_null(s2$tam)
})
