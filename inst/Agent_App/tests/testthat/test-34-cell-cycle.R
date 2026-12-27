# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
cc_fixture <- function() {
  e<-new.env();utils::data("cc.genes.updated.2019",package="Seurat",envir=e); g<-unique(c(e$cc.genes.updated.2019$s.genes,e$cc.genes.updated.2019$g2m.genes))
  set.seed(3); bg<-paste0("GENE",1:600); n<-300; genes<-c(g,bg)
  m<-matrix(rpois(length(genes)*n,0.4),nrow=length(genes),dimnames=list(genes,paste0("c",1:n)))
  cyc<-1:120; m[e$cc.genes.updated.2019$s.genes,cyc[1:60]]<-m[e$cc.genes.updated.2019$s.genes,cyc[1:60]]+rpois(43*60,4)
  m[e$cc.genes.updated.2019$g2m.genes,cyc[61:120]]<-m[e$cc.genes.updated.2019$g2m.genes,cyc[61:120]]+rpois(54*60,4)
  meta<-data.frame(sample=rep(c("A","B"),each=150),row.names=colnames(m))
  s<-load_counts(new_state(),methods::as(m,"dgCMatrix"),"sim",meta); do.call(qc_configure,c(list(s),list(group_field="sample",preparation="scRNA",data_kind="called_cells",doublet_rate=0)))
}
test_that("CC-01 | QC diagnostics estimate the cell cycle and add the five scores to the metadata", {
  s<-fx_run(cc_fixture(),"qc_diagnose",mad_k=3); cc<-s$qc_diagnostics$cell_cycle
  expect_false(is.null(cc)); expect_true(all(c("S.Score","G2M.Score","Phase","Proliferation.Score","CC.Difference") %in% names(s$raw[[]])))
  expect_equal(s$raw$CC.Difference,s$raw$S.Score-s$raw$G2M.Score); expect_equal(s$raw$Proliferation.Score,(s$raw$S.Score+s$raw$G2M.Score)/2)
  ph<-s$raw$Phase; expect_gt(mean(ph[1:60]=="S"),0.7); expect_gt(mean(ph[61:120]=="G2M"),0.7); expect_gt(mean(s$raw$Proliferation.Score[1:120]),mean(s$raw$Proliferation.Score[121:300])+0.15)
  expect_true(any(grepl("Cell-cycle phase estimated",s$qc_diagnostics$findings$issue)))
  expect_s3_class(qc_cell_cycle_plot(s),"patchwork")
})
test_that("CC-02 | regressing CC.Difference at normalization removes it from the principal components", {
  s<-fx_run(cc_fixture(),"qc_diagnose",mad_k=3); s<-fx_run(s,"preview_qc_adaptive",mad_k=3,by_group=1,use_mt=0,remove_doublets=0); s<-fx_run(s,"apply_qc_preview",preview_id=s$qc_preview$id)
  t<-fx_run(s,"normalize",nfeatures=300,scale_factor=10000,method="lognorm",batch_field="none",integration="cca",regress="CC.Difference"); t<-fx_run(t,"pca",npcs=10)
  pc<-Seurat::Embeddings(t$object,"pca")[,1:5]; expect_lt(max(abs(cor(pc,t$object$CC.Difference))),0.1)
  expect_true("Proliferation.Score" %in% names(t$object[[]]))
  expect_match(paste(unlist(methods_text(t)$sections),collapse=" "),"CC.Difference")
})
