# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
test_that("GENE-01 | inspect_gene takes several genes, gives a per-cluster table and square panels", {
  s<-fx_run(fx_clustered(),"inspect_gene",gene="NKG7, CD3D,MS4A1")
  expect_equal(s$feature$genes,c("NKG7","CD3D","MS4A1"))
  expect_setequal(unique(s$feature$table$gene),s$feature$genes)
  expect_true(all(c("cluster","mean","pct_detected") %in% names(s$feature$table)))
  p<-feature_plot(s); expect_s3_class(p,"patchwork")
  expect_equal(p[[1]]$theme$aspect.ratio,1)
})
test_that("GENE-02 | a split by metadata draws one facet per group, and wrong symbols are named back", {
  s<-fx_clustered(); s$object$grp<-rep(c("A","B"),length.out=ncol(s$object))
  s<-fx_run(s,"inspect_gene",gene="NKG7"); p<-feature_plot(s,"grp")
  expect_s3_class(p[[1]]$facet,"FacetWrap")
  z<-fx_run(fx_clustered(),"inspect_gene",gene="nkg7"); expect_equal(z$feature$genes,"NKG7"); expect_match(z$feature$note,"nkg7")
  r<-dispatch(fx_clustered(),"inspect_gene",list(gene="NOTAGENE1"),"agent")$result
  expect_false(r$ok); expect_match(r$error,"NOTAGENE1")
  expect_false(dispatch(fx_clustered(),"inspect_gene",list(gene=paste(paste0("G",1:10),collapse=",")),"agent")$result$ok)
})
