# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# COV: covariates at normalization (regress out; extra Harmony factors) and protection of the compared condition
use_app_dir()
cov_fx <- function() {s<-fx_filtered(); set.seed(1); for(k in c("raw","object")) {s[[k]]$sex<-sample(c("F","M"),ncol(s[[k]]),TRUE); s[[k]]$genotype<-ifelse(s[[k]]$sample_id=="demo_A","WT","KO")}; s}
test_that("COV-01 | a covariate is regressed out of the PCA space; cell cycle needs measured marker genes", {
  s<-fx_run(cov_fx(),"normalize",nfeatures=300,method="lognorm",regress="nCount_RNA"); expect_equal(s$norm$regress,"nCount_RNA")
  s<-fx_run(s,"pca",npcs=10); expect_lt(max(abs(cor(Seurat::Embeddings(s$object,"pca")[,1:5],s$object$nCount_RNA))),0.05)
  z<-dispatch(cov_fx(),"normalize",list(method="lognorm",regress="CC.Difference"),"agent")   # the simulated demo has no cell-cycle genes
  expect_false(z$result$ok); expect_match(z$result$error,"Cannot score the cell cycle")
  expect_true(all(c("CC.Difference","S.Score","G2M.Score") %in% norm_regress_choices(cov_fx())))
})
test_that("COV-02 | SCTransform regresses metadata covariates; the label records them", {
  skip_if_not_installed("glmGamPoi")
  s<-fx_run(cov_fx(),"normalize",nfeatures=300,method="sct",regress="percent.mt,nCount_RNA"); expect_match(norm_label(s$norm),"regressing out percent.mt, nCount_RNA")
  s<-fx_run(s,"pca",npcs=10); expect_lt(max(abs(cor(Seurat::Embeddings(s$object,"pca")[,1:3],s$object$nCount_RNA))),0.1)
})
test_that("COV-03 | Harmony corrects the batch plus extra factors; extra factors need Harmony", {
  skip_if_not_installed("harmony")
  s<-fx_run(cov_fx(),"normalize",nfeatures=300,method="sct",batch_field="sample_id",integration="harmony",harmony_vars="sex")
  expect_equal(s$norm$harmony_vars,"sex"); expect_match(norm_label(s$norm),"'sample_id' + 'sex'",fixed=TRUE)
  s<-fx_run(fx_run(s,"pca",npcs=15),"cluster_umap",dims=12,resolution=.5,k=15); expect_true("integrated" %in% names(s$object@reductions))
  z<-dispatch(cov_fx(),"normalize",list(method="sct",batch_field="sample_id",integration="cca",harmony_vars="sex"),"agent"); expect_false(z$result$ok); expect_match(z$result$error,"Harmony")
})
test_that("COV-04 | correcting for the compared condition, S/G2M or a categorical factor is warned about", {
  s<-cmp_set_design(fx_annotated() |> (\(x) {for(k in c("raw","object")) x[[k]]$genotype<-ifelse(x[[k]]$sample_id=="demo_A","WT","KO"); x})(),"genotype","WT","KO")
  w<-norm_covariate_warnings(s,c("genotype","S.Score"),character()); expect_length(w,3); expect_match(w[1],"condition you compare")
  expect_length(norm_covariate_warnings(s,"CC.Difference",character()),0)
})
test_that("COV-05 | unknown covariates are refused with a message the agent can read", {
  z<-dispatch(cov_fx(),"normalize",list(method="lognorm",regress="notacolumn"),"agent"); expect_false(z$result$ok); expect_match(z$result$error,"Cannot regress out")
})
test_that("COV-06 | markers, dot heatmaps and per-cluster FindMarkers use RNA by default and SCT on request; pseudobulk stays on RNA counts", {
  skip_if_not_installed("glmGamPoi")
  s<-fx_run(fx_run(fx_run(cov_fx(),"normalize",nfeatures=300,method="sct",batch_field="sample_id",integration="rpca"),"pca",npcs=15),"cluster_umap",dims=12,resolution=.5,k=15)
  expect_true(isTRUE(s$norm$sct_prepared)); expect_equal(expr_assay(s),"RNA")
  expect_equal(attr(fx_run(s,"find_markers",min_pct=.1,logfc=.25,max_cells=300)$markers,"assay"),"RNA")
  s2<-fx_run(s,"set_expression_values",values="SCT"); expect_equal(expr_assay(s2),"SCT")
  expect_equal(attr(fx_run(s2,"find_markers",min_pct=.1,logfc=.25,max_cells=300)$markers,"assay"),"SCT")
  expect_equal(fx_run(s2,"run_berlin_dotplot",genes="CD3D,LYZ")$berlin$dotplot$assay,"SCT")
  expect_false(dispatch(fx_run(fx_filtered(),"normalize",nfeatures=300,method="lognorm"),"set_expression_values",list(values="SCT"),"agent")$result$ok)
})
test_that("COV-07 | Harmony is the default integration method when installed", {
  skip_if_not_installed("harmony"); expect_equal(registry$normalize$params$integration$default,"harmony")
})
