# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# INT: normalization (SCTransform / LogNormalize) and batch integration applied to the whole analysis
use_app_dir()
int_state <- function(method="cca") {
  key <- paste0("int_",method)
  if(is.null(.fx[[key]])) {s<-fx_run(fx_filtered(),"normalize",nfeatures=300,method="sct",batch_field="sample_id",integration=method)
    s<-fx_run(s,"pca",npcs=15); .fx[[key]]<-fx_run(s,"cluster_umap",dims=12,resolution=.5,k=15)}
  .fx[[key]]
}
test_that("INT-01 | batch choices exclude computed columns; the suggested batch follows the QC capture column", {
  f<-integration_batch_fields(fx_clustered()); expect_true("sample_id" %in% f); expect_false(any(grepl("seurat_clusters|_snn_res|nCount",f)))
  expect_equal(integration_default_batch(fx_filtered()),"sample_id")
})
test_that("INT-02 | SCTransform without integration: PCA on the SCT assay, markers on log-normalized RNA", {
  skip_if_not_installed("glmGamPoi")
  s<-fx_run(fx_filtered(),"normalize",nfeatures=300,method="sct"); expect_true("SCT" %in% SeuratObject::Assays(s$object))
  expect_equal(Seurat::DefaultAssay(s$object),"RNA"); expect_equal(s$norm$method,"sct")
  s<-fx_run(s,"pca",npcs=15); expect_equal(s$object[["pca"]]@assay.used,"SCT")
  s<-fx_run(s,"cluster_umap",dims=12,resolution=.5,k=15); expect_null(s$integration)
  expect_gt(be_ari(as.character(s$object$seurat_clusters),s$object$simulated_truth),.98)
})
test_that("INT-03 | SCT + CCA integration drives clustering and UMAP, and records the check", {
  s<-int_state(); expect_true("integrated" %in% names(s$object@reductions))
  expect_gt(be_ari(as.character(s$object$seurat_clusters),s$object$simulated_truth),.98)
  z<-integration_summary(s); expect_equal(z$clusters_integrated,4); expect_equal(z$batch_field,"sample_id")
  expect_match(norm_label(s$norm),"integrated across 'sample_id'")
})
test_that("INT-04 | RPCA and Harmony also run", {
  expect_equal(integration_summary(int_state("rpca"))$clusters_integrated,4)
  skip_if_not_installed("harmony"); expect_equal(integration_summary(int_state("harmony"))$clusters_integrated,4)
})
test_that("INT-05 | the check sent to the agent is aggregate only and passes the data guard", {
  s<-int_state(); expect_length(model_guard_check(list(r=integration_summary(s),ctx=aggregate_context(s)),s),0)
})
test_that("INT-06 | batch mixing score: 0 for clusters split by batch, 1 for perfectly mixed", {
  expect_equal(integration_mixing(rep(c("a","b"),each=50),rep(c("x","y"),each=50))$entropy,0)
  expect_equal(integration_mixing(rep(c("a","b"),50),rep(c("x","y"),each=50))$entropy,1)
})
test_that("INT-07 | a batch nested within another grouping is reported", {
  s<-fx_filtered(); s$object$condition<-ifelse(s$object$sample_id=="demo_A","KO","WT")
  s<-fx_run(fx_run(fx_run(s,"normalize",nfeatures=300,method="sct",batch_field="sample_id",integration="rpca"),"pca",npcs=15),"cluster_umap",dims=12,resolution=.5,k=15)
  expect_true("condition" %in% s$integration$comparison$batch_nested_in); expect_match(integration_summary(s)$note,"nested")
})
test_that("INT-08 | re-normalizing clears the integration; integration needs SCTransform and a valid column", {
  s<-fx_run(int_state("rpca"),"normalize",nfeatures=200,method="lognorm"); expect_null(s$integration); expect_false("SCT" %in% SeuratObject::Assays(s$object))
  z<-dispatch(fx_filtered(),"normalize",list(method="lognorm",batch_field="sample_id"),"agent"); expect_false(z$result$ok); expect_match(z$result$error,"SCTransform")
  z<-dispatch(fx_filtered(),"normalize",list(method="sct",batch_field="simulated_truth_missing"),"agent"); expect_false(z$result$ok)
})
test_that("INT-09 | Excel check and UMAP figure are produced; the cross-table keeps its row labels", {
  skip_if_not_installed("openxlsx"); f<-tempfile(fileext=".xlsx"); on.exit(unlink(f)); write_integration_xlsx(int_state(),f)
  expect_true(all(c("Summary","Clusters unint x int","Per cell") %in% openxlsx::getSheetNames(f))); expect_s3_class(integration_umaps(int_state(),"batch"),"ggplot")
  expect_equal(names(int_state()$integration$comparison$cluster_crosstab)[1],"Unintegrated cluster")
})
test_that("INT-10 | insufficient or conflicting identity evidence is labelled Unresolved, never a name-order tie", {
  x<-list(ranking=data.frame(cell_type=c("Alveolar type I-like","CD8 T cell"),evidence_tier=c("insufficient","insufficient")),states=NULL)
  expect_equal(ann_top_label(x),"Unresolved")
  x$ranking$evidence_tier[1]<-"strong marker support"; expect_equal(ann_top_label(x),"Alveolar type I-like")
})
test_that("INT-11 | the agent normalizes with integration and reads the check through the registry", {
  z<-dispatch(fx_filtered(),"normalize",list(nfeatures=300,method="sct",batch_field="sample_id",integration="rpca"),"agent"); expect_true(z$result$ok)
  z<-dispatch(z$state,"pca",list(npcs=15),"agent"); z<-dispatch(z$state,"cluster_umap",list(dims=12,resolution=.5,k=15),"agent")
  r<-dispatch(z$state,"compare_integration",list(),"agent"); expect_true(r$result$ok); expect_equal(r$result$data$clusters_integrated,4)
  expect_false(dispatch(fx_clustered(),"compare_integration",list(),"agent")$result$ok)
})
test_that("INT-12 | step 3 in the app integrates the whole analysis and the Embedding tab shows the check", {
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{
    s(fx_filtered()); session$flushReact()
    session$setInputs(norm_method="sct",norm_batch="sample_id",norm_integration="rpca",hvg=300,scale_factor=1e4); session$setInputs(norm=1)
    expect_equal(s()$norm$batch_field,"sample_id")
    session$setInputs(npcs=15); session$setInputs(pca=1); session$setInputs(dims=12,resolution=.5,k=15); session$setInputs(cluster=1)
    session$setInputs(int_color="batch")
    expect_false(is.null(s()$integration)); expect_match(output$int_summary$html,"Batch mixing",fixed=TRUE); expect_false(is.null(output$int_umaps))
  })
})
