# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# META: Metadata explorer: columns, subsets, summaries, enrichment
use_app_dir()
meta_fx <- function() {if(is.null(.fx$meta)) {s<-fx_annotated()
  for(k in c("raw","object")) {g<-ifelse(s[[k]]$sample_id=="demo_A","WT","KO"); s[[k]]$genotype<-g; s[[k]]$mouse<-paste0(g,"_m",(((seq_len(ncol(s[[k]]))+1)%/%2)%%2)+1)}
  .fx$meta<-s}; .fx$meta}
test_that("META-01 | the explorer table has clusters, identity and every metadata column", {
  m<-meta_frame(meta_fx()); expect_equal(names(m)[1:2],c("seurat_clusters","identity")); expect_true(all(c("genotype","mouse","nCount_RNA") %in% names(m)))
  expect_true("genotype" %in% meta_columns(meta_fx(),"categorical")); expect_true("nCount_RNA" %in% meta_columns(meta_fx(),"numeric"))
})
test_that("META-02 | a saved subset restricts the explorer and is a grouping elsewhere", {
  s<-meta_fx(); cells<-colnames(s$object)[s$object$genotype=="KO"][1:40]; s<-meta_save_subset(s,"KO sample",cells,"genotype: KO")
  expect_equal(length(meta_cells(s,"KO sample")),40); expect_equal(nrow(meta_summary(s,"genotype","none","KO sample")$table),1)
  expect_true("custom:KO sample" %in% cmp_group_choices(s)); expect_equal(sum(cmp_group_vector(s,"custom:KO sample")=="KO sample"),40)
  expect_error(meta_save_subset(s,"tiny",cells[1:2]),"at least 3 cells")
})
test_that("META-03 | categorical summary percentages add up; numeric summary has quartiles", {
  z<-meta_summary(meta_fx(),"seurat_clusters","genotype"); expect_true(all(abs(tapply(z$table$pct_of_group,z$table$genotype,sum)-100)<0.1))
  z<-meta_summary(meta_fx(),"nCount_RNA","genotype"); expect_true(all(c("median","q25","q75") %in% names(z$table)))
  expect_s3_class(meta_summary_plot(z),"ggplot")
})
test_that("META-04 | enrichment: observed/expected, Fisher and chi-square; replicate-level test when replicates exist", {
  z<-meta_enrichment(meta_fx(),"genotype","seurat_clusters","mouse"); expect_equal(z$type,"categorical")
  expect_true(all(c("cells","expected","obs_over_expected","odds_ratio","fdr") %in% names(z$cell_level)))
  expect_equal(nrow(z$replicate_level),length(unique(meta_fx()$object$seurat_clusters))); expect_equal(unlist(z$replicates_per_group),c(KO=2,WT=2))
  expect_s3_class(meta_enrichment_plot(z),"ggplot")
  expect_error(meta_enrichment(meta_fx(),"genotype","genotype"),"two different")
})
test_that("META-05 | a numeric feature is compared with Wilcoxon and Kruskal-Wallis", {
  z<-meta_enrichment(meta_fx(),"seurat_clusters","nCount_RNA"); expect_equal(z$type,"numeric"); expect_true(is.finite(z$kruskal$p_value))
})
test_that("META-06 | agent tools return aggregate results that pass the data guard", {
  s<-meta_fx(); for(t in list(list("list_metadata_columns",list()),list("summarize_metadata",list(column="seurat_clusters",by="genotype")),
      list("test_metadata_enrichment",list(groups="genotype",feature="seurat_clusters",replicate="mouse")))) {
    r<-dispatch(s,t[[1]],t[[2]],"agent"); expect_true(r$result$ok); expect_length(model_guard_check(r$result,s),0)}
})
test_that("META-07 | the tab saves the filtered rows as a subset and runs summary and enrichment", {
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{
    s(meta_fx()); session$flushReact(); m<-meta_frame(s())
    session$setInputs(meta_cols=c("seurat_clusters","genotype"),meta_scope="all"); expect_false(is.null(output$meta_table))
    session$setInputs(meta_table_rows_all=which(m$genotype=="KO"),meta_subset_name="KO only",meta_subset_other="Other"); session$setInputs(meta_subset_save=1)
    expect_equal(length(meta_subsets(s())[["KO only"]]$cells),sum(m$genotype=="KO"))
    session$setInputs(meta_sum_col="seurat_clusters",meta_sum_by="genotype"); session$setInputs(meta_sum_run=1); expect_false(is.null(output$meta_sum_plot))
    session$setInputs(meta_enr_groups="genotype",meta_enr_feature="seurat_clusters",meta_enr_rep="mouse"); session$setInputs(meta_enr_run=1)
    expect_match(output$meta_enr_summary$html,"Chi-square")
  })
})
