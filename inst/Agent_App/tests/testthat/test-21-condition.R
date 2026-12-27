# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# CMP: Condition comparison tab: design, groupings, composition, per-cluster DE
use_app_dir()
cmp_add_design_cols <- function(s) {
  for(k in c("raw","object")) {g<-ifelse(s[[k]]$sample_id=="demo_A","WT","KO"); s[[k]]$genotype<-g; s[[k]]$mouse<-paste0(g,"_m",(((seq_len(ncol(s[[k]]))+1)%/%2)%%2)+1)}
  s
}
cmp_fx <- function() {
  if(is.null(.fx$cmp)) {s<-cmp_add_design_cols(fx_annotated())
    .fx$cmp<-cmp_set_design(s,"genotype","WT","KO","mouse","KO = knockout; WT = control")}
  .fx$cmp
}
test_that("CMP-01 | the suggested design finds the condition column and a control-like reference", {
  s<-fx_annotated(); s$object$genotype<-ifelse(s$object$sample_id=="demo_A","WT","KO")
  g<-cmp_suggest(s); expect_equal(g$condition_field,"genotype"); expect_equal(g$reference,"WT"); expect_equal(g$test,"KO")
})
test_that("CMP-02 | saving the design writes it into the study context and checks replicates", {
  s<-cmp_fx(); expect_equal(s$playbook$context$condition_field,"genotype"); expect_equal(s$playbook$context$donor_field,"mouse")
  k<-cmp_design_check(s); expect_equal(unlist(k$replicates),c(WT=2,KO=2)); expect_true(k$pseudobulk_possible)
  expect_error(cmp_set_design(s,"genotype","WT","WT"),"two different groups"); expect_error(cmp_set_design(s,"genotype","WT","KO","genotype"),"replicate column")
})
test_that("CMP-03 | analyses need a confirmed design, and the agent cannot set it", {
  z<-dispatch(fx_annotated(),"run_condition_de",list(),"agent"); expect_false(z$result$ok); expect_match(z$result$error,"Confirm the comparison design")
  expect_false(exists("set_condition_design",registry,inherits=FALSE))
})
test_that("CMP-04 | pseudobulk and Wilcoxon DE run per cluster with per-group counts and full tables", {
  skip_if_not_installed("edgeR")
  s<-fx_run(cmp_fx(),"run_condition_de",group_by="cluster",method="pseudobulk",min_cells=10)
  x<-s$condition$diffexp; expect_equal(nrow(x$summary),length(unique(s$object$seurat_clusters))); expect_true(all(c("gene","log2FC","fdr","pct_test") %in% names(x$tables[[1]])))
  s<-fx_run(cmp_fx(),"run_condition_de",group_by="cluster",method="wilcox"); expect_match(s$condition$diffexp$caveat,"pseudoreplication")
})
test_that("CMP-05 | pseudobulk is refused without 2 replicates per group", {
  s<-cmp_set_design(cmp_fx(),"genotype","WT","KO","none"); z<-dispatch(s,"run_condition_de",list(method="pseudobulk"),"agent")
  expect_false(z$result$ok); expect_match(z$result$error,"Pseudobulk needs")
})
test_that("CMP-06 | user-defined groupings merge clusters and drive composition and DE", {
  s<-fx_run(cmp_fx(),"define_cell_grouping",name="Lineage",source="cluster",mapping="Lymphoid: 0, 1, 2\nMyeloid: 3")
  expect_setequal(unique(cmp_group_vector(s,"custom:Lineage")),c("Lymphoid","Myeloid"))
  s<-fx_run(s,"run_composition",group_by="custom:Lineage",bars_by="replicate"); expect_setequal(s$condition$composition$stats$group,c("Lymphoid","Myeloid"))
  expect_error(cmp_define_grouping(s,"Bad","cluster","X: 99"),"No such level"); expect_error(cmp_define_grouping(s,"Bad","cluster","A: 0\nB: 0"),"two groups")
})
test_that("CMP-07 | composition proportions sum to 1 per bar; plots draw in both layouts", {
  s<-fx_run(cmp_fx(),"run_composition",group_by="cluster",bars_by="replicate"); t<-s$condition$composition$table
  expect_true(all(abs(tapply(t$proportion,t$bar,sum)-1)<1e-4)); expect_s3_class(cmp_composition_plot(s,"bars"),"ggplot"); expect_s3_class(cmp_composition_plot(s,"groups"),"ggplot")
})
test_that("CMP-08 | reclustering clears results and cluster-based groupings but keeps the design", {
  s<-fx_run(fx_run(cmp_fx(),"define_cell_grouping",name="L",source="cluster",mapping="A: 0"),"run_composition")
  s<-fx_run(s,"cluster_umap",dims=12,resolution=.4,k=15); expect_null(s$condition$composition); expect_length(s$condition$groupings,0); expect_false(is.null(s$condition$design))
})
test_that("CMP-09 | the agent summary is aggregate only, passes the guard and omits replicate names", {
  s<-fx_run(fx_run(cmp_fx(),"run_composition"),"run_condition_de",method="wilcox")
  x<-cmp_agent_summary(s); expect_length(model_guard_check(list(x,aggregate_context(s)),s),0)
  expect_false(grepl("_m1",jsonlite::toJSON(x,auto_unbox=TRUE,force=TRUE)))
})
test_that("CMP-10 | Excel export, volcano and report section are produced", {
  skip_if_not_installed("openxlsx")
  s<-fx_run(fx_run(cmp_fx(),"run_composition"),"run_condition_de",method="wilcox"); f<-tempfile(fileext=".xlsx"); on.exit(unlink(f)); write_condition_xlsx(s,f)
  expect_true(all(c("Design","Summary","All groups","Composition") %in% openxlsx::getSheetNames(f)))
  expect_s3_class(cmp_volcano(s,names(s$condition$diffexp$tables)[1]),"ggplot"); expect_match(cmp_report(s),"Differential genes within each group")
})
test_that("CMP-11 | the tab saves the design and runs composition and DE from its buttons", {
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{
    st<-cmp_add_design_cols(fx_annotated())
    s(st); session$flushReact()
    session$setInputs(cmp_cond="genotype",cmp_ref="WT",cmp_test="KO",cmp_rep="mouse",cmp_desc="KO = knockout"); session$setInputs(cmp_save=1)
    expect_equal(s()$condition$design$test,"KO"); expect_match(output$cmp_design_status$html,"Replicates")
    session$setInputs(cmp_comp_group="cluster",cmp_comp_bars="replicate",cmp_comp_layout="bars"); session$setInputs(cmp_comp_run=1)
    expect_false(is.null(s()$condition$composition)); expect_false(is.null(output$cmp_comp_plot))
    session$setInputs(cmp_de_group="cluster",cmp_de_method="wilcox",cmp_de_min=10,cmp_de_fdr=.05,cmp_de_lfc=.5); session$setInputs(cmp_de_run=1)
    expect_false(is.null(s()$condition$diffexp))
  })
})
