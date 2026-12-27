# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# EXP: Expression plots tab: lineage gene sets, dot heatmap grouping, violins
use_app_dir()
test_that("EXP-01 | every lineage set has human and mouse symbols, mouse in mouse case", {
  expect_true(all(nzchar(lineage_kb$human)) && all(nzchar(lineage_kb$mouse))); expect_false(anyDuplicated(lineage_kb$group)>0)
  m<-unlist(strsplit(lineage_kb$mouse,";")); expect_true(mean(m!=toupper(m))>.95)
})
test_that("EXP-02 | lineage dot heatmap groups genes by set and lists unmeasured genes", {
  s<-fx_run(fx_annotated(),"run_lineage_dotplot",groups="T cells (pan),B cells,Classical monocytes")
  d<-s$berlin$dotplot; expect_equal(unique(unname(d$group_of)),c("T cells (pan)","B cells","Classical monocytes"))
  expect_true("CD3D" %in% d$genes); expect_true(length(d$missing)>0); expect_s3_class(be_dot_fig(s,"scaled",style="basic"),"ggplot")
  skip_if_not(be_scpubr_ok()); expect_s3_class(be_dot_fig(s,"scaled",style="scpubr"),"ggplot")
})
test_that("EXP-03 | unknown lineage set names are rejected with a message the agent can read", {
  z<-dispatch(fx_annotated(),"run_lineage_dotplot",list(groups="Not a set"),"agent"); expect_false(z$result$ok); expect_match(z$result$error,"Lineage gene set not found")
  expect_true(dispatch(fx_annotated(),"list_lineage_gene_sets",list(),"agent")$result$ok)
})
test_that("EXP-04 | mouse symbols are used for a mouse dataset", {
  s<-fx_mouse_annotated(); expect_equal(lineage_species(s),"mouse")
  expect_true("Cd3e" %in% lineage_genes(s,"T cells (pan)")$gene)
  # A context left at the other species does not override the data's own gene names.
  h<-fx_annotated(); h$cell_annotation$context$organism<-"mouse"; expect_equal(lineage_species(h),"human")
})
test_that("EXP-05 | violin plots draw by cluster and split by a condition, with and without SCpubr", {
  s<-fx_annotated()
  expect_true(inherits(expr_violin(s,c("CD3D","LYZ"),"cluster","none","basic"),"gg"))
  expect_true(inherits(expr_violin(s,c("CD3D","LYZ"),"cluster","sample_id","basic"),"gg"))
  expect_error(expr_violin(s,"NOTAGENE"),"No measured genes")
  skip_if_not_installed("SCpubr"); expect_true(inherits(expr_violin(s,c("CD3D","LYZ"),"cluster","sample_id","scpubr"),"gg"))
})
test_that("EXP-06 | the Expression plots tab draws the dot heatmap and violins from its buttons", {
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{
    s(fx_annotated()); session$flushReact()
    session$setInputs(be_dot_mode="lineage",expr_lineage=c("T cells (pan)","NK cells"),be_dot_color="scaled",be_dot_style="basic"); session$setInputs(be_dot_run=1)
    expect_match(s()$berlin$dotplot$source,"Lineage gene sets"); expect_false(is.null(output$be_dot_fig))
    session$setInputs(expr_vln_genes=c("CD3D","NKG7"),expr_vln_group="cluster",expr_vln_split="none",expr_vln_style="basic"); session$setInputs(expr_vln_run=1)
    expect_false(is.null(output$expr_vln_fig))
  })
})
test_that("EXP-07 | the BERLIN and Integration tabs are gone; their panels live in the workflow tabs", {
  src<-paste(readLines(file.path(BERLIN_APP_DIR,"app.R")),collapse="\n")
  expect_false(grepl('value="berlin"',src,fixed=TRUE)); expect_false(grepl('value="integration"',src,fixed=TRUE))
  for(p in c("be_doubletfinder_panel","be_cycle_panel","cl_levels_panel","be_tsne_panel","be_overlap_panel","expression_ui","be_export_ui","be_capture_import_ui")) expect_true(grepl(p,src,fixed=TRUE))
  expect_true(grepl("be_sctype_panel",paste(readLines(file.path(BERLIN_APP_DIR,"R/reference_views.R")),collapse="")))
})
