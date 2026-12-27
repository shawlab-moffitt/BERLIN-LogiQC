# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# "Add to report": every click saves a separate figure; all of them reach the reports, the slide deck and the Quarto ZIP.
rf_fx <- function() {
  s <- fx_clustered(); s$upload_name <- "demo.rds"; g <- rownames(s$object)[2:4]
  snap <- function(genes) rf_snapshot(list(q=bquote(us_gene_plot(s,.(genes))),env=environment()),6,4,80)
  s <- rf_add(s,"ug_plot",snap(g[1]),"Genes A",settings="genes: A",width=6,height=4)
  s <- rf_add(s,"ug_plot",snap(g[2:3]),"Genes B",caption="Second figure from the same panel.",width=6,height=4)
  s <- rf_add(s,"us_plot",rf_snapshot(list(q=quote(us_plot(s,"default")),env=environment()),6,5,80),"UMAP style",width=6,height=5)
  s <- rf_add(s,"qc_violin",snap(g[3]),"A QC figure",target="qc",width=6,height=4)
  s
}
test_that("RF-01 each click is its own figure, even from the same panel; reorder, edit and remove", {
  s <- rf_fx(); L <- s$report_figs
  expect_length(L,4); expect_equal(vapply(L,function(f) f$uid,""),c("F001","F002","F003","F004"))
  expect_equal(sum(vapply(L,function(f) f$id=="ug_plot",TRUE)),2); expect_false(identical(L[[1]]$png,L[[2]]$png))
  expect_true(all(vapply(L,function(f) identical(f$png[1:4],as.raw(c(0x89,0x50,0x4e,0x47))),TRUE)))
  expect_length(rf_list(s,"analysis"),3); expect_length(rf_list(s,"qc"),1)
  s2 <- rf_move(s,"F002","up"); expect_equal(s2$report_figs[[1]]$uid,"F002"); expect_identical(rf_move(s,"F001","up")$report_figs,s$report_figs)
  s2 <- rf_edit(s,"F003",title="New",caption="Cap",target="qc"); expect_equal(s2$report_figs[[3]][c("title","caption","target")],list(title="New",caption="Cap",target="qc"))
  s2 <- rf_remove(s,"F001"); expect_length(s2$report_figs,3); s2 <- rf_add(s2,"umap",L[[1]]$png,"x"); expect_equal(s2$report_figs[[4]]$uid,"F005")  # ids never reused
  expect_match(rf_full_caption(L[[2]]),"^Second figure from the same panel\\. Saved"); expect_match(rf_full_caption(L[[1]]),"Settings: genes: A\\.")
})
test_that("RF-02 settings, default titles and report choice", {
  inp <- list(ug_genes=c("Tcf7","Gzmb"),ug_split="genotype",ug_draw=structure(3L,class="shinyActionButtonValue"),ug_pt=0,us_style="glow",other=1)
  expect_equal(rf_settings(inp,"ug_plot"),"genes: Tcf7, Gzmb; pt: 0; split: genotype")
  expect_equal(rf_default_title("ug_plot"),"Gene expression on the embedding"); expect_equal(rf_default_title("cc_circle"),"CellChat circle")
  expect_equal(rf_default_title("ug_plot","genes: Tcf7, Gzmb; split: none"),"Gene expression on the embedding \u00b7 Tcf7, Gzmb")
  expect_equal(rf_default_title("us_plot","core: 70; style: glow"),"UMAP style \u00b7 glow")
  expect_equal(rf_default_target("qc_flag"),"qc"); expect_equal(rf_default_target("ug_plot"),"analysis")
})
test_that("RF-03 analysis and QC reports, slide deck and Quarto ZIP include every added figure", {
  skip_if_not_installed("officer"); s <- rf_fx()
  f <- tempfile(fileext=".html"); write_analysis_report_v2(s,f); x <- paste(readLines(f,warn=FALSE),collapse="")
  expect_match(x,"Selected figures"); for(t in c("Genes A","Genes B","UMAP style")) expect_match(x,t,fixed=TRUE); expect_false(grepl("A QC figure",x,fixed=TRUE))
  expect_equal(lengths(regmatches(x,gregexpr("<h3>Genes [AB]</h3>",x))),2)
  f <- tempfile(fileext=".html"); write_qc_report_v2(s,f); x <- paste(readLines(f,warn=FALSE),collapse=""); expect_match(x,"A QC figure",fixed=TRUE)
  f <- tempfile(fileext=".pptx"); write_pptx_report(s,f); d <- officer::read_pptx(f); txt <- paste(officer::pptx_summary(d)$text,collapse=" | ")
  for(t in c("Genes A","Genes B","UMAP style","A QC figure")) expect_match(txt,t,fixed=TRUE)
  old <- setwd(BERLIN_APP_DIR); on.exit(setwd(old)); z <- tempfile(fileext=".zip"); write_quarto_bundle(s,z,"demo.rds")
  fl <- utils::unzip(z,list=TRUE)$Name; expect_equal(length(grep("^selected_figures/F00[1-4]_.*\\.png$",fl)),4)
  td <- tempfile(); utils::unzip(z,"BERLIN_analysis.qmd",exdir=td); q <- readLines(file.path(td,"BERLIN_analysis.qmd"))
  expect_true(any(q=="# Selected figures")); expect_equal(sum(grepl("^!\\[.*\\]\\(selected_figures/",q)),4)
})
test_that("RF-04 added figures survive subsetting and an empty list adds nothing", {
  s <- fx_clustered(); expect_null(rf_report_html(s,rep_sections(),"analysis"))
  s <- fx_loaded(); n <- ncol(s$object); s$object$sample <- rep(c("A","B","C"),length.out=n); s$raw$sample <- s$object$sample
  s <- rf_add(s,"umap",as.raw(c(0x89,0x50,0x4e,0x47,1,2)),"x")
  ns <- subset_apply(s,list(list(type="meta",column="sample",op="in",levels=c("A","B"))))
  expect_length(ns$report_figs,1); expect_equal(ns$rf_counter,1L)
})
