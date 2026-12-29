# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Prettier plots: box / violin with cells as dots, compact flipped gene-evidence dot plots, the Clean UMAP style.
use_app_dir()

test_that("PRETTY-01 dots are thinned evenly per group without touching the random seed", {
  set.seed(42); before <- .Random.seed
  d <- data.frame(x=factor(rep(c("a","b"),c(1000,40))),y=rnorm(1040))
  set.seed(42); p <- pp_subsample(d,"x",100)
  expect_identical(.Random.seed,before)
  expect_equal(as.vector(table(p$x)),c(100,40))
})

test_that("PRETTY-02 box and violin plots build with and without a split", {
  d <- data.frame(x=factor(rep(c("C0","C1","C2"),each=200)),y=abs(rnorm(600)),fill=factor(rep(c("WT","KO"),300)))
  for(f in list(pp_box,pp_violin)) {
    b1 <- ggplot2::ggplot_build(f(d[,c("x","y")])); expect_gt(length(b1$data),1)
    b2 <- ggplot2::ggplot_build(f(d,name="condition")); expect_gt(length(b2$data),1)
  }
  b <- ggplot2::ggplot_build(pp_violin(d[,c("x","y")],labels=c("zero","one","two")))
  expect_true(any(vapply(b$plot$scales$scales,function(s) "colour" %in% s$aesthetics,TRUE)))
})

test_that("PRETTY-03 compact keeps at most two genes per block and flip puts genes on rows", {
  z <- list(genes=data.frame(block=rep(c("Identity: X","Prog"),c(4,3)),gene=paste0("g",1:7),kind=rep(c("identity","state"),c(4,3))),
    table=expand.grid(gene=paste0("g",1:7),cluster=c("0","1"),stringsAsFactors=FALSE))
  z$table$block <- z$genes$block[match(z$table$gene,z$genes$gene)]; z$table$is_expected <- TRUE
  z$table$detected_pct <- seq(5,90,length.out=nrow(z$table)); z$table$z <- seq(-1,2,length.out=nrow(z$table))
  g <- harm_dot_genes(z,TRUE); expect_equal(as.vector(table(g$block)[c("Identity: X","Prog")]),c(2,2))
  expect_equal(nrow(harm_dot_genes(z,FALSE)),7)
  h <- data.frame(cluster=c("0","1","2"),identity=c("CD8 T cell","CD8 T cell","gd T cell"),state=c("Stemness","no distinct program","IFN"))
  lab <- harm_dot_labels(h,h$cluster,200)
  expect_equal(unname(lab),c("0 \u00b7 Stemness","1 \u00b7 no distinct program","2 \u00b7 gd T cell: IFN"))
})

test_that("PRETTY-04 the default view is flipped and compact, and an explicit choice wins", {
  s <- list(cell_annotation=list(harmonized=list(gene_evidence=list())))
  expect_equal(harm_dot_view(s),list(flip=TRUE,compact=TRUE))
  s$cell_annotation$harmonized$gene_evidence$view <- list(flip=FALSE,compact=TRUE)
  expect_false(harm_dot_view(s)$flip); expect_true(harm_dot_view(s,flip=TRUE)$flip)
})

test_that("PRETTY-05 Clean UMAP style needs no package and is the first choice", {
  expect_identical(names(us_styles)[1],"clean"); expect_identical(us_status("clean"),"ok")
  src <- paste(readLines("R/umap_styles.R"),collapse="\n")
  expect_match(src,'selected=isolate\\(input\\$us_style\\) %\\|\\|% "clean"')
  expect_match(paste(readLines("R/views.R"),collapse="\n"),'us_plot\\(s,"clean"')
})

test_that("PRETTY-06 violins default to cells as dots", {
  expect_identical(eval(formals(expr_violin)$style)[1],"dots")
  expect_match(paste(readLines("R/expression_plots.R"),collapse="\n"),'"Violin \\+ cells as dots"="dots"')
})
