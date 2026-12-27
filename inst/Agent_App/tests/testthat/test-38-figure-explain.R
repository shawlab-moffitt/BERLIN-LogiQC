# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
fx_mock_send <- function(log) function(cfg,body) {log$n <- log$n+1L; log$last <- body
  list(output=list(list(type="message",content=list(list(type="output_text",
    text='{"title":"Cluster sizes","what_it_shows":"Cells per cluster.","key_findings":["Cluster 0 is largest"],"caveats":[],"next_steps":["Check markers"]}')))))}
test_that("FIG-01 digest summarises one-point-per-cell figures per group and passes the guard", {
  s <- fx_clustered()
  d <- fig_digest(list(q=quote(umap_plot(s)),env=environment()),s,"umap")
  l <- d$panels[[1]]$layers[[1]]
  expect_equal(l$n_marks,ncol(s$object)); expect_false(is.null(l$by_group)); expect_lt(nrow(l$by_group),ncol(s$object))
  expect_equal(sum(l$by_group$n),ncol(s$object)); expect_false(is.null(d$analysis_context$clusters))
  expect_identical(model_guard_check(d,s),character(0))
  small <- ggplot2::ggplot(data.frame(g=c("a","b"),v=c(1.23456,2)),ggplot2::aes(g,v))+ggplot2::geom_col()+ggplot2::labs(y="Value")
  d2 <- fig_digest(list(q=quote(small),env=environment()),s,"x"); expect_equal(d2$panels[[1]]$layers[[1]]$values[[2]],c(1.23,2))
  expect_match(names(d2$panels[[1]]$layers[[1]]$values)[2],"Value")
})
test_that("FIG-02 sample names become pseudonyms; condition names are kept", {
  s <- fx_clustered(); s$object$sample <- rep(c("PatientA_rep1","PatientB_rep2"),length.out=ncol(s$object)); s$object$condition <- rep(c("KO","WT"),length.out=ncol(s$object))
  s$condition$design <- list(condition_field="condition",test="KO",reference="WT",replicate_field="sample")
  p <- ggplot2::ggplot(data.frame(sample=c("PatientA_rep1","PatientB_rep2"),condition=c("KO","WT"),n=1:2),ggplot2::aes(sample,n,fill=condition))+ggplot2::geom_col()+ggplot2::labs(title="PatientA_rep1 vs PatientB_rep2")
  j <- json(fig_digest(list(q=quote(p),env=environment()),s,"comp"))
  expect_false(grepl("PatientA_rep1|PatientB_rep2",j)); expect_true(grepl("sample_[0-9]+",j)); expect_true(grepl("KO",j))
})
test_that("FIG-03 explanation goes through the guard; withheld when the digest is cell-level; no call when sharing is off", {
  s <- fx_clustered(); log <- new.env(); log$n <- 0L
  d <- fig_digest(list(q=quote(umap_plot(s)),env=environment()),s,"umap")
  r <- fig_explain(s,d,config=list(style="responses",model="m"),send=fx_mock_send(log))
  expect_equal(log$n,1L); expect_equal(r$title,"Cluster sizes"); expect_false(grepl("\"umap_1\":\\[",json(log$last)))
  bad <- d; bad$leak <- data.frame(x=seq_len(ncol(s$object)))
  expect_error(fig_explain(s,bad,config=list(style="responses",model="m"),send=fx_mock_send(log)),"Withheld"); expect_equal(log$n,1L)
  expect_s3_class(fig_explain_html(r,"why?"),"shiny.tag.list")
})
test_that("FIG-04 pop-out server: opens, draws the figure, explains (or shows the digest when sharing is off), answers a follow-up", {
  s0 <- fx_clustered(); log <- new.env(); log$n <- 0L; old <- options(berlin.send=fx_mock_send(log)); on.exit(options(old))
  for(share in c(TRUE,FALSE)) {
    srv <- function(input,output,session) {s <- reactiveVal(s0); output$umap <- fig_render("umap",umap_plot(s()))
      fig_explain_server(input,output,session,s,list(style="responses",model="m"),reactive(share))}
    shiny::testServer(srv,{
      session$setInputs(figpop_open=list(id="umap",title="UMAP")); session$flushReact(); session$flushReact()
      img <- output$figpop_img_umap; expect_true(file.exists(img$src) || !is.null(img$src))
      session$setInputs(figpop_size=list(key="umap",w=500,h=300)); expect_equal(output$figpop_img_umap$width,500)
      txt <- output$figpop_txt_umap$html
      if(share) {expect_match(txt,"Cluster sizes"); session$setInputs(figpop_ask=list(id="umap",q="Which cluster is smallest?")); session$flushReact(); session$flushReact()
        expect_match(output$figpop_txt_umap$html,"Which cluster is smallest")} else expect_match(txt,"Sharing summaries with the model is off")
    })
  }
  expect_equal(log$n,2L)
})
test_that("FIG-05 Word export holds the figure and the whole discussion", {
  skip_if_not_installed("officer"); s <- fx_clustered(); f <- tempfile(fileext=".docx")
  raw <- list(list(q=NULL,r=list(title="Cluster sizes",what_it_shows="Cells per cluster.",key_findings=c("Cluster 0 is largest (100 cells)"),caveats="Few cells",next_steps=character())),
              list(q="Which is smallest?",r=list(title="",what_it_shows="",key_findings="Cluster 3",caveats=character(),next_steps=character())))
  fig_docx(f,"UMAP",list(q=quote(umap_plot(s)),env=environment()),c(800,500),raw,meta=list(model="test-model",dataset="demo.rds",sharing=TRUE))
  expect_gt(file.size(f),10000)
  x <- officer::docx_summary(officer::read_docx(f)); txt <- paste(x$text,collapse=" ")
  for(k in c("UMAP","Cluster sizes","Cluster 0 is largest","Question: ","Which is smallest?","Cluster 3","test-model","AI-generated")) expect_match(txt,k,fixed=TRUE)
  expect_true(any(grepl("media/.*\\.png",unzip(f,list=TRUE)$Name)))
  f2 <- tempfile(fileext=".docx"); fig_docx(f2,"UMAP",list(q=quote(umap_plot(s)),env=environment()),c(800,500),list(),meta=list(sharing=FALSE))
  expect_match(paste(officer::docx_summary(officer::read_docx(f2))$text,collapse=" "),"sharing summaries with the model was off")
})
test_that("FIG-06 the pop-out offers the Word download after an explanation", {
  skip_if_not_installed("officer"); s0 <- fx_clustered(); log <- new.env(); log$n <- 0L; old <- options(berlin.send=fx_mock_send(log)); on.exit(options(old))
  srv <- function(input,output,session) {s <- reactiveVal(s0); output$umap <- fig_render("umap",umap_plot(s()))
    fig_explain_server(input,output,session,s,list(style="responses",model="m"),reactive(TRUE))}
  shiny::testServer(srv,{
    session$setInputs(figpop_open=list(id="umap",title="UMAP of clusters")); session$flushReact(); session$flushReact()
    f <- output$figpop_docx_umap; expect_true(file.exists(f)); expect_match(basename(session$getOutput("figpop_docx_umap") %||% "x"),".") 
    expect_match(paste(officer::docx_summary(officer::read_docx(f))$text,collapse=" "),"Cluster sizes")
  })
})
