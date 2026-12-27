# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# INP: input contracts and data loading
use_app_dir()
test_that("INP-01 | demo data loads 400 cells into stage 'loaded'", {
  s<-fx_loaded(); expect_equal(ncol(s$object),400); expect_equal(s$stage,"loaded")
})
test_that("INP-02 | fewer than 30 cells is rejected", {
  m<-matrix(1L,25,29,dimnames=list(paste0("G",1:25),paste0("c",1:29)))
  expect_error(load_counts(new_state(),m),"30 cells")
})
test_that("INP-03 | fewer than 20 genes is rejected", {
  m<-matrix(1L,19,40,dimnames=list(paste0("G",1:19),paste0("c",1:40)))
  expect_error(load_counts(new_state(),m),"20 genes")
})
test_that("INP-04 | normalized (non-integer) values are rejected", {
  m<-matrix(runif(25*40),25,40,dimnames=list(paste0("G",1:25),paste0("c",1:40)))
  expect_error(load_counts(new_state(),m),"raw UMI")
})
test_that("INP-05 | negative counts are rejected", {
  m<-matrix(1L,25,40,dimnames=list(paste0("G",1:25),paste0("c",1:40))); m[1,1]<- -1L
  expect_error(load_counts(new_state(),m),"nonnegative")
})
test_that("INP-06 | duplicate cell names are rejected", {
  m<-matrix(1L,25,40,dimnames=list(paste0("G",1:25),rep(paste0("c",1:20),2)))
  expect_error(load_counts(new_state(),m),"unique")
})
test_that("INP-07 | sparse dgCMatrix input is accepted and raw counts preserved exactly", {
  d<-demo_data(); m<-as(d$counts,"dgCMatrix"); s<-load_counts(new_state(),m,"sparse")
  expect_equal(sum(get_counts(s)),sum(d$counts)); expect_equal(dim(get_counts(s)),dim(d$counts))
})
test_that("INP-08 | metadata with mismatched barcodes is rejected", {
  d<-demo_data(); meta<-d$meta; rownames(meta)[1]<-"not_a_cell"
  expect_error(load_counts(new_state(),d$counts,"x",meta),"match")
})
test_that("INP-09 | metadata CSV cannot overwrite reserved computed fields", {
  s<-fx_loaded(); f<-tempfile(fileext=".csv"); on.exit(unlink(f))
  write.csv(data.frame(cell=colnames(s$raw),nCount_RNA=1),f,row.names=FALSE)
  expect_error(attach_metadata(s,f),"reserved")
})
test_that("INP-10 | CSV count file round-trips through read_input", {
  d<-demo_data(); f<-tempfile(fileext=".csv"); on.exit(unlink(f))
  write.csv(data.frame(gene=rownames(d$counts),d$counts[,1:60],check.names=FALSE),f,row.names=FALSE)
  x<-read_input(list(name=basename(f),datapath=f))$counts; expect_equal(dim(x),c(nrow(d$counts),60L)); expect_equal(sum(x),sum(d$counts[,1:60]))
})
test_that("INP-11 | unsupported file extensions are rejected", {
  f<-tempfile(fileext=".xlsx"); file.create(f); on.exit(unlink(f)); expect_error(read_input(list(name=basename(f),datapath=f)),"Unsupported")
})
test_that("INP-12 | multi-capture merge keeps all cells with unique barcodes and capture IDs", {
  d<-demo_data(); m<-be_merge_mtx(list(d$counts[,1:100],d$counts[,1:100]))
  expect_equal(ncol(m$counts),200); expect_false(anyDuplicated(colnames(m$counts))>0); expect_length(unique(m$meta$capture_id),2)
})
