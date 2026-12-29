# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Sex-gene check: Xist / Tsix vs Y-chromosome genes per cell, cluster and sample; flags sex-mismatched or mixed clusters.
use_app_dir()

sx_object <- function() {
  set.seed(7); n <- 90; genes <- c("Xist","Tsix","Ddx3y","Kdm5d","Uty","Eif2s3y",paste0("G",1:30))
  m <- matrix(rpois(length(genes)*n*3,1),length(genes),n*3,dimnames=list(genes,paste0("c",seq_len(n*3))))
  sexg <- c("Xist","Tsix","Ddx3y","Kdm5d","Uty","Eif2s3y"); m[sexg,] <- 0
  f <- 1:n; ml <- (n+1):(2*n); mix <- (2*n+1):(3*n)
  m["Xist",f] <- 6; m["Ddx3y",ml] <- 3; m["Kdm5d",ml] <- 2; m["Uty",ml] <- 1
  m["Xist",mix[1:45]] <- 5; m["Ddx3y",mix[46:90]] <- 2; m["Kdm5d",mix[46:90]] <- 2
  m["Xist",f[1:5]] <- 10; m["Ddx3y",f[1:5]] <- 1          # stray Y read in a clearly female cell: still female-like
  o <- SeuratObject::CreateSeuratObject(Matrix::Matrix(m,sparse=TRUE))
  o$seurat_clusters <- factor(rep(c("0","1","2"),each=n)); o$sample <- rep(c("S1","S2"),length.out=3*n)
  list(object=o,stage="clustered",revision=1L)
}

test_that("SEX-01 genes are matched case-insensitively and cells get the expected calls", {
  expect_equal(sex_genes_found(c("XIST","Ddx3y","Actb"))$female,"XIST"); expect_equal(sex_genes_found(c("XIST","Ddx3y","Actb"))$male,"Ddx3y")
  cl <- sex_cell_calls(c(5,0,3,0,10,2),c(0,4,3,0,1,2))
  expect_equal(as.character(cl),c("female-like","male-like","both","undetermined","female-like","both"))
})

test_that("SEX-02 clusters are called female, male or mixed and the minority sex is flagged", {
  s <- run_sex_check(sx_object(),host_sex="female"); z <- s$sex_check
  expect_equal(z$by_cluster$call,c("female","male","mixed"))
  expect_match(z$by_cluster$flag[2],"male cells in a female host: candidate tumour"); expect_match(z$by_cluster$flag[3],"mixed sex")
  expect_identical(z$by_cluster$flag[1],"")
  expect_true(all(c("sex_call","sex_xist_umi","sex_y_umi") %in% names(s$object[[]])))
  expect_identical(z$by_cluster$pct_female_like[1],100)
  expect_false(is.null(z$by_sample)); expect_equal(nrow(z$gene_stats),6)
})

test_that("SEX-03 with no declared host the dataset majority is the reference; clear data give no flag", {
  s <- sx_object(); s$object <- s$object[,1:90]; s <- run_sex_check(s)
  expect_identical(s$sex_check$reference_sex,"female"); expect_true(all(!nzchar(s$sex_check$by_cluster$flag)))
})

test_that("SEX-04 one Y gene carrying the male signal triggers a caution", {
  x <- Matrix::Matrix(rbind(Xist=c(0,0,0,0),Ddx3y=c(10,8,9,7),Kdm5d=c(0,0,0,1)),sparse=TRUE)
  st <- sex_gene_stats(x,list(female="Xist",male=c("Ddx3y","Kdm5d")))
  expect_match(st$caution,"Ddx3y alone"); expect_match(st$caution,"Ddx3x")
})

test_that("SEX-05 the summary is aggregate only and passes the model guard; the tools are registered", {
  s <- run_sex_check(sx_object(),host_sex="female"); z <- sex_check_summary(s)
  expect_true(z$run); expect_identical(model_guard_check(z,s),character(0))
  expect_false(any(grepl("^c[0-9]+$",unlist(z))))
  for(t in c("run_sex_check","get_sex_check_summary")) {expect_true(exists(t,registry)); expect_true(isTRUE(registry[[t]]$agent_allowed))}
  expect_error(validate_args(registry$run_sex_check,list(host_sex="other",extra=1)),"Unexpected")
})

test_that("SEX-06 flags reach the harmonizer only while the clusters match, and fresh analysis clears the columns", {
  s <- run_sex_check(sx_object(),host_sex="female")
  expect_match(sex_cluster_flag(s,"1"),"candidate tumour"); expect_identical(sex_cluster_flag(s,"0"),"")
  s2 <- s; s2$object <- s2$object[,1:200]; expect_identical(sex_cluster_flag(s2,"1"),"")
  expect_true(all(c("sex_call","sex_xist_umi","sex_y_umi") %in% prev_analysis_cols(s$object[[]])))
  expect_false("sex" %in% prev_analysis_cols(data.frame(sex=c("F","M"),sex_call=c("a","b"))))
})

test_that("SEX-07 the figure builds and the methods text and supplement mention the check", {
  s <- run_sex_check(sx_object(),host_sex="female")
  expect_s3_class(sex_check_plot(s),"ggplot")
  src <- paste(readLines("R/manuscript_reports.R"),collapse="\n"); expect_match(src,"s\\$sex_check")
  expect_match(paste(readLines("R/supp_methods.R"),collapse="\n"),"Sex-gene check")
  expect_match(paste(readLines("R/annotation_views.R"),collapse="\n"),'manual\\("run_sex_check"')
})
