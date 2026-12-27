# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# QC: diagnostics, previews and human approval
use_app_dir()
test_that("QC-01 | diagnostics compute per-cell metrics for every original cell", {
  s<-fx_run(fx_loaded(),"qc_diagnose",mad_k=3); expect_equal(nrow(s$qc_diagnostics$cells),400)
  expect_true(all(c("thresholds","findings","sensitivity","groups") %in% names(s$qc_diagnostics)))
})
test_that("QC-02 | sensitivity analysis covers k = 2.5, 3 and 4", {
  s<-fx_run(fx_loaded(),"qc_diagnose",mad_k=3); sv<-s$qc_diagnostics$sensitivity
  expect_true(all(c(2.5,3,4) %in% unlist(sv[vapply(sv,is.numeric,TRUE)])))
})
test_that("QC-13 | a preview is refused until diagnostics have been run", {
  expect_false(dispatch(fx_loaded(),"preview_qc_global",list(min_features=20))$result$ok)
})
test_that("QC-03 | a preview never removes cells by itself", {
  s<-fx_run(fx_diagnosed(),"preview_qc_global",min_features=20,max_features=500,max_mt=20,use_mt=1)
  expect_equal(ncol(s$object),400); expect_equal(s$stage,"loaded"); expect_length(s$qc_preview$keep,400)
})
test_that("QC-04 | the agent cannot approve a QC preview", {
  s<-fx_run(fx_diagnosed(),"preview_qc_global",min_features=20,max_features=500,max_mt=20,use_mt=1)
  z<-dispatch(s,"apply_qc_preview",list(preview_id=s$qc_preview$id),"agent"); expect_false(z$result$ok); expect_equal(z$state$stage,"loaded")
})
test_that("QC-05 | human approval applies exactly the previewed cells", {
  s<-fx_run(fx_diagnosed(),"preview_qc_global",min_features=60,max_features=500,max_mt=20,use_mt=1); k<-sum(s$qc_preview$keep)
  s2<-fx_run(s,"apply_qc_preview",preview_id=s$qc_preview$id); expect_equal(ncol(s2$object),k); expect_equal(s2$stage,"filtered")
})
test_that("QC-06 | approving a stale or wrong preview ID is refused", {
  s<-fx_run(fx_diagnosed(),"preview_qc_global",min_features=20,max_features=500,max_mt=20,use_mt=1)
  expect_false(dispatch(s,"apply_qc_preview",list(preview_id=s$qc_preview$id+99L))$result$ok)
})
test_that("QC-07 | approving QC clears all downstream results", {
  s<-fx_clustered(); s<-fx_run(s,"preview_qc_global",min_features=20,max_features=500,max_mt=20,use_mt=1)
  s<-fx_run(s,"apply_qc_preview",preview_id=s$qc_preview$id)
  expect_equal(s$stage,"filtered"); expect_null(s$markers); expect_null(s$annotation); expect_null(s$connectivity)
})
test_that("QC-08 | adaptive preview filters fewer than 10% of clean simulated cells", {
  s<-fx_run(fx_diagnosed(),"preview_qc_adaptive",mad_k=3,by_group=1,use_mt=1,remove_doublets=0)
  expect_gt(mean(s$qc_preview$keep),0.9)
})
test_that("QC-09 | injected zero-count and low-depth cells are flagged (challenge data)", {
  d<-qc_demo_data(); s<-qc_configure(load_counts(new_state(),d$counts,"challenge",d$meta),"sample_id","scRNA","called_cells")
  s<-fx_run(fx_run(s,"qc_diagnose",mad_k=3),"preview_qc_adaptive",mad_k=3,by_group=1,use_mt=1,remove_doublets=0)
  bad<-d$meta$qc_truth %in% c("zero counts","low-depth"); expect_true(all(!s$qc_preview$keep[bad]))
  expect_lt(mean(!s$qc_preview$keep[d$meta$qc_truth=="baseline"]),0.05)
})
test_that("QC-10 | if MT filtering is requested but its adaptive cutoff cannot be computed, the user is warned", {
  d<-qc_demo_data(); s<-qc_configure(load_counts(new_state(),d$counts,"challenge",d$meta),"sample_id","scRNA","called_cells")
  s<-fx_run(fx_run(s,"qc_diagnose",mad_k=3),"preview_qc_adaptive",mad_k=3,by_group=1,use_mt=1,remove_doublets=0)
  ct<-s$qc_preview$cutoffs; expect_true(all(ct$source[ct$flag=="high_mito"]=="unavailable"))
  expect_true(any(grepl("itochondri",unlist(s$qc_preview$summary$warnings))),
    info="Most cells have 0% MT (MAD = 0), so no MT cutoff is applied, but the preview gives no warning")
})
test_that("QC-14 | a fixed (global) MT cutoff removes the injected high-mitochondrial cells", {
  d<-qc_demo_data(); s<-qc_configure(load_counts(new_state(),d$counts,"challenge",d$meta),"sample_id","scRNA","called_cells")
  s<-fx_run(fx_run(s,"qc_diagnose",mad_k=3),"preview_qc_global",min_features=1,max_features=1000,max_mt=20,use_mt=1)
  expect_gte(mean(!s$qc_preview$keep[d$meta$qc_truth=="high mitochondrial"]),0.9)
  expect_lt(mean(!s$qc_preview$keep[d$meta$qc_truth=="baseline"]),0.05)
})
test_that("QC-11 | qc_summary reports mitochondrial detection", {
  q<-qc_summary(fx_loaded()$object); expect_gt(q$mt_detected,0); expect_equal(q$cells,400)
})
test_that("QC-12 | raw counts are unchanged by diagnostics and previews", {
  s<-fx_loaded(); before<-get_counts(s); s<-fx_run(s,"qc_diagnose",mad_k=3)
  s<-fx_run(s,"preview_qc_global",min_features=20,max_features=500,max_mt=20,use_mt=1); expect_identical(get_counts(s),before)
})
