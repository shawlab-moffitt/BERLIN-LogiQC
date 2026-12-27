# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# RPT: report and export
use_app_dir()
test_that("RPT-01 | the HTML report is produced with embedded figures", {
  f<-tempfile(fileext=".html"); on.exit(unlink(f)); write_report(fx_clustered(),f); h<-paste(readLines(f),collapse="")
  expect_gt(file.size(f),1000); expect_match(h,"data:image/png;base64",fixed=TRUE)
})
test_that("RPT-02 | the QC-only report is produced", {
  f<-tempfile(fileext=".html"); on.exit(unlink(f)); s<-fx_run(fx_loaded(),"qc_diagnose",mad_k=3); write_report(s,f,qc_only=TRUE); expect_gt(file.size(f),1000)
})
test_that("RPT-03 | the report includes the audit log of executed tools", {
  f<-tempfile(fileext=".html"); on.exit(unlink(f)); write_report(fx_clustered(),f); h<-paste(readLines(f),collapse="")
  for(t in c("qc_diagnose","normalize","cluster_umap","find_markers")) expect_match(h,t,fixed=TRUE)
})
test_that("RPT-04 | the report includes the agent decision trace when present", {
  s<-fx_loaded(); api<-mock_responses(list(list(freason("unique-reason-text"),fmsg("ans"))))
  r<-agent_plan("q",s,mock_cfg(),execute=function(n,a) list(ok=TRUE),api=api,trace=s$agent); s$agent<-attr(r,"trace")
  f<-tempfile(fileext=".html"); on.exit(unlink(f)); write_report(s,f); expect_match(paste(readLines(f),collapse=""),"unique-reason-text",fixed=TRUE)
})
test_that("RPT-05 | the report never contains the API key", {
  old<-Sys.getenv("BERLIN_API_KEY"); Sys.setenv(BERLIN_API_KEY="sk-SECRET-TEST-KEY"); on.exit(Sys.setenv(BERLIN_API_KEY=old))
  f<-tempfile(fileext=".html"); write_report(fx_clustered(),f); expect_false(grepl("sk-SECRET-TEST-KEY",paste(readLines(f),collapse=""),fixed=TRUE)); unlink(f)
})
test_that("RPT-06 | export keeps raw counts and adds ScType metadata", {
  s<-be_sctype(fx_annotated(),"immune",2,.25); q<-be_export(s)
  expect_true(any(grepl("^BERLIN_sctype_",names(q[[]])))); expect_equal(sum(SeuratObject::LayerData(q,layer="counts")),sum(get_counts(s)))
})
test_that("RPT-07 | the audit table has one row per dispatched call", {
  s<-fx_clustered(); expect_equal(nrow(audit_table(s)),length(s$audit))
})
