# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
mock_summary <- function(record=NULL) function(config,body) {if(!is.null(record)) record(body$input[[1]]$content)
  list(output=list(fmsg(jsonlite::toJSON(list(qc_summary=list("QC para one.","QC para two."),analysis_summary=list("Analysis one.","Analysis two.")),auto_unbox=TRUE))))}
test_that("REP-01 | methods text uses only verified references, cites by PMID and reflects the parameters used", {
  s<-fx_run(fx_annotated(),"score_functional_programs",groups="default",custom="none"); s<-fx_run(s,"harmonize_annotation",stage="no")
  m<-methods_text(s); R<-rep_refs()
  expect_true(all(m$keys %in% R$key)); expect_true(all(grepl("^[0-9]{7,8}$",R$pmid)))
  txt<-paste(unlist(m$sections),collapse=" "); pm<-regmatches(txt,gregexpr("PMID: [0-9]+",txt))[[1]]
  expect_true(length(pm)>0); expect_true(all(sub("PMID: ","",pm) %in% R$pmid))
  expect_match(txt,"UCell"); expect_match(txt,"Louvain"); expect_match(txt,"FindMarkers")
  expect_equal(length(m$refs),length(m$keys))
  f<-tempfile(fileext=".md"); write_methods_file(s,f,"md"); expect_match(paste(readLines(f),collapse="\n"),"## References")
})
test_that("REP-02 | QC and analysis reports include figures, computed summaries and, when written, the AI summary", {
  s<-fx_run(fx_annotated(),"score_functional_programs",groups="default",custom="none"); s<-fx_run(s,"harmonize_annotation",stage="no")
  seen<-character(); s<-report_ai_summaries(s,config=mock_cfg(),send=mock_summary(function(t) seen<<-c(seen,t)))
  expect_equal(s$reports$ai$qc,c("QC para one.","QC para two.")); expect_false(any(grepl("AAACCT|CAAGTT",seen)))
  f1<-tempfile(fileext=".html"); write_qc_report_v2(s,f1); x1<-paste(readLines(f1,warn=FALSE),collapse="")
  f2<-tempfile(fileext=".html"); write_analysis_report_v2(s,f2); x2<-paste(readLines(f2,warn=FALSE),collapse="")
  expect_match(x1,"QC para one"); expect_match(x2,"Analysis one"); expect_match(x2,"Key numbers")
  expect_gte(lengths(regmatches(x2,gregexpr("<figure>",x2))),3); expect_match(x2,"PMID: ")
})
