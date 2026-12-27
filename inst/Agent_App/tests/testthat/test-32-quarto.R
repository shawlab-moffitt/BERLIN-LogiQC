# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
test_that("QMD-01 | the Quarto bundle holds the document, the source code and the recorded decisions, and replays every analysis step", {
  s<-fx_run(fx_annotated(),"score_functional_programs",groups="default",custom="none")
  s<-audit_event(s,"configure_condition_design",list(condition="condition",reference="ctrl",test="stim",replicate="none"),"OK","manual")
  ch<-qx_chunks(s); code<-paste(vapply(ch,function(x) x$code,""),collapse="\n")
  tools<-unique(vapply(Filter(function(e) identical(e$status,"OK") && exists(e$tool,registry,inherits=FALSE) && isTRUE(registry[[e$tool]]$mutates),s$audit),function(e) e$tool,""))
  expect_true(all(vapply(tools,function(t) grepl(paste0('step(s, "',t,'"'),code,fixed=TRUE),TRUE)))
  expect_match(code,"cmp_set_design")
  old<-setwd(BERLIN_APP_DIR); on.exit(setwd(old)); z<-tempfile(fileext=".zip"); write_quarto_bundle(s,z,"demo.rds")
  f<-utils::unzip(z,list=TRUE)$Name
  expect_true(all(c("BERLIN_analysis.qmd","recorded_decisions.rds","README.md","berlin/R/engine.R","berlin/knowledge/methods_references.csv") %in% f))
  d<-tempfile(); utils::unzip(z,exdir=d); q<-readLines(file.path(d,"BERLIN_analysis.qmd"))
  expect_true(any(grepl("^# Reproducibility check",q))); expect_true(any(grepl("input: \"demo.rds\"",q,fixed=TRUE)))
  r<-tempfile(fileext=".R"); knitr::purl(file.path(d,"BERLIN_analysis.qmd"),output=r,quiet=TRUE); expect_silent(parse(r))
  rec<-readRDS(file.path(d,"recorded_decisions.rds")); expect_true(all(c("annotation_context","harmonized","check") %in% names(rec)))
})
