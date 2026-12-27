#!/usr/bin/env Rscript
# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Run the BERLIN unit-test suite and write a report.
# Usage (from inst/Agent_App):  Rscript tests/run_unit_tests.R [output_dir]
# Writes: BERLIN_unit_test_report.html, BERLIN_unit_test_results.csv, BERLIN_unit_test_junit.xml
# Exit status is 1 if any test fails or errors (for CI).
args <- commandArgs(trailingOnly=TRUE)
out_dir <- if(length(args)) args[1] else file.path("tests","results")
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
if(!file.exists("app.R")||!dir.exists("tests/testthat")) stop("Run from the Agent_App directory.")
suppressPackageStartupMessages(library(testthat))
Sys.setenv(BERLIN_APP_DIR=normalizePath("."))
app_dir <- normalizePath(".")
out_dir <- normalizePath(out_dir)

modules <- c(INP="Input contracts & loading",REG="Tool registry, validation & stage guards",QC="QC diagnostics, previews & human approval",
  PIPE="Analysis pipeline & accuracy on simulated truth",PB="17-stage QC playbook",ANN="Cell-identity ranking & human review",
  BER="Original BERLIN resources (ScType etc.)",REF="Reference-mapping adapters",AGT="Agent tool-calling loop (mock models)",
  MEM="Session memory, decision trace & API check",RPT="Report & export",APP="Shiny app launch & server wiring",DE="Differential expression Excel export",INT="Normalization & batch integration",EXP="Expression plots tab",CMP="Condition comparison (treatment / genotype)",LVL="Clustering levels",AGA="Agent marker reading & three-agent debate",META="Metadata explorer",COV="Covariates at normalization",PROG="Functional programs",TAM="Macrophage (TAM) subtypes",CTX="Experimental context from methods text",SORT="Sorted-population checks",SFG="scFlowGate flow-style gating",SURV="Survey first, evaluate afterwards",DOT="Marker dot heatmap",FAIL="Agent failure handling",PRIV="Data protection: nothing cell-level or R objects sent to the model")

started <- Sys.time()
res <- testthat::test_dir(file.path(app_dir,"tests","testthat"),reporter=testthat::ListReporter$new(),stop_on_failure=FALSE,stop_on_warning=FALSE)
elapsed <- as.numeric(difftime(Sys.time(),started,units="secs"))
setwd(app_dir)

rows <- lapply(res,function(t) {
  ex <- t$results; cls <- vapply(ex,function(e) class(e)[1],"")
  status <- if(any(cls %in% c("expectation_error","error"))) "ERROR" else if(any(cls=="expectation_failure")) "FAIL" else
    if(any(cls=="expectation_skip")) "SKIP" else "PASS"
  bad <- ex[cls %in% c("expectation_error","error","expectation_failure","expectation_skip")]
  msg <- paste(unique(vapply(bad,function(e) gsub("\\s+"," ",conditionMessage(e)),"")),collapse=" | ")
  id <- sub("^\\s*([A-Z]+-[0-9]+).*$","\\1",t$test); desc <- trimws(sub("^\\s*[A-Z]+-[0-9]+\\s*\\|\\s*","",t$test))
  data.frame(id=id,module=sub("-.*","",id),description=desc,status=status,expectations=sum(cls=="expectation_success"),
    seconds=round(as.numeric(t$real),2),message=msg,file=basename(t$file),stringsAsFactors=FALSE)
})
df <- do.call(rbind,rows)
df$module[df$module=="API"] <- "MEM"
df$order <- match(df$module,names(modules)); df <- df[order(df$order,df$id),]; df$order <- NULL
write.csv(df,file.path(out_dir,"BERLIN_unit_test_results.csv"),row.names=FALSE)

# JUnit XML for CI systems.
x <- function(s) gsub("\"","&quot;",gsub(">","&gt;",gsub("<","&lt;",gsub("&","&amp;",s))))
cases <- vapply(seq_len(nrow(df)),function(i) {r<-df[i,]
  inner <- switch(r$status,FAIL=sprintf('<failure message="%s"/>',x(r$message)),ERROR=sprintf('<error message="%s"/>',x(r$message)),
                  SKIP=sprintf('<skipped message="%s"/>',x(r$message)),"")
  sprintf('  <testcase classname="BERLIN.%s" name="%s %s" time="%s">%s</testcase>',r$module,r$id,x(r$description),r$seconds,inner)},"")
writeLines(c('<?xml version="1.0" encoding="UTF-8"?>',
  sprintf('<testsuite name="BERLIN" tests="%d" failures="%d" errors="%d" skipped="%d" time="%.1f">',nrow(df),sum(df$status=="FAIL"),sum(df$status=="ERROR"),sum(df$status=="SKIP"),elapsed),
  cases,'</testsuite>'),file.path(out_dir,"BERLIN_unit_test_junit.xml"))

# HTML report.
h <- function(s) as.character(htmltools::htmlEscape(s))
n <- table(factor(df$status,levels=c("PASS","FAIL","ERROR","SKIP")))
ver <- function(p) if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else "not installed"
badge <- function(s) sprintf('<span class="b %s">%s</span>',tolower(s),s)
mod <- do.call(rbind,lapply(names(modules),function(m) {d<-df[df$module==m,]; if(!nrow(d)) return(NULL)
  data.frame(m=m,name=modules[[m]],total=nrow(d),pass=sum(d$status=="PASS"),fail=sum(d$status=="FAIL"),err=sum(d$status=="ERROR"),skip=sum(d$status=="SKIP"))}))
mod_rows <- paste(sprintf('<tr><td><b>%s</b></td><td>%s</td><td>%d</td><td class="pass">%d</td><td class="%s">%d</td><td class="%s">%d</td><td>%d</td></tr>',
  mod$m,h(mod$name),mod$total,mod$pass,ifelse(mod$fail>0,"fail",""),mod$fail,ifelse(mod$err>0,"error",""),mod$err,mod$skip),collapse="")
all_rows <- paste(sprintf('<tr class="r-%s"><td>%s</td><td>%s</td><td>%s</td><td>%d</td><td>%.2f</td><td class="msg">%s</td></tr>',
  tolower(df$status),df$id,h(df$description),vapply(df$status,badge,""),df$expectations,df$seconds,h(df$message)),collapse="")
problems <- df[df$status %in% c("FAIL","ERROR"),]
prob_html <- if(!nrow(problems)) "<p>No failures or errors.</p>" else paste(sprintf('<div class="card %s"><h3>%s %s · %s</h3><p>%s</p><pre>%s</pre></div>',
  tolower(problems$status),badge(problems$status),problems$id,h(problems$description),h(problems$file),h(problems$message)),collapse="")
verdict <- if(n[["FAIL"]]+n[["ERROR"]]==0) '<div class="verdict ok">All executed tests passed</div>' else
  sprintf('<div class="verdict bad">%d test(s) failed or errored</div>',n[["FAIL"]]+n[["ERROR"]])
html <- paste0('<!DOCTYPE html><html><head><meta charset="utf-8"><title>BERLIN unit test report</title><style>
body{font-family:-apple-system,Segoe UI,Helvetica,Arial,sans-serif;max-width:1150px;margin:32px auto;padding:0 20px;color:#1f2937}
h1{margin-bottom:4px}h2{margin-top:36px;border-bottom:1px solid #e5e7eb;padding-bottom:6px}.sub{color:#6b7280}
.tiles{display:flex;gap:12px;margin:20px 0}.tile{flex:1;border:1px solid #e5e7eb;border-radius:10px;padding:14px 16px}
.tile .v{font-size:30px;font-weight:700}.tile .l{color:#6b7280;font-size:13px}
.verdict{padding:12px 16px;border-radius:8px;font-weight:600;margin-top:14px}.verdict.ok{background:#ecfdf5;color:#065f46}.verdict.bad{background:#fef2f2;color:#991b1b}
table{border-collapse:collapse;width:100%;font-size:13.5px}th,td{text-align:left;padding:7px 9px;border-bottom:1px solid #f0f1f3;vertical-align:top}
th{background:#f9fafb;font-weight:600}td.msg{color:#6b7280;font-size:12px;max-width:380px}
.b{display:inline-block;padding:1px 8px;border-radius:10px;font-size:11.5px;font-weight:700}.b.pass{background:#d1fae5;color:#065f46}
.b.fail{background:#fee2e2;color:#991b1b}.b.error{background:#fde68a;color:#78350f}.b.skip{background:#e5e7eb;color:#374151}
td.pass{color:#065f46}td.fail{color:#991b1b;font-weight:700}td.error{color:#92400e;font-weight:700}
.card{border:1px solid #fecaca;background:#fffafa;border-radius:8px;padding:10px 14px;margin:10px 0}.card.error{border-color:#fde68a;background:#fffdf5}
.card h3{margin:4px 0;font-size:15px}pre{white-space:pre-wrap;font-size:12px;background:#f9fafb;padding:8px;border-radius:6px}
</style></head><body>
<h1>BERLIN agent workbench · unit test report</h1><div class="sub">Generated ',format(Sys.time(),"%Y-%m-%d %H:%M %Z"),' · ',nrow(df),' tests · ',sum(df$expectations),' assertions · ',sprintf("%.0f",elapsed),' s</div>',
verdict,'<div class="tiles">',
sprintf('<div class="tile"><div class="v" style="color:#065f46">%d</div><div class="l">Passed</div></div>',n[["PASS"]]),
sprintf('<div class="tile"><div class="v" style="color:#991b1b">%d</div><div class="l">Failed</div></div>',n[["FAIL"]]),
sprintf('<div class="tile"><div class="v" style="color:#92400e">%d</div><div class="l">Errors</div></div>',n[["ERROR"]]),
sprintf('<div class="tile"><div class="v" style="color:#374151">%d</div><div class="l">Skipped (optional dependencies)</div></div>',n[["SKIP"]]),
'</div><h2>Results by module</h2><table><tr><th>Code</th><th>Module</th><th>Tests</th><th>Pass</th><th>Fail</th><th>Error</th><th>Skip</th></tr>',mod_rows,'</table>',
'<h2>Failures and errors</h2>',prob_html,
'<h2>All tests</h2><table><tr><th>ID</th><th>What is tested</th><th>Result</th><th>Assertions</th><th>Time (s)</th><th>Message</th></tr>',all_rows,'</table>',
'<h2>Test data and scope</h2><p>All tests are offline and deterministic. Analysis tests use the bundled simulated PBMC-like data (400 cells; T, NK, B and monocyte programs, 100 each, with planted ligand-receptor pairs) and the QC challenge data (known injected zero-count, low-depth, high-mitochondrial, stress, hemoglobin and multiplet profiles), so accuracy is checked against known truth. Agent tests use scripted mock models for the OpenAI Responses and Chat Completions protocols; no real model is called, so model judgment is not evaluated. Skipped tests need optional packages (SingleR/celldex, scGate, Azimuth) that were not installed. Passing on simulated data shows the code works as designed; it does not establish performance on real tissue.</p>',
'<h2>Environment</h2><table>',paste(sprintf('<tr><td>%s</td><td>%s</td></tr>',c("R","Seurat","SeuratObject","Matrix","shiny","testthat","Platform"),
  c(R.version.string,ver("Seurat"),ver("SeuratObject"),ver("Matrix"),ver("shiny"),ver("testthat"),R.version$platform)),collapse=""),'</table></body></html>')
writeLines(html,file.path(out_dir,"BERLIN_unit_test_report.html"))
cat(sprintf("BERLIN unit tests: %d passed, %d failed, %d errors, %d skipped (%.0f s). Report: %s\n",
  n[["PASS"]],n[["FAIL"]],n[["ERROR"]],n[["SKIP"]],elapsed,file.path(out_dir,"BERLIN_unit_test_report.html")))
quit(status=if(n[["FAIL"]]+n[["ERROR"]]>0) 1 else 0)
