# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
test_that("FLOW-01 flowchart lists the steps run, with programs, parameters, inputs, who and when", {
  s <- fx_clustered(); s$upload_name <- "my_study.rds"; s$loaded_at <- "2026-12-22 09:00:00 UTC"
  st <- flow_steps(s); ti <- vapply(st,function(z) z$title,"")
  expect_equal(ti[1],"Input data"); expect_true("Dimensionality reduction & clustering" %in% ti)
  expect_false("Gene set enrichment (GSEA)" %in% ti); expect_false("Cell\u2013cell communication" %in% ti)
  expect_match(st[[1]]$inputs[1],"my_study.rds"); expect_false(is.na(st[[1]]$time))
  k <- which(ti=="Dimensionality reduction & clustering"); expect_false(is.na(st[[k]]$time)); expect_match(st[[k]]$program,"Seurat")
  expect_true(any(grepl("Resolutions",st[[k]]$params)))
  p <- flow_plot(s,st,when=as.POSIXct("2026-12-22 10:30:00",tz="UTC")); expect_s3_class(p,"ggplot"); expect_match(p$labels$subtitle,"Generated 2026-12-22 10:30")
  expect_no_error(fig_write(list(q=quote(p),env=environment()),tempfile(fileext=".png"),"png",flow_size(s,st)[["width"]],flow_size(s,st)[["height"]],72))
  lg <- flow_legend(s,st,as.POSIXct("2026-12-22 10:30:00",tz="UTC")); expect_match(lg,"2026-12-22 at 10:30"); expect_match(lg,if(length(st)==1) "the analysis step" else paste(length(st),"analysis steps"))
})
test_that("FLOW-02 the HTML report embeds the flowchart (SVG), legend and step table", {
  s <- fx_clustered(); f <- tempfile(fileext=".html"); write_flowchart_report(s,f)
  h <- paste(readLines(f,warn=FALSE),collapse="\n")
  expect_match(h,"<svg"); expect_match(h,"Figure.</b> Analysis workflow"); expect_match(h,"<th>Program</th>"); expect_match(h,"Generated 20")
})
test_that("FLOW-03 the Explain digest pseudonymises the file name", {
  s <- fx_clustered(); s$upload_name <- "Secret_Study_2026.rds"
  j <- json(fig_digest(list(q=quote(flow_plot(s)),env=environment()),s,"rep_flow"))
  expect_false(grepl("Secret_Study_2026",j)); expect_true(grepl("dataset_file",j)); expect_true(grepl("workflow",j))
})
