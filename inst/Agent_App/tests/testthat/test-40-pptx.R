# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
test_that("PPT-01 slide deck: title, introduction, pipeline, methods, results, key findings, appendix", {
  skip_if_not_installed("officer")
  s <- fx_clustered(); s$upload_name <- "demo.rds"; f <- tempfile(fileext=".pptx")
  write_pptx_report(s,f,when=as.POSIXct("2026-12-22 10:30:00",tz="UTC"))
  d <- officer::read_pptx(f); expect_equal(unname(unlist(officer::slide_size(d))),c(13.333,7.5),tolerance=.01)
  x <- officer::pptx_summary(d); txt <- paste(x$text[!is.na(x$text)],collapse=" | ")
  for(k in c("Single-cell RNA-seq analysis report","Generated 2026-12-22 10:30","Introduction","Analytical pipeline","Methods:","References","Results overview","Key findings","Appendix: analysis flowchart","Appendix: software"))
    expect_match(txt,k,fixed=TRUE)
  expect_gte(length(d),10); expect_gt(sum(x$content_type=="image",na.rm=TRUE),2)
})
test_that("PPT-02 sentence splitting keeps decimals and abbreviations; long bullets get a smaller font", {
  v <- pp_sentences("Resolution 0.5 gave 8 clusters (e.g. CD8). Next sentence here; \u2212log10 p ranks genes.")
  expect_equal(length(v),3); expect_match(v[1],"0.5 gave 8 clusters")
  expect_lt(pp_fit(rep(strrep("word ",80),6),4,3)$pt,16)
})
