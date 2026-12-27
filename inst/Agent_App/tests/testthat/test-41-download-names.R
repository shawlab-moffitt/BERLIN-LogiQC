# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
test_that("DL-01 download names: keywords, dataset, date and time; letters, digits and underscores only", {
  when <- as.POSIXct("2026-12-22 14:05:00",tz="UTC")
  n <- dl_name("CellChat significant links","\u03b3\u03b4 T cell \u00b7 Tissue-resident (CD8+)",ext="csv",when=when)
  expect_match(n,"^BERLIN_LogiQC_CellChat_significant_links_gd_T_cell_Tissue_resident_CD8pos_20261222_1405\\.csv$")
  expect_false(grepl("[^A-Za-z0-9_.]",n))
  s <- shiny::MockShinySession$new(); s$userData$dl_dataset <- "CD8 Ovarian TILs (KO vs WT).Rds"
  n2 <- shiny::withReactiveDomain(s,dl_name("QC_report",ext="html",when=when))
  expect_equal(n2,"BERLIN_LogiQC_QC_report_CD8_Ovarian_TILs_KO_vs_WT_20261222_1405.html")
  expect_lt(nchar(dl_name(strrep("very long name ",30),ext="xlsx")),170)
  expect_equal(fig_keywords("cc_circle"),"CellChat_circle"); expect_equal(fig_keywords("rep_flow"),"analysis_flowchart")
})
