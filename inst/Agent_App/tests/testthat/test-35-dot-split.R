# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
test_that("DOT-01 dot heatmap rows can be grouped by any column and split by condition", {
  s <- fx_clustered()
  s$object$condition <- rep(c("WT","KO"), length.out = ncol(s$object))
  s <- fx_run(s, "run_marker_dotplot", top_n = 2)
  r <- be_dot_rows(s, "cluster", "condition", labels = FALSE, min_cells = 1)
  expect_true(all(grepl(" \\| (WT|KO)$", levels(r))))
  expect_equal(length(levels(r)), 2 * length(unique(s$object$seurat_clusters)))
  z <- be_dot_rows_table(s, s$berlin$dotplot$genes, r)
  expect_true(all(c("cluster","n_cells","gene","mean_log","detected_pct") %in% names(z)))
  p <- be_dot_fig(s, "scaled", style = "basic", group_by = "cluster", split_by = "condition")
  expect_s3_class(p, "ggplot")
  p2 <- be_dot_fig(s, "scaled", style = "basic", group_by = "condition", split_by = "none")
  expect_equal(nlevels(p2$data$cluster), 2)
  expect_gt(be_dot_size(s, "cluster", "condition")[["height"]], be_dot_size(s)[["height"]] - 1e-9)
})

test_that("DOT-02 grouped gene lists: lines, R list syntax with curly quotes, and plain lists", {
  g <- be_parse_gene_groups("B_Cells: Cd19, Ms4a1\nT_Cells = Cd3d Cd3e\n")
  expect_equal(g$group, c("B_Cells","B_Cells","T_Cells","T_Cells"))
  r <- be_parse_gene_groups("markers <- list(\n Pan = c(\u201cPtprc\u201d),\n DC = c(\u201cItgax\u201d, \u201cH2-Ab1\"))")
  expect_equal(r$gene, c("Ptprc","Itgax","H2-Ab1")); expect_equal(r$group, c("Pan","DC","DC"))
  p <- be_parse_gene_groups("CD3D,CD3E"); expect_true(all(is.na(p$group)))
  d <- be_parse_gene_groups(be_default_gene_groups)
  expect_equal(length(unique(d$group)), 14); expect_true(nrow(d) <= 80)
  s <- fx_run(fx_clustered(), "run_berlin_dotplot", genes = "T_Cells: CD3D, CD3E\nB_Cells: MS4A1, ZZ_MISSING")
  dp <- s$berlin$dotplot
  expect_equal(unname(dp$group_of[c("CD3D","MS4A1")]), c("T Cells","B Cells"))
  expect_true("ZZ_MISSING" %in% dp$missing)
  expect_s3_class(be_dot_fig(s, "scaled", style = "basic"), "ggplot")
})
