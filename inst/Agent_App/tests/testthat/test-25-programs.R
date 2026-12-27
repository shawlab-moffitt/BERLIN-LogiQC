# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# PROG: functional programs written to the Seurat object
use_app_dir()
test_that("PROG-01 | the default library includes stemness, exhaustion, effector, proliferation and general programs", {
  g<-prog_default_groups(); expect_true(all(c("Stemness / self-renewal (TCF1+)","Terminally exhausted","Progenitor exhausted (TCF1+)","Proliferation","Early activation (NR4A / AP-1)") %in% g))
})
test_that("PROG-02 | scoring writes program, final cell type and score columns; prioritized program per cluster", {
  s<-fx_run(fx_annotated(),"score_functional_programs",groups="default",custom="Lymphoid core: CD3D, CD3E, LCK, MS4A1")
  m<-s$object[[]]; expect_true(all(c("functional_program","functional_program_2nd","functional_program_cell","final_cell_type","final_identity_program") %in% names(m)))
  expect_true(prog_col("Lymphoid core") %in% names(m)); expect_equal(nrow(s$programs$table),length(unique(m$seurat_clusters)))
  expect_true(all(m$functional_program == s$programs$table$prioritized_program[match(as.character(m$seurat_clusters),s$programs$table$cluster)]))
  expect_s3_class(prog_heatmap(s),"ggplot")
})
test_that("PROG-03 | the export carries the final cell type and programs; reclustering removes stale columns", {
  s<-fx_run(fx_annotated(),"score_functional_programs",groups="Cytotoxic effector",custom="B core: MS4A1, CD79A, CD19")
  q<-be_export(s); expect_true(all(c("final_cell_type","functional_program") %in% names(q[[]])))
  s2<-fx_run(s,"cluster_umap",dims=12,resolution=.4,k=15); expect_length(grep(prog_cols_pattern,names(s2$object[[]])),0); expect_null(s2$programs)
})
test_that("PROG-04 | bad input is refused with a readable message; the agent summary passes the guard", {
  expect_false(dispatch(fx_annotated(),"score_functional_programs",list(groups="Not a program"),"agent")$result$ok)
  expect_error(prog_parse_custom("Bad: CD3D"),"at least 3 genes")
  s<-fx_run(fx_annotated(),"score_functional_programs"); r<-dispatch(s,"get_functional_programs",list(),"agent"); expect_true(r$result$ok); expect_length(model_guard_check(r$result,s),0)
})
