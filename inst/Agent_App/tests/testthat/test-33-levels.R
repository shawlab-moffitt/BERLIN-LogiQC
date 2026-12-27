# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
test_that("LVL-01 | annotation columns carry the resolution, survive a level switch and are cleared by reclustering", {
  s<-fx_run(fx_annotated(),"score_functional_programs",groups="default",custom="none"); s<-fx_run(s,"harmonize_annotation",stage="no")
  r<-cl_fmt(s$clustering$active); nm<-names(s$object[[]])
  expect_true(all(paste0(c("harmonized_label","final_cell_type","functional_program"),"_res_",r) %in% nm))
  other<-setdiff(s$clustering$levels,s$clustering$active)[1]
  s2<-set_cluster_level(s,other); expect_true(paste0("harmonized_label_res_",r) %in% names(s2$object[[]]))
  expect_false("harmonized_label" %in% names(s2$object[[]]))
  s3<-fx_run(s,"cluster_umap",dims=10,resolution=0.5,k=20); nm3<-names(s3$object[[]]); expect_false(any(grepl("_res_[0-9.]+$",nm3[!grepl("^cluster_res_",nm3)])))
  expect_true(all(paste0("cluster_res_",cl_fmt(s3$clustering$levels)) %in% nm3))
  expect_null(s3$cell_annotation$harmonized)
})
test_that("LVL-02 | every kept resolution is annotated on its own clusters, rules only, without touching the reviewed level", {
  s<-fx_run(fx_annotated(),"score_functional_programs",groups="default",custom="none"); s<-fx_run(s,"harmonize_annotation",stage="no"); before<-harm_current(s)
  s<-fx_run(s,"harmonize_all_levels",levels="all"); L<-s$cell_annotation$harmonized_levels
  expect_setequal(names(L),paste0("res_",cl_fmt(s$clustering$levels)))
  for(n in names(L)) {x<-L[[n]]; expect_setequal(x$table$cluster,unique(as.character(s$object[[cl_col(x$resolution)]][,1])))
    expect_true(paste0("harmonized_label_",n) %in% names(s$object[[]]))}
  expect_equal(harm_current(s)$harmonized_label,before$harmonized_label)
  expect_s3_class(level_umap_grid(s),"patchwork"); expect_true(nrow(level_summary(s))>0)
})

test_that("LVL-03 | fast mode annotates the other levels from cell-level calls and programs, without markers", {
  s<-fx_run(fx_annotated(),"score_functional_programs",groups="default",custom="none"); s<-fx_run(s,"harmonize_annotation",stage="no")
  s<-fx_run(s,"harmonize_all_levels",levels="others",mode="fast"); L<-s$cell_annotation$harmonized_levels
  expect_setequal(names(L),paste0("res_",cl_fmt(setdiff(s$clustering$levels,s$clustering$active))))
  expect_true(all(vapply(L,function(x) identical(x$mode,"fast"),TRUE)))
  expect_false(dispatch(s,"harmonize_all_levels",list(levels="all",mode="quick"),"agent")$result$ok)
})
test_that("LVL-04 | section 3 shows the section 2 label: stale pending proposals are replaced or withdrawn, approvals are kept", {
  s<-fx_run(fx_annotated(),"score_functional_programs",groups="default",custom="none"); ks<-ann_cluster_ids(s)
  for(k in ks) s<-ann_propose(s,k,"unassigned",rationale="older step")
  s<-fx_run(s,"harmonize_annotation",stage="yes"); h<-harm_current(s)
  expect_equal(unname(vapply(h$cluster,function(k) de_cluster_identity(s,k)$cell_type,"")),h$harmonized_label)
})
