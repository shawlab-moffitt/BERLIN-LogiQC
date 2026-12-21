test_that("LVL-01 | annotation columns carry the resolution, survive a level switch and are cleared by reclustering", {
  s<-fx_run(fx_annotated(),"score_functional_programs",groups="default",custom="none"); s<-fx_run(s,"harmonize_annotation",stage="no")
  r<-cl_fmt(s$clustering$active); nm<-names(s$object[[]])
  expect_true(all(paste0(c("harmonized_label","final_cell_type","functional_program"),"_res_",r) %in% nm))
  other<-setdiff(s$clustering$levels,s$clustering$active)[1]
  s2<-set_cluster_level(s,other); expect_true(paste0("harmonized_label_res_",r) %in% names(s2$object[[]]))
  expect_false("harmonized_label" %in% names(s2$object[[]]))
  s3<-fx_run(s,"cluster_umap",dims=10,resolution=0.5,k=20); expect_false(any(grepl("_res_[0-9.]+$",names(s3$object[[]]))))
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
