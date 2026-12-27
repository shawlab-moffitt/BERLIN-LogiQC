# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
test_that("CC-01 cell types come from the annotation column, small groups are left out", {
  s <- fx_clustered()
  s$object$harmonized_label <- ifelse(as.character(s$object$seurat_clusters) %in% c("0","1"),"T cell \u00b7 Effector + Cytotoxic","Myeloid cell")
  s$object$harmonized_label[1:3] <- "Rare"
  expect_equal(cc_default_group(s),"harmonized_label")
  l <- cc_cell_labels(s,"harmonized_label",min_cells=10,short=TRUE)
  expect_setequal(levels(l),c("T cell \u00b7 Effector","Myeloid cell")); expect_equal(attr(l,"dropped"),"Rare"); expect_true(all(is.na(l[1:3])))
  expect_true(all(grepl("^C",levels(cc_cell_labels(s,"seurat_clusters")))))
  expect_error(cc_cell_labels(s,"harmonized_label",min_cells=1e5),"Fewer than two")
})
test_that("CC-02 quick screen groups by cell type", {
  s <- fx_clustered(); s$object$harmonized_label <- paste("Type",as.character(s$object$seurat_clusters))
  s <- fx_run(s,"screen_connectivity",min_pct=.1,top_n=50)
  expect_equal(s$connectivity$group_by,"harmonized_label"); expect_true(all(grepl("^Type",s$connectivity$table$sender)))
})
test_that("CC-03 CellChat runs between cell types, compares conditions, and the agent summary is aggregate only", {
  skip_if_not(cc_available(),"CellChat not installed")
  s <- fx_clustered(); s$object$harmonized_label <- paste("Type",as.character(s$object$seurat_clusters))
  s$object$condition <- rep(c("WT","KO"),length.out=ncol(s$object))
  z <- dispatch(s,"run_cellchat",list(group_by="harmonized_label",split_by="condition",min_cells=5),"manual")
  expect_true(z$result$ok); s <- z$state; cc <- s$cellchat
  expect_true(all(grepl("^Type",cc$levels))); expect_equal(sort(names(cc$by)),c("KO","WT")); expect_false(is.null(cc$merged))
  lr <- cc_lr_table(cc$all); expect_true(all(lr$pval<=0.05)); expect_true(all(lr$source %in% cc$levels))
  a <- dispatch(s,"get_cellchat_summary",list(n=10),"agent"); expect_true(a$result$ok)
  expect_identical(model_guard_check(cc_summary(s,10),s),character(0))
  et <- cc_lr_expr_table(s,"all",10)
  expect_true(all(c("ligand_pct_in_source","receptor_pct_in_target","low_detection","prob_WT","prob_KO","log2_KO_vs_WT") %in% names(et)))
  expect_true(all(et$ligand_pct_in_source>=0 & et$ligand_pct_in_source<=100,na.rm=TRUE))
  p <- cc_summary_text(s); expect_gte(length(p),3); expect_match(p[1],"significant ligand"); expect_match(p[2],"Comparing KO with WT")
  expect_identical(model_guard_check(list(p=p,t=et[,c("source","target","interaction","prob")]),s),character(0))
  g <- cc_fig_lr_dot(s,"all",10,NULL,TRUE); expect_s3_class(g,"ggplot"); expect_true(all(grepl(" \\| (WT|KO)$",levels(g$data$group))))
  expect_true(any(g$data$used)); expect_s3_class(cc_fig_lr_dot(s,"KO",10),"ggplot")
  for(f in list(quote(cc_fig_circle(s)),quote(cc_fig_heatmap(s)),quote(cc_fig_role_scatter(s)),quote(cc_fig_compare_bars(s)),quote(cc_fig_diff_circle(s))))
    expect_no_error(fig_write(list(q=f,env=environment()),tempfile(fileext=".png"),"png",8,5,72))
})
