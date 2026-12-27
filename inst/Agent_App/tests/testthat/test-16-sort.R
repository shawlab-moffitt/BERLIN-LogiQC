# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# SORT: a declared sorted population flags identities outside it as potentially false
use_app_dir()
fx_cd8_sorted <- function() {
  if(is.null(.fx$cd8)) .fx$cd8<-fx_run(ann_configure(fx_clustered(),"human","tumor","cd8_t","CD8+ sorted TILs (fixture)"),"rank_cell_identities")
  .fx$cd8
}
test_that("SORT-01 | CD8 sort: CD8 and generic T labels are inside; CD4, NK, myeloid, B and gamma-delta are outside", {
  ctx<-list(enrichment="cd8_t")
  expect_true(all(ann_label_in_sort(c("CD8T","CD8_TEX","Tcell","T cells, CD8+, effector memory","Cytotoxic CD8 T cell"),ctx)))
  expect_false(any(ann_label_in_sort(c("CD4T","Treg","NK","NK cell","MoMac","Monocytes","Bcell","gdT"),ctx)))
  expect_true(all(is.na(ann_label_in_sort(c("Unassigned","Multi"),ctx)))); expect_true(is.na(ann_label_in_sort("NK",list(enrichment="unselected"))))
})
test_that("SORT-02 | marker ranking flags non-T clusters as outside the CD8 sort, and T clusters are not flagged", {
  s<-fx_cd8_sorted(); maj<-majority(as.character(s$object$seurat_clusters),fx_truth(s))
  for(k in names(maj)) {x<-s$cell_annotation$ranking$clusters[[k]]; lab<-ann_top_label(x,with_state=FALSE)
    if(maj[[k]] %in% c("NK","B","Mono") && lab!="Unresolved") expect_match(lab,"potentially false",label=paste("cluster",k,maj[[k]]))
    if(maj[[k]]=="T") expect_false(grepl("potentially false",lab),label=paste("cluster",k))}
})
test_that("SORT-03 | a proposal outside the sort is marked potentially false, explains why, and cannot be approved in one click", {
  s<-fx_cd8_sorted(); maj<-majority(as.character(s$object$seurat_clusters),fx_truth(s)); k<-names(maj)[maj=="B"][1]
  s<-fx_run(s,"propose_cell_identity",cluster=k,candidate_id="b_cell"); p<-s$cell_annotation$proposals[[k]]
  expect_true(p$potentially_false); expect_match(p$question,"outside the sorted population"); expect_false(gate_ann_one_click(p))
})
test_that("SORT-04 | reference and scGate comparisons carry a sort check", {
  s<-fx_cd8_sorted(); rows<-ref_cell_rows(s,colnames(s$object),ifelse(fx_truth(s)=="T","CD8T","NK"),ifelse(fx_truth(s)=="T","CD8T","NK"))
  s<-ref_store(s,"mock_ref","Mock","mock",rows,"cell",list()); cmp<-ref_compare(s,"all")
  expect_true("sort_check" %in% names(cmp)); expect_true(any(grepl("OUTSIDE",cmp$sort_check))); expect_true(any(cmp$sort_check=="inside sorted population"))
})
test_that("SORT-05 | without a declared sort nothing is flagged", {
  s<-fx_annotated(); expect_false(any(grepl("potentially false",vapply(s$cell_annotation$ranking$clusters,ann_top_label,""))))
})
