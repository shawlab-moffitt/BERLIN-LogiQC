# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# ANN: evidence-based identity ranking and the human review gate
use_app_dir()
test_that("ANN-01 | ranking requires confirmed experimental context", {
  expect_false(dispatch(fx_clustered(),"rank_cell_identities")$result$ok)
})
test_that("ANN-02 | the top-ranked identity matches the simulated truth for every cluster", {
  s<-fx_annotated(); maj<-majority(as.character(s$object$seurat_clusters),fx_truth(s))
  want<-list(T="T",NK="NK",B="B",Mono="Mono|Myeloid|monocyte")
  for(x in s$cell_annotation$ranking$clusters) {lin<-x$ranking$lineage[1];lab<-x$ranking$cell_type[1]
    expect_true(grepl(want[[maj[[x$cluster]]]],paste(lin,lab),ignore.case=TRUE),info=paste(x$cluster,lab))}
})
test_that("ANN-03 | scores are labelled heuristics, not probabilities", {
  x<-fx_annotated()$cell_annotation$ranking$clusters[[1]]; expect_match(x$caution,"not a classifier probability")
})
test_that("ANN-04 | a proposal always carries the experimental-design question", {
  s<-fx_annotated(); cl<-s$cell_annotation$ranking$clusters[[1]]
  s<-fx_run(s,"propose_cell_identity",cluster=cl$cluster,candidate_id=cl$ranking$candidate_id[1])
  expect_match(s$cell_annotation$proposals[[cl$cluster]]$question,"experiment|design")
})
test_that("ANN-05 | the agent cannot approve or review an identity", {
  s<-fx_annotated(); cl<-s$cell_annotation$ranking$clusters[[1]]
  s<-fx_run(s,"propose_cell_identity",cluster=cl$cluster,candidate_id=cl$ranking$candidate_id[1]); p<-s$cell_annotation$proposals[[cl$cluster]]
  z<-dispatch(s,"review_cell_identity",list(cluster=cl$cluster,proposal_id=p$proposal_id,plausibility="expected",decision="approve",user_note="ok"),"agent")
  expect_false(z$result$ok); expect_null(z$state$annotation)
})
test_that("ANN-06 | a human approval applies the label to every cell of that cluster only", {
  s<-fx_annotated(); cl<-s$cell_annotation$ranking$clusters[[1]]
  s<-fx_run(s,"propose_cell_identity",cluster=cl$cluster,candidate_id=cl$ranking$candidate_id[1]); p<-s$cell_annotation$proposals[[cl$cluster]]
  s<-fx_run(s,"review_cell_identity",cluster=cl$cluster,proposal_id=p$proposal_id,plausibility="expected",decision="approve",user_note="Matches design")
  inside<-as.character(s$object$seurat_clusters)==cl$cluster
  expect_true(all(s$object$cluster_label[inside]==p$cell_type)); expect_true(all(grepl("^Cluster",s$object$cluster_label[!inside])))
  expect_true(all(s$object$annotation_status[inside]=="Human-reviewed provisional"))
})
test_that("ANN-07 | an 'uncertain' answer cannot be used to approve", {
  s<-fx_annotated(); cl<-s$cell_annotation$ranking$clusters[[1]]
  s<-fx_run(s,"propose_cell_identity",cluster=cl$cluster,candidate_id=cl$ranking$candidate_id[1]); p<-s$cell_annotation$proposals[[cl$cluster]]
  expect_false(dispatch(s,"review_cell_identity",list(cluster=cl$cluster,proposal_id=p$proposal_id,plausibility="uncertain",decision="approve",user_note="unsure"))$result$ok)
})
test_that("ANN-08 | an empty rationale is refused", {
  s<-fx_annotated(); cl<-s$cell_annotation$ranking$clusters[[1]]
  s<-fx_run(s,"propose_cell_identity",cluster=cl$cluster,candidate_id="unassigned"); p<-s$cell_annotation$proposals[[cl$cluster]]
  expect_false(dispatch(s,"review_cell_identity",list(cluster=cl$cluster,proposal_id=p$proposal_id,plausibility="uncertain",decision="unassigned",user_note=" "))$result$ok)
})
test_that("ANN-09 | upstream re-clustering invalidates pending proposals", {
  s<-fx_annotated(); cl<-s$cell_annotation$ranking$clusters[[1]]
  s<-fx_run(s,"propose_cell_identity",cluster=cl$cluster,candidate_id=cl$ranking$candidate_id[1])
  s<-fx_run(s,"cluster_umap",dims=12,resolution=.5,k=15); expect_length(s$cell_annotation$proposals,0)
})
test_that("ANN-10 | identity panel knowledge base has 52 identity and 8 state panels", {
  kb<-jsonlite::fromJSON("knowledge/cell_identity_panels.json",simplifyVector=FALSE)
  n<-lengths(kb[intersect(names(kb),c("identities","identity_panels","panels"))]); s<-lengths(kb[intersect(names(kb),c("states","state_panels"))])
  expect_equal(unname(n[1]),52); expect_equal(unname(s[1]),8)
})
