# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# DE: unfiltered per-cluster differential expression exported to Excel
use_app_dir()
de_state <- function() {
  if(is.null(.fx$de)) {s<-fx_annotated(); k<-s$cell_annotation$ranking$clusters[[1]]
    s<-fx_run(s,"propose_cell_identity",cluster=k$cluster,candidate_id=k$ranking$candidate_id[1]); p<-s$cell_annotation$proposals[[k$cluster]]
    s<-fx_run(s,"review_cell_identity",cluster=k$cluster,proposal_id=p$proposal_id,plausibility="expected",decision="approve",user_note="test")
    .fx$de<-list(s=s,de=de_all_genes(s),k=k$cluster)}
  .fx$de
}
test_that("DE-01 | every gene is tested in every cluster (no gene filter)", {
  x<-de_state(); expect_equal(nrow(x$de),nrow(x$s$object)*length(unique(x$s$object$seurat_clusters)))
})
test_that("DE-02 | no p-value or fold-change filter: non-significant and down-regulated genes are included", {
  x<-de_state(); expect_gt(max(x$de$p_val),0.5); expect_gt(sum(x$de$avg_log2FC<0),0)
})
test_that("DE-03 | the first column is the cluster and rows are sorted by fold change within each cluster", {
  x<-de_state(); expect_equal(names(x$de)[1],"cluster")
  for(k in unique(x$de$cluster)) expect_false(is.unsorted(-x$de$avg_log2FC[x$de$cluster==k]))
})
test_that("DE-04 | the approved cluster is labelled human-reviewed; others say they are not reviewed", {
  x<-de_state(); st<-unique(x$de[,c("cluster","annotation_status")])
  expect_equal(st$annotation_status[st$cluster==x$k],"Human-reviewed"); expect_true(all(st$annotation_status[st$cluster!=x$k]!="Human-reviewed"))
})
test_that("DE-05 | key upregulated markers of each cell type are flagged (e.g. NKG7 in the NK cluster)", {
  x<-de_state(); nk<-unique(x$de$cluster[x$de$cell_type=="NK cell"]); expect_length(nk,1)
  expect_match(x$de$cell_type_marker[x$de$cluster==nk & x$de$gene=="NKG7"],"marker \\(up\\)")
  expect_true(all(x$de$avg_log2FC[grepl("\\(up\\)",x$de$cell_type_marker)]>0))
})
test_that("DE-06 | the workbook has an all-clusters sheet, one sheet per cluster and an About sheet", {
  skip_if_not_installed("openxlsx"); x<-de_state(); f<-tempfile(fileext=".xlsx"); on.exit(unlink(f))
  write_de_xlsx(x$s,f,x$de); sh<-openxlsx::getSheetNames(f)
  expect_equal(sh[1],"All clusters"); expect_equal(tail(sh,1),"About"); expect_length(sh,length(unique(x$de$cluster))+2)
  expect_true(all(nchar(sh)<=31)); expect_equal(nrow(openxlsx::read.xlsx(f,1)),nrow(x$de))
  one<-openxlsx::read.xlsx(f,2); expect_true(all(one$cluster==one$cluster[1]))
})
test_that("DE-07 | sheet names are valid and unique even with special characters", {
  used<-"All clusters"; a<-de_sheet_name("1","T/NK: [mixed]*?",used); expect_false(grepl("[]\\[:*?/\\\\]",a,perl=TRUE)); b<-de_sheet_name("1","T/NK: [mixed]*?",c(used,a)); expect_false(identical(a,b))
})
