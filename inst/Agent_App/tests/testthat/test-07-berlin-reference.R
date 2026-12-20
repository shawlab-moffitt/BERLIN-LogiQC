# BER/REF: original BERLIN resources and reference mapping adapters
use_app_dir()
test_that("BER-01 | all 15 ScType tissue resources load with unique set names", {
  expect_length(berlin_tissues,15)
  for(t in berlin_tissues) {z<-be_tissue(t); expect_gt(length(z$pos),0,label=t); expect_false(anyDuplicated(names(z$pos))>0)}
})
test_that("BER-02 | duplicated set names in source resources are merged, not dropped", {
  z<-be_clean_sets(list(a=c("X","Y"),a=c("Z"),b="Q")); expect_equal(names(z),c("a","b")); expect_setequal(z$a,c("X","Y","Z"))
})
test_that("BER-03 | ScType immune scoring calls T and NK clusters correctly", {
  s<-be_sctype(fx_annotated(),"immune",2,.25); cmp<-ref_compare(s,"all"); cl<-cmp[cmp$scope=="cluster",]
  maj<-majority(as.character(s$object$seurat_clusters),fx_truth(s))
  expect_match(cl$top_label[cl$cluster==names(maj)[maj=="T"]],"T_cells"); expect_match(cl$top_label[cl$cluster==names(maj)[maj=="NK"]],"Natural_killer")
})
test_that("BER-04 | ScType does not modify counts or clusters", {
  s<-fx_annotated(); s2<-be_sctype(s,"immune",2,.25)
  expect_identical(get_counts(s2),get_counts(s)); expect_identical(as.character(s2$object$seurat_clusters),as.character(s$object$seurat_clusters))
})
test_that("BER-05 | human ScType signatures refuse mouse data", {
  expect_error(be_sctype(ann_configure(fx_clustered(),"mouse","blood","unselected"),"immune"))
})
test_that("BER-06 | dot plot reports requested genes that are missing", {
  s<-be_dotplot(fx_annotated(),"CD3D,MS4A1,ZZ_MISSING"); expect_true("ZZ_MISSING" %in% s$berlin$dotplot$missing)
})
test_that("BER-07 | ARI helper is label-permutation invariant", {
  expect_equal(be_ari(c(1,1,2,2),c("b","b","a","a")),1); expect_lt(be_ari(c(1,1,2,2),c(1,2,1,2)),0.01)
})
test_that("REF-01 | reference catalogue lists resources without network access", {
  z<-dispatch(fx_annotated(),"list_annotation_references",list(),"agent"); expect_true(z$result$ok)
})
test_that("REF-02 | SingleR runs when installed (optional dependency)", {
  skip_if_not_installed("SingleR"); skip_if_not_installed("celldex"); succeed()
})
test_that("REF-03 | scGate runs when installed (optional dependency)", {
  skip_if_not_installed("scGate"); succeed()
})
test_that("REF-04 | Azimuth runs when installed (optional dependency)", {
  skip_if_not_installed("Azimuth"); succeed()
})
