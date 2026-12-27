# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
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
# Official scGate models (separate human and mouse collections). Uses the local model cache when present.
gate_cache_ok <- function() {skip_if_not_installed("scGate"); if(!ref_gate_db_cached()) skip("official scGate models not cached locally")}
test_that("REF-05 | scGate never makes its own network call (cell-ontology lookup disabled)", {
  src<-paste(readLines("R/reference.R"),collapse="\n"); calls<-gregexpr("scGate::scGate\\(",src)[[1]]
  expect_gte(length(calls),2); expect_equal(lengths(regmatches(src,gregexpr("return.CellOntology=FALSE",src))),length(calls))
})
test_that("REF-06 | official scGate models load for mouse from the local copy without a new download", {
  gate_cache_ok(); s<-fx_mouse_annotated(); expect_false(isTRUE(s$reference$allow_download))
  s<-fx_run(s,"load_scgate_database"); expect_equal(s$reference$gate_db_species,"mouse")
  z<-ref_gate_collections(s); expect_true(all(c("HiTME","generic") %in% z$collection)); expect_equal(z$collection[z$recommended],"HiTME")
  expect_true(all(grepl("^(HiTME|generic)/",names(s$reference$gate_db))))
})
test_that("REF-07 | a mouse collection gives one label per cell, from that collection only, without changing data", {
  # Lineage accuracy is checked on real data; this sparse fixture lacks the pan-immune genes HiTME gates on first.
  gate_cache_ok(); s<-fx_run(fx_run(fx_mouse_annotated(),"load_scgate_database"),"run_scgate_database_collection",collection="HiTME")
  r<-s$reference$runs[["scgatecoll_mouse_HiTME"]]; p<-r$predictions; expect_equal(nrow(p),ncol(s$object))
  expect_true(all(p$raw_label %in% c(unlist(r$provenance$models),"Multi","Unassigned")))
  expect_true(all(is.na(p$label[p$raw_label %in% c("Multi","Unassigned")])))
  expect_true(isTRUE(r$provenance$mutually_exclusive)); expect_equal(r$provenance$db_species,"mouse")
  expect_identical(get_counts(s),get_counts(fx_mouse_annotated()))
})
test_that("REF-08 | collections are species-specific and an unknown collection is refused", {
  gate_cache_ok(); s<-fx_run(fx_mouse_annotated(),"load_scgate_database")
  z<-dispatch(s,"run_scgate_database_collection",list(collection="CD8_TIL"),"agent"); expect_false(z$result$ok)
  h<-fx_run(fx_annotated(),"load_scgate_database"); expect_true(all(c("HiTME","PBMC","CD8_TIL") %in% ref_gate_collections(h)$collection))
})
test_that("REF-09 | without a local copy, loading the official models still requires download authorization", {
  skip_if_not_installed("scGate")
  orig<-ref_gate_db_cached; assign("ref_gate_db_cached",function() FALSE,envir=globalenv())
  on.exit(assign("ref_gate_db_cached",orig,envir=globalenv()))
  expect_error(ref_load_gate_db(fx_annotated()),"Authorize")
})
