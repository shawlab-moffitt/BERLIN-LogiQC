# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# SFG: scFlowGate flow-style gating (Shaw Lab), human and mouse gate tables
use_app_dir()
test_that("SFG-01 | scFlowGate loads (installed or bundled) with human and mouse gate tables", {
  g<-sfg_fun("fg_load_gates"); expect_equal(length(unique(g(species="human")$cell_type)),89); m<-g(species="mouse")
  expect_equal(length(unique(m$cell_type)),84); expect_true(all(c("Ly6g","Siglech","Klrb1c") %in% unlist(strsplit(m$genes,";"))))
  expect_match(.sfg$source,"scFlowGate")
})
test_that("SFG-02 | human run gives one call per cell, a call per cluster with QC, and the T cluster gates as T cells", {
  z<-dispatch(fx_annotated(),"run_scflowgate",list(),"agent"); expect_true(z$result$ok); s<-z$state
  r<-s$reference$runs[[grep("^scflowgate_human",names(s$reference$runs),value=TRUE)[1]]]; expect_equal(nrow(r$predictions),ncol(s$object))
  q<-r$provenance$cluster_qc; expect_true(all(q$qc_status %in% c("PASS","NOTE","REVIEW"))); expect_equal(nrow(q),length(ann_cluster_ids(s)))
  maj<-majority(as.character(s$object$seurat_clusters),fx_truth(s)); k<-names(maj)[maj=="T"]
  expect_true(all(grepl("T cell|CD[48]|Treg|Th[0-9]|MAIT|T \\(|NKT",q$cluster_call[q$cluster %in% k])))
  expect_identical(get_counts(s),get_counts(fx_annotated()))
})
test_that("SFG-03 | mouse data use the mouse table", {
  s<-fx_mouse_annotated(); z<-dispatch(s,"run_scflowgate",list(context="all"),"agent"); expect_true(z$result$ok)
  r<-z$state$reference$runs[["scflowgate_mouse_all"]]; expect_equal(r$provenance$species,"mouse")
  lab<-unique(na.omit(r$predictions$label)); expect_true(all(lab %in% c(sfg_fun("fg_load_gates")(species="mouse")$cell_type)))
})
test_that("SFG-04 | species other than human or mouse is refused", {
  s<-fx_annotated(); s$cell_annotation$context$organism<-"other"
  expect_false(dispatch(s,"run_scflowgate",list(),"agent")$result$ok)
})
test_that("SFG-05 | restricting to the sort needs a declared sort and tests fewer cell types", {
  expect_false(dispatch(fx_annotated(),"run_scflowgate",list(restrict_to_sort="yes"),"agent")$result$ok)
  s<-ann_configure(fx_clustered(),"human","tumor","cd8_t","CD8+ sorted (fixture)")
  a<-dispatch(s,"run_scflowgate",list(context="all",restrict_to_sort="yes"),"agent"); expect_true(a$result$ok)
  p<-a$state$reference$runs[["scflowgate_human_all_sorted"]]$provenance; expect_lt(p$cell_types_tested,89)
  expect_true(all(ann_label_in_sort(unique(na.omit(a$state$reference$runs[["scflowgate_human_all_sorted"]]$predictions$label)),ann_context(s)) %in% TRUE))
})
test_that("SFG-06 | sort check reads scFlowGate names: gamma-delta and myeloid are outside a CD8 sort, unresolved is not judged", {
  ctx<-list(enrichment="cd8_t")
  expect_false(any(ann_label_in_sort(c("\u03b3\u03b4 T cell","Monocytic MDSC (M-MDSC)","Regulatory T cell (Treg)"),ctx)))
  expect_true(all(ann_label_in_sort(c("Effector-like exhausted CD8 T cell (CX3CR1+ TIM-3+)","Progenitor-exhausted CD8 T cell (TPEX)","CD8 tissue-resident memory T cell (TRM)"),ctx)))
  expect_true(all(is.na(ann_label_in_sort(c("Immune (unresolved)","T cell (unresolved)"),ctx))))
})
test_that("SFG-07 | the summary for the agent is aggregate only and passes the data guard", {
  s<-dispatch(fx_annotated(),"run_scflowgate",list(),"agent")$state; z<-dispatch(s,"get_scflowgate_summary",list(),"agent")
  expect_true(z$result$ok); expect_length(model_guard_check(z$result$data,s),0)
  expect_false(any(vapply(head(colnames(s$object),30),function(b) grepl(b,json(z$result$data),fixed=TRUE),TRUE)))
})
test_that("SFG-08 | the Reference tab runs scFlowGate and shows the cluster table", {
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{
    s(fx_annotated()); session$flushReact(); session$setInputs(sfg_context="auto",sfg_restrict=FALSE); session$setInputs(sfg_run=1)
    expect_false(is.null(scflowgate_summary(s())$run_id)); expect_match(output$sfg_clusters,"qc_status",fixed=TRUE)
  })
})
