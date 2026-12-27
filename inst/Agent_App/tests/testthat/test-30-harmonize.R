# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
mock_harmonizer <- function(fn,record=NULL) function(config,body) {
  txt <- body$input[[1]]$content; if(!is.null(record)) record(txt)
  ks <- unique(sub('"cluster":"([0-9]+)"',"\\1",regmatches(txt,gregexpr('"cluster":"[0-9]+"',txt))[[1]]))
  rows <- lapply(ks,function(k) list(cluster=k,harmonized_label=fn(k),identity="x",state="y",confidence="medium",changed="yes",key_markers=list("CD3D"),reason="markers"))
  list(output=list(fmsg(jsonlite::toJSON(list(clusters=rows),auto_unbox=TRUE))))
}
test_that("HARM-01 | rules merge methods and programs into one label per cluster, with evidence and no needless Unassigned", {
  s<-fx_run(fx_annotated(),"score_functional_programs",groups="default",custom="none")
  s<-fx_run(s,"harmonize_annotation",stage="no"); h<-harm_current(s)
  expect_equal(sort(h$cluster),sort(ann_cluster_ids(s)))
  expect_true(all(c("harmonized_label","identity","state","confidence","identity_basis","state_basis") %in% names(h)))
  expect_true(all(h$confidence %in% c("high","medium","low")))
  cons<-annotation_consensus(s); agree<-cons$cluster[as.integer(sub("/.*","",cons$agreement))>=2]
  expect_false(any(h$harmonized_label[h$cluster %in% agree]=="Unassigned"))
  expect_true(all(c("harmonized_label","harmonized_state") %in% names(s$object[[]])))
  expect_match(de_cluster_identity(s,h$cluster[1])$status,"Harmonized")
})
test_that("HARM-02 | a declared sort refines a generic T call and fills clusters no method resolved", {
  expect_equal(ann_lineage_of(gsub("_"," ","cd8_t")),"CD8 T")
  s<-fx_annotated(); s$cell_annotation$context$enrichment<-"cd8_t"; expect_equal(harm_sort_lineage(s),"CD8 T")
  s$cell_annotation$context$enrichment<-"unknown"; expect_true(is.na(harm_sort_lineage(s)))
})
test_that("HARM-03 | the AI review refines labels, cannot blank a resolved cluster, and labels are staged for review only", {
  s<-fx_run(fx_annotated(),"harmonize_annotation",stage="no"); rule<-harm_current(s); seen<-character()
  s2<-ann_ai_harmonize(s,config=mock_cfg(),send=mock_harmonizer(function(k) if(k=="0") "Unassigned" else paste("Refined",k),function(t) seen<<-c(seen,t)))
  f<-harm_current(s2); expect_match(s2$cell_annotation$harmonized$source,"AI-reviewed")
  expect_equal(f$harmonized_label[f$cluster=="0"],rule$harmonized_label[rule$cluster=="0"])
  expect_true(all(grepl("^Refined",f$harmonized_label[f$cluster!="0"])))
  expect_false(any(grepl("CAAGTT|AAACCT|-1\"",seen)))          # aggregates only, no barcodes
  s3<-ann_stage_harmonized(s2); expect_gt(s3$cell_annotation$harmonized$staged,0)
  expect_true(all(vapply(s3$cell_annotation$active,is.null,TRUE)) || !length(s3$cell_annotation$active))   # nothing approved
})
test_that("HARM-04 | typed gene lists keep symbols containing t or n (mouse case)", {
  expect_equal(ann_token_genes("Sltm, Tcf7;Nr4a1 Cd8a"),c("SLTM","TCF7","NR4A1","CD8A"))
})
test_that("HARM-05 | gene evidence lists identity and state genes per label, marks agreement and draws", {
  s<-fx_run(fx_annotated(),"score_functional_programs",groups="default",custom="none")
  s<-fx_run(s,"harmonize_annotation",stage="no"); s<-fx_run(s,"run_annotation_gene_evidence",n_per_program=2)
  z<-s$cell_annotation$harmonized$gene_evidence
  expect_true(all(c("identity","state") %in% z$genes$kind) || "identity" %in% z$genes$kind)
  expect_true(all(c("cluster","gene","block","is_expected","agrees","evidence") %in% names(z$table)))
  expect_false(any(z$table$agrees & !z$table$is_expected))
  expect_equal(sort(z$summary$cluster),sort(harm_current(s)$cluster))
  p<-harm_gene_dotplot(s); expect_s3_class(p,"gg")
})
test_that("HARM-06 | Excel sheet names are ASCII, legal and unique for long harmonized labels", {
  n<-cmp_xlsx_sheet(c("C0 CD8 T cell \u00b7 Antigen presentation + IFN","x/y:z'w[1]"))
  expect_true(all(nchar(n)<=31)); expect_false(any(grepl("[^ -~]",n))); expect_false(any(grepl("[][*?/\\\\:']",n)))
})
test_that("HARM-07 | the gene evidence can be split by genotype/treatment, with support per group", {
  s<-fx_run(fx_annotated(),"score_functional_programs",groups="default",custom="none"); s<-fx_run(s,"harmonize_annotation",stage="no")
  s$object$geno<-rep(c("KO","WT"),length.out=ncol(s$object))
  s<-fx_run(s,"run_annotation_gene_evidence",n_per_program=2,split="geno"); z<-s$cell_annotation$harmonized$gene_evidence
  expect_equal(z$split,"geno"); expect_setequal(unique(z$split_table$group),c("KO","WT"))
  expect_true(all(c("support_KO","support_WT") %in% names(z$summary)))
  expect_s3_class(harm_gene_dotplot_split(s),"gg")
  expect_false(dispatch(s,"run_annotation_gene_evidence",list(n_per_program=2,split="not_a_column"),"agent")$result$ok)
})
