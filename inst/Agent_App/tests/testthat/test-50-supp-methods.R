# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Supplementary methods workbook (gene lists used in the analysis).
test_that("SUP-01 gene sets from each analysis that was run, with measured genes", {
  s <- fx_clustered(); u <- rownames(s$object)
  gs <- supp_gene_sets(s); expect_true(all(c("analysis","gene_set","n_listed","n_measured","genes_measured","genes_listed") %in% names(gs)))
  expect_true("Quality control" %in% gs$analysis)
  s$feature <- list(genes=u[1:3]); s$report_figs <- list(list(uid="F001",id="ug_plot",title="Genes",settings="genes: A1, B2; style: plain"))
  s$programs <- list(genes=list(prog_X=u[4:6]),labels=c(prog_X="My program"),method="UCell")
  s$ucell <- list(table=data.frame(column="UCell_Mine",gene_set="Mine",genes_used=2,method="UCell"),genes=list(UCell_Mine=u[7:8]),listed=list(UCell_Mine=c(u[7:8],"NOT_A_GENE")))
  gs <- supp_gene_sets(s)
  r <- gs[gs$gene_set=="Mine",]; expect_equal(r$n_listed,3); expect_equal(r$n_measured,2)
  expect_equal(gs$genes_measured[gs$analysis=="Genes on UMAP (Expression plots)"],paste(u[1:3],collapse=", "))
  expect_true(any(grepl("^Figure F001",gs$gene_set))); expect_equal(gs$n_listed[grepl("^Figure F001",gs$gene_set)],2)
  expect_equal(gs$gene_set[grepl("Functional programs",gs$analysis)],"My program")
  m <- supp_members(gs); expect_true(all(c("gene","measured") %in% names(m))); expect_false(m$measured[m$gene=="NOT_A_GENE"])
})
test_that("SUP-02 workbook sheets; old UCell results without genes are flagged", {
  s <- fx_clustered(); s$ucell <- list(table=data.frame(column="UCell_Old",gene_set="Old custom",genes_used=5,method="UCell"))
  f <- tempfile(fileext=".xlsx"); write_supp_methods_xlsx(s,f); sh <- openxlsx::getSheetNames(f)
  expect_true(all(c("README","Gene_sets","Gene_set_members","Parameters") %in% sh))
  gs <- openxlsx::read.xlsx(f,"Gene_sets"); expect_match(gs$note[gs$gene_set=="Old custom"],"not recorded")
  rd <- openxlsx::read.xlsx(f,"README"); expect_true(any(grepl("no expression values",rd$Value)))
})
test_that("SUP-03 UCell scoring records listed and measured genes", {
  s <- fx_clustered(); u <- rownames(s$object)
  s2 <- ucell_score(s,custom=paste0("Mine: ",paste(c(u[1:4],"NOT_A_GENE"),collapse=", ")))
  col <- s2$ucell$table$column[1]; expect_setequal(s2$ucell$genes[[col]],u[1:4]); expect_true("NOT_A_GENE" %in% s2$ucell$listed[[col]])
})
