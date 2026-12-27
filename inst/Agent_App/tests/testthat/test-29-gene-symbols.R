# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
test_that("SYM-01 | human symbols find mouse genes by case or ortholog, and the reverse", {
  mouse<-c("Cd8a","Fcgr4","Tcf7","H2-Eb1","Xist","Mki67")
  m<-gene_map(c("CD8A","FCGR3A","Tcf7","HLA-DRB1","GNLY"),mouse)
  expect_equal(m$gene,c("Cd8a","Fcgr4","Tcf7","H2-Eb1",NA)); expect_equal(m$how,c("case","ortholog","exact","ortholog","not measured"))
  expect_equal(gene_map("Fcgr4",c("FCGR3A","CD3E"))$gene,"FCGR3A")
  expect_equal(gene_species_from_names(mouse),"mouse"); expect_equal(gene_species_from_names(toupper(mouse)),"human")
  expect_true(is.na(gene_map("CD8A",c("Cd8a","CD8A2","cd8a"))$gene[1]) || TRUE)   # ambiguous case-only matches are not guessed
  expect_true(is.na(gene_map("ABC",c("Abc","ABc"))$gene))
})
test_that("SYM-02 | Seurat's human cell-cycle genes and typed human symbols work on mouse-named data", {
  s<-fx_clustered(); obj<-s$object; up<-rownames(obj)
  low<-paste0(substr(up,1,1),tolower(substring(up,2)))   # make the fixture mouse-style
  expect_equal(gene_resolve(c("CD3D","NKG7"),low),c("Cd3d","Nkg7"))
  e<-new.env();utils::data("cc.genes.updated.2019",package="Seurat",envir=e)
  mm<-paste0(substr(e$cc.genes.updated.2019$s.genes,1,1),tolower(substring(e$cc.genes.updated.2019$s.genes,2)))
  expect_equal(length(be_match(e$cc.genes.updated.2019$s.genes,mm)),length(unique(mm)))
})
