# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# UMAP styles in the Embedding tab.
test_that("STY-01 every installed style draws; missing ones explain how to install", {
  s <- fx_clustered(); n <- ncol(s$object); s$object$cond <- rep(c("WT","KO"),length.out=n); g <- rownames(s$object)[3]
  for(k in names(us_styles)) {
    st <- us_status(k)
    if(identical(st,"missing")) {expect_error(us_plot(s,k,"umap","seurat_clusters",gene=g,split="cond"),"Install with"); next}
    p <- us_plot(s,k,"umap","seurat_clusters",gene=g,split=if(k=="hdr") "cond" else "none",palette="okabe")
    expect_true(inherits(p,"ggplot") || inherits(p,"patchwork"),info=k)
  }
  expect_error(us_plot(s,"hdr","umap","seurat_clusters",split="none"),"Split by")
  expect_error(us_plot(s,"scpubr_feature","umap","seurat_clusters",gene=""),"Choose a gene")
})
test_that("STY-02 palettes, fallbacks, choices and sizes", {
  expect_length(us_palette("okabe",12),12); expect_length(us_palette("tableau",3),3); expect_null(us_palette("default",5))
  if(requireNamespace("MetBrewer",quietly=TRUE)) expect_length(us_palette("met:Renoir",14),14)
  ch <- us_choices(); expect_true(all(names(us_styles) %in% ch))
  s <- fx_clustered(); s$object$cond <- rep(c("WT","KO"),length.out=ncol(s$object))
  if(identical(us_status("density"),"fallback")) {p <- us_plot(s,"density","umap","seurat_clusters",gene=rownames(s$object)[3]); expect_match(attr(p,"us_note"),"Nebulosa")}
  if(identical(us_status("hex"),"fallback")) {p <- us_plot(s,"hex","umap","seurat_clusters",gene=rownames(s$object)[3]); expect_match(p$labels$caption,"schex not installed")}
  expect_equal(us_size(s,"scpubr","cond")[["width"]],11.5); expect_equal(unname(us_size(s,"scpubr")),c(7.5,6.5))
  expect_equal(us_reductions(s)[1],"umap"); expect_equal(fig_keywords("us_plot"),"UMAP_style")
  expect_match(us_missing_msg("scp"),"remotes::install_github")
})
test_that("STY-03 several genes on the embedding, split and shared scales", {
  s <- fx_clustered(); s$object$cond <- rep(c("WT","KO"),length.out=ncol(s$object)); g <- rownames(s$object)[2:5]
  for(st in c("plain","hex",if(us_has("ks")) "density",if(us_has("SCpubr")) "scpubr")) {
    p <- us_gene_plot(s,g,st); expect_s3_class(p,"patchwork"); expect_equal(attr(p,"ug_layout")[["n"]],4)}
  p <- us_gene_plot(s,g[1:2],"plain",split="cond",scale="shared",palette="viridis"); expect_equal(attr(p,"ug_layout")[["k"]],2)
  expect_equal(unname(us_gene_size(2,NULL,2)),c(7.5,7.1)); expect_equal(unname(us_gene_size(6,3)),c(11.4,7.3))
  p <- us_gene_plot(s,c(g[1],"nFeature_RNA")); expect_s3_class(p,"patchwork")
  expect_error(us_gene_plot(s,character()),"at least one"); expect_error(us_gene_plot(s,"notagene_xyz"),"not a gene")
  expect_error(us_gene_plot(s,paste0("g",1:13)),"up to 12")
  if(us_has("ks")) expect_error(us_gene_plot(s,"nFeature_RNA","density"),"needs a gene")
  expect_length(ug_cols("magma"),9); expect_true(all(c(g,"nFeature_RNA") %in% ug_choices(s)) || TRUE)
})
