# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Every cluster figure names its metadata column; every UMAP / PCA names its embedding.
use_app_dir()
fp_cap <- function(p) if(inherits(p,"patchwork")) p$patches$annotation$caption else p$labels$caption

test_that("PROV-01 captions name the embedding and the cluster column", {
  s <- fx_clustered(); x <- fp_caption(s,group="seurat_clusters",reduction="umap")
  expect_match(x,"Embedding: umap \\(RunUMAP on pca"); expect_match(x,"Colour: seurat_clusters \\(resolution")
  expect_match(fp_caption(s,reduction="pca"),"Embedding: pca \\(principal components")
  expect_match(fp_col_desc(s,"cluster_label"),"^cluster_label"); expect_null(fp_caption(s))
})
test_that("PROV-02 UMAP, PCA and violin figures carry the caption", {
  s <- fx_clustered()
  expect_match(fp_cap(umap_plot(s)),"Embedding: umap.*seurat_clusters")
  expect_match(fp_cap(pca_plot(s)),"Embedding: pca")
  g <- expr_genes(s)[1]; v <- expr_violin(s,g)
  expect_match(fp_cap(v),"Groups \\(x axis\\): seurat_clusters")
  expect_match(fp_cap(composition_plot(s,names(s$object[[]])[1])),"seurat_clusters")
})
test_that("PROV-03 wrapped figure functions keep their arguments and are wrapped once", {
  for(nm in names(fp_captioners)) if(exists(nm,mode="function")) {
    f <- get(nm); expect_true(isTRUE(attr(f,"fp_wrapped")),info=nm); expect_identical(names(formals(f))[1],"s",info=nm)}
  before <- get("cl_umap_grid"); fp_wrap_all(); expect_identical(get("cl_umap_grid"),before)
})
test_that("PROV-04 a failing caption never stops the figure", {
  p <- ggplot2::ggplot(data.frame(x=1,y=1),ggplot2::aes(x,y))+ggplot2::geom_point()
  w <- fp_make_wrapper(function(s) p,function(s) stop("boom")); expect_s3_class(w(list()),"ggplot")
  expect_identical(fp_add(p,NULL),p); expect_match(fp_add(p,"Embedding: umap")$labels$caption,"umap")
})
