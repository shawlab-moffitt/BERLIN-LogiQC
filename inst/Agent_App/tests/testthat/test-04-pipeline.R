# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# PIPE: normalization, PCA, clustering, markers - including accuracy on known simulated truth
use_app_dir()
test_that("PIPE-01 | normalization keeps raw counts intact in the counts layer", {
  s<-fx_filtered(); s2<-fx_run(s,"normalize",nfeatures=200); expect_identical(get_counts(s2),get_counts(s)); expect_equal(s2$stage,"normalized")
})
test_that("PIPE-02 | PCA produces the requested number of components", {
  s<-fx_run(fx_run(fx_filtered(),"normalize",nfeatures=200),"pca",npcs=15)
  expect_equal(ncol(Seurat::Embeddings(s$object,"pca")),15)
})
test_that("PIPE-03 | clustering recovers the 4 simulated populations (ARI = 1)", {
  s<-fx_clustered(); cl<-as.character(s$object$seurat_clusters)
  expect_equal(length(unique(cl)),4); expect_equal(be_ari(cl,fx_truth(s)),1)
})
test_that("PIPE-04 | clustering is reproducible with the fixed seed", {
  s<-fx_run(fx_run(fx_filtered(),"normalize",nfeatures=200),"pca",npcs=15)
  a<-fx_run(s,"cluster_umap",dims=12,resolution=.5,k=15); b<-fx_run(s,"cluster_umap",dims=12,resolution=.5,k=15)
  expect_identical(as.character(a$object$seurat_clusters),as.character(b$object$seurat_clusters))
})
test_that("PIPE-05 | top markers of each cluster include its simulated program genes", {
  s<-fx_clustered(); maj<-majority(as.character(s$object$seurat_clusters),fx_truth(s))
  prog<-list(T=c("CD3D","CD3E","TRAC","IL7R"),NK=c("NKG7","GNLY","PRF1","GZMB"),B=c("MS4A1","CD79A","CD19","CD74"),Mono=c("LYZ","S100A8","S100A9","CD14"))
  for(k in names(maj)) {m<-s$markers; g<-head(m$gene[m$cluster==k][order(-m$avg_log2FC[m$cluster==k])],20)
    expect_true(any(prog[[maj[[k]]]] %in% g),info=paste("cluster",k))}
})
test_that("PIPE-06 | re-clustering clears markers and downstream evidence", {
  s<-fx_run(fx_clustered(),"cluster_umap",dims=10,resolution=.3,k=15); expect_null(s$markers); expect_null(s$connectivity)
})
test_that("PIPE-07 | inspect_gene summarizes an existing gene and fails cleanly for a missing one", {
  s<-fx_run(fx_clustered(),"inspect_gene",gene="NKG7"); expect_false(is.null(s$feature))
  expect_false(dispatch(fx_clustered(),"inspect_gene",list(gene="NOT_A_GENE"))$result$ok)
})
test_that("PIPE-08 | resolution sensitivity reports ARI and cluster counts per resolution", {
  s<-be_resolution(fx_clustered(),"0.2,0.5,1"); expect_equal(nrow(s$berlin$resolutions$table),3)
})
test_that("PIPE-09 | ligand-receptor screen recovers the planted CCL5-CCR5 and CXCL10-CXCR3 links", {
  s<-fx_run(fx_clustered(),"screen_connectivity",min_pct=.1,top_n=50); top<-head(s$connectivity$table,3)
  pairs<-paste(top$ligand,top$receptor); expect_true(all(c("CCL5 CCR5","CXCL10 CXCR3") %in% pairs))
})
test_that("PIPE-10 | post-cluster QC review returns per-cluster and correlation tables", {
  s<-fx_run(fx_clustered(),"review_cluster_qc",detail=1); expect_gte(nrow(s$qc_post$clusters),2); expect_gt(nrow(s$qc_post$correlations),0)
})
