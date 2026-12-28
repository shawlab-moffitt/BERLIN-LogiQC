# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Using the existing analysis in an uploaded Seurat object: embeddings, clusters, annotations, quick QC by group.
imp_fixture <- function() {
  s <- fx_clustered(); x <- s$object
  x$celltype <- paste0("Type_",as.character(x$seurat_clusters)); x$harmonized_label <- x$celltype; x$sample <- rep(c("S1","S2"),length.out=ncol(x))
  e <- SeuratObject::Embeddings(x,"umap"); colnames(e) <- c("UMAPh_1","UMAPh_2"); x[["umap.harmony"]] <- SeuratObject::CreateDimReducObject(embeddings=e,key="UMAPh_",assay="RNA")
  p <- SeuratObject::Embeddings(x,"pca"); colnames(p) <- paste0("harmony_",seq_len(ncol(p))); x[["harmony"]] <- SeuratObject::CreateDimReducObject(embeddings=p,key="harmony_",assay="RNA")
  x
}
test_that("IMP-01 scan finds embeddings, cluster and annotation columns", {
  sc <- imp_scan(imp_fixture())
  expect_true(all(c("pca","umap","harmony","umap.harmony") %in% names(sc$reductions))); expect_equal(sc$umap,"umap"); expect_equal(sc$space,"harmony")
  expect_equal(sc$cluster_col,"seurat_clusters"); expect_true(all(c("celltype","harmonized_label") %in% sc$annotation_cols)); expect_true(sc$has_data)
})
test_that("IMP-02 import gives a clustered session with the object's embeddings, clusters and labels", {
  x <- imp_fixture(); s <- import_existing(new_state(),x,"celltype",c("harmonized_label","celltype"),umap="umap.harmony",space="harmony",levels="0.5,1.0")
  expect_equal(s$stage,"clustered"); expect_true(all(c("umap","integrated","harmony","pca") %in% names(s$object@reductions)))
  expect_equal(unname(SeuratObject::Embeddings(s$object,"umap")[,1]),unname(SeuratObject::Embeddings(x,"umap.harmony")[colnames(s$object),1]))
  expect_equal(as.character(s$object$seurat_clusters),as.character(x$celltype[colnames(s$object)]))
  expect_true("imported_harmonized_label" %in% names(s$object[[]])); expect_equal(s$imported$annotation_cols,c("imported_harmonized_label","celltype"))
  expect_equal(s$clustering$active,"imported"); expect_equal(s$clustering$levels,c(0.5,1.0)); expect_true(all(c("cluster_res_0.5","cluster_res_1.0") %in% names(s$object[[]])))
  expect_true(s$imported$reused_normalized); expect_false(is.null(s$imported$qc))
  # downstream tools run without re-clustering
  z <- dispatch(s,"find_markers",list(),"test"); expect_true(isTRUE(z$result$ok))
  expect_match(paste(unlist(methods_text(s)$sections),collapse=" "),"previously processed Seurat object")
  expect_true(any(vapply(flow_steps(s),function(z) identical(z$title,"Imported existing analysis"),TRUE)))
  expect_match(aggregate_context(s)$imported$note,"not rerun")
  expect_error(import_existing(new_state(),x,"nope"),"cluster column")
})
test_that("IMP-03 quick QC by group flags low-quality, mito-rich and sample-specific groups", {
  s <- import_existing(new_state(),imp_fixture(),"celltype","celltype",levels="")
  obj <- s$object; g <- as.character(obj$celltype); lv <- unique(g); bad <- lv[1]
  obj$percent.mt <- ifelse(g==bad,40,stats::runif(ncol(obj),1,4)); obj$sample <- ifelse(g==lv[2],"S1",obj$sample); s$object <- obj
  r <- qc_by_group(s,"celltype",sample_col="sample")
  expect_equal(nrow(r$table),length(lv)); expect_match(r$table$flags[r$table$group==bad],"high mitochondrial")
  if(sum(g==lv[2])>=20) expect_match(r$table$flags[r$table$group==lv[2]],"sample-specific")
  expect_true(bad %in% r$flagged); expect_true(any(grepl("prompts for review",r$notes)))
  expect_s3_class(qc_group_plot(s,r),"ggplot"); expect_s3_class(qc_group_umap(s,r),"ggplot")
  z <- dispatch(s,"quick_qc_by_group",list(group_col="celltype"),"agent"); expect_true(isTRUE(z$result$ok))
  expect_false(grepl(colnames(s$object)[1],json(z$result),fixed=TRUE))
})

test_that("IMP-20 a file on this computer is opened in place, with clear errors for bad paths", {
  f <- tempfile(fileext=".rds"); saveRDS(list(a=1),f)
  z <- local_file_spec(paste0(' "',f,'" ')); expect_equal(z$datapath,normalizePath(f)); expect_equal(z$name,basename(f)); expect_true(z$local)
  expect_error(local_file_spec(""),"full path"); expect_error(local_file_spec(file.path(tempdir(),"nope.rds")),"not found")
  expect_error(local_file_spec(tempdir()),"folder"); g <- tempfile(fileext=".pdf"); writeLines("x",g); expect_error(local_file_spec(g),"Unsupported")
  expect_equal(format_bytes(3.56*1024^3),"3.6 GB"); expect_equal(format_bytes(512),"512.0 B")
  expect_equal(getOption("shiny.maxRequestSize",0) >= 0,TRUE)
})

test_that("IMP-21 a fresh analysis removes earlier clustering, embedding, integration and annotation columns but keeps design columns", {
  m <- data.frame(orig.ident="a",sample="s1",condition="KO",Treatment="t",genotype="g",donor="d",sex="F",old.ident="x",
    seurat_clusters=1,SCT_snn_res.0.5=1,integrated_snn_res.1=1,renamed_cluster="c",leiden=1,UMAP_1=0,UMAP_2=0,tSNE_1=0,PC_1=0,harmony_1=0,
    cluster_label="T",harmonized_label_res_0.5="T",celltype="T",condition_Annotation="KO_T",ImmGen.main="T",predicted.celltype="T",
    Exhaustion_UCell=0,prog_x=0,pANN_0.25_0.09_47=0,DF.classifications_x="S",Phase="G1",S.Score=0,check.names=FALSE)
  r <- prev_analysis_cols(m)
  expect_setequal(setdiff(names(m),r),c("orig.ident","sample","condition","Treatment","genotype","donor","sex","old.ident"))
  g <- prev_analysis_groups(r); expect_true(all(c("clustering","embedding","annotation") %in% names(g)))
  expect_length(prev_analysis_cols(NULL),0)
})
