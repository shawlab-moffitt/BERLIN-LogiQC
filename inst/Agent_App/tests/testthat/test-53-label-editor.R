# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Cluster label editor: every cluster on one page, researcher-only save, single-gene check.
use_app_dir()
test_that("LABEL-01 editor table lists every cluster with current label and status", {
  s <- fx_clustered(); tab <- le_table(s)
  expect_setequal(tab$cluster, unique(as.character(s$object$seurat_clusters)))
  expect_true(all(c("cluster","n_cells","current_label","harmonized","scflowgate","status","saved") %in% names(tab)))
  expect_equal(sum(tab$n_cells), ncol(s$object)); expect_false(any(tab$saved))
})
test_that("LABEL-02 saving writes cluster_label for edited clusters and logs history", {
  s <- fx_clustered(); k <- sort(unique(as.character(s$object$seurat_clusters)))[1:2]
  r <- dispatch(s,"set_cluster_labels",list(edits=paste0(k[1]," = B cell\n",k[2]," = Fibroblast"),note="Ptprc check"),"manual")
  s2 <- r$state; cl <- as.character(s2$object$seurat_clusters)
  expect_true(all(s2$object$cluster_label[cl==k[1]]=="B cell")); expect_true(all(s2$object$cluster_label[cl==k[2]]=="Fibroblast"))
  rv <- s2$cell_annotation$reviews; expect_equal(length(rv),2L)
  expect_equal(rv[[1]]$decision,"manual_edit"); expect_equal(rv[[1]]$user_note,"Ptprc check")
  expect_equal(le_table(s2)$status[match(k[1],le_table(s2)$cluster)],"Edited by researcher")
  expect_equal(de_cluster_identity(s2,k[1])$cell_type,"B cell")
})
test_that("LABEL-03 the agent cannot call set_cluster_labels", {
  s <- fx_clustered(); k <- as.character(s$object$seurat_clusters)[1]
  expect_false(registry[["set_cluster_labels"]]$agent_allowed)
  expect_false("set_cluster_labels" %in% vapply(tool_schemas(),function(x) x$name %||% x$`function`$name,""))
  r <- dispatch(s,"set_cluster_labels",list(edits=paste(k,"= T cell")),"agent")
  expect_null(r$state$annotation[[k]]); expect_false("cluster_label" %in% names(r$state$object[[]]))
  expect_match(paste(unlist(r$result),collapse=" "),"human|approval",ignore.case=TRUE)
})
test_that("LABEL-04 bad edits are refused", {
  s <- fx_clustered(); k <- as.character(s$object$seurat_clusters)[1]
  expect_error(set_cluster_labels(s,"nonsense"),"cluster = label")
  expect_error(set_cluster_labels(s,"999 = X"),"Unknown")
  expect_error(set_cluster_labels(s,paste(k,"=  ")),"empty")
  expect_error(set_cluster_labels(s,paste0(k," = A\n",k," = B")),"repeated")
  s2 <- set_cluster_labels(s,paste(k,"= A")); expect_error(set_cluster_labels(s2,paste(k,"= A")),"No label changed")
})
test_that("LABEL-05 gene lookup is case-insensitive and violin uses the saved labels", {
  s <- fx_clustered(); g <- rownames(s$object)[1]
  expect_equal(le_find_gene(s,tolower(g)),g); expect_true(is.na(le_find_gene(s,"NOT_A_GENE_XYZ")))
  k <- sort(unique(as.character(s$object$seurat_clusters)))[1]; s2 <- set_cluster_labels(s,paste(k,"= Stromal test"))
  p <- expr_violin(s2,expr_genes(s2)[1],style="dots",labels=TRUE)
  expect_true(inherits(p,"ggplot") || inherits(p,"patchwork"))
  expect_true(any(grepl("Stromal test",levels(expr_cluster_factor(s2,TRUE)))))
})
test_that("LABEL-06 labels go to a named per-cell column; suggestion is editable and existing data columns are protected", {
  s <- fx_clustered(); sug <- le_suggest_column(s)
  expect_match(sug,"^cell_type_res"); expect_false(sug %in% names(s$object[[]]))
  ks <- sort(unique(as.character(s$object$seurat_clusters))); k <- ks[1]
  s2 <- dispatch(s,"set_cluster_labels",list(edits=paste(k,"= B cell"),column="my_celltypes"),"manual")$state
  cl <- as.character(s2$object$seurat_clusters); v <- s2$object$my_celltypes
  expect_length(v,ncol(s2$object)); expect_true(all(v[cl==k]=="B cell")); expect_true(all(nzchar(v)))
  expect_true(all(s2$object$cluster_label[cl==k]=="B cell")); expect_equal(le_suggest_column(s2),"my_celltypes")
  expect_match(fp_col_desc(s2,"my_celltypes"),"researcher labels")
  # rewriting the editor's own column is allowed; data columns are not
  s3 <- set_cluster_labels(s2,paste(ks[2],"= T cell"),column="my_celltypes"); expect_true(all(s3$object$my_celltypes[cl==ks[2]]=="T cell"))
  expect_error(set_cluster_labels(s2,paste(k,"= X"),column="seurat_clusters"),"already used")
  expect_error(set_cluster_labels(s2,paste(k,"= X"),column="1bad name"),"letters")
  # no label change, but a new column: writes the current labels to it
  s4 <- set_cluster_labels(s2,"",column="snapshot_v2"); expect_identical(s4$object$snapshot_v2,s4$object$my_celltypes)
  expect_error(set_cluster_labels(s4,"",column="snapshot_v2"),"No label changed")
})
