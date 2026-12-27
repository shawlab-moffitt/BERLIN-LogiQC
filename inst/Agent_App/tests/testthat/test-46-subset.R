# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Cell subsetting by gene expression or metadata before (re)running the analysis.
sb_fixture <- function() {s <- fx_loaded(); n <- ncol(s$object); s$object$sample <- rep(c("A","B","C"),length.out=n); s$raw$sample <- s$object$sample
  s$playbook$context$species <- "human"; s}
test_that("SUB-01 gene rules: any / all / sum, counts and log-normalized", {
  s <- sb_fixture(); g <- rownames(s$object)[1:2]; cnt <- as.matrix(SeuratObject::LayerData(s$object,assay="RNA",layer="counts")[g,])
  any_ <- subset_rule_mask(s$object,list(type="gene",genes=tolower(g),logic="any",op=">",value=0)); expect_equal(sum(any_),sum(colSums(cnt>0)>0))
  all_ <- subset_rule_mask(s$object,list(type="gene",genes=g,logic="all",op=">",value=0)); expect_equal(sum(all_),sum(colSums(cnt>0)==2))
  sum_ <- subset_rule_mask(s$object,list(type="gene",genes=g,logic="sum",op=">=",value=3)); expect_equal(sum(sum_),sum(colSums(cnt)>=3))
  ln <- subset_rule_mask(s$object,list(type="gene",genes=g[1],logic="any",op=">",value=0,scale="lognorm")); expect_equal(sum(ln),sum(cnt[1,]>0))
  m <- subset_rule_mask(s$object,list(type="gene",genes=c(g[1],"NOTAGENE"),op=">",value=0)); expect_equal(attr(m,"missing"),"NOTAGENE")
  expect_error(subset_rule_mask(s$object,list(type="gene",genes="NOTAGENE",op=">",value=0)),"None of these genes")
})
test_that("SUB-02 metadata rules and preview counts per sample", {
  s <- sb_fixture()
  p <- subset_preview(s,list(list(type="meta",column="sample",op="in",levels=c("A","B"))),by="sample")
  expect_equal(p$n_kept,sum(s$object$sample %in% c("A","B"))); expect_equal(p$by,"sample") 
  expect_equal(p$per_group$cells_kept[p$per_group$group=="C"],0)
  q <- subset_preview(s,list(list(type="meta",column="nCount_RNA",op=">",value=stats::median(s$object$nCount_RNA)),list(type="meta",column="sample",op="not_in",levels="A")),combine="any",mode="remove")
  h <- (s$object$nCount_RNA>stats::median(s$object$nCount_RNA)) | (s$object$sample!="A"); expect_equal(q$n_kept,sum(!h))
  expect_match(q$text,"^Remove cells where .* OR ")
  expect_error(subset_preview(s,list(list(type="meta",column="sample",op=">",value=1))),"categorical")
})
test_that("SUB-03 apply: new loaded dataset from raw counts, context kept, prev_ labels, restore", {
  s <- sb_fixture(); n0 <- ncol(s$object); g <- rownames(s$object)[1]
  s$object$seurat_clusters <- factor(rep(0:1,length.out=n0)); s$condition$design <- list(condition_field="sample",test="B",reference="A",replicate_field="none")
  r <- list(list(type="gene",genes=g,op=">",value=0))
  s2 <- subset_apply(s,r); keep <- subset_preview(s,r)$keep
  expect_equal(ncol(s2$object),sum(keep)); expect_equal(s2$stage,"loaded"); expect_equal(s2$playbook$context$species,"human")
  expect_true("prev_seurat_clusters" %in% names(s2$object[[]])); expect_equal(s2$condition$design$test,"B")
  expect_equal(s2$subset$n_full,n0); expect_match(s2$subset$text,g)
  expect_equal(sum(SeuratObject::LayerData(s2$object,assay="RNA",layer="counts")),sum(SeuratObject::LayerData(s$raw,assay="RNA",layer="counts")[,keep]))
  # subsetting twice keeps the history and the original full dataset
  s3 <- subset_apply(s2,list(list(type="meta",column="sample",op="in",levels=c("A","B")))); expect_length(s3$subset$history,2); expect_equal(s3$subset$n_full,n0)
  expect_match(s3$subset$text,"; then ")
  s4 <- subset_restore(s3); expect_equal(ncol(s4$object),n0); expect_null(s4$subset); expect_equal(s4$playbook$context$species,"human")
  expect_error(subset_apply(s,list(list(type="meta",column="nCount_RNA",op=">=",value=0))),"keep every cell")
  expect_error(subset_apply(s,list(list(type="meta",column="nCount_RNA",op="<",value=0))),"would remain")
})
test_that("SUB-04 subset after clustering restarts at loaded with post-QC cells; recorded in methods and flowchart", {
  s <- fx_clustered(); n <- ncol(s$object); k <- as.character(s$object$seurat_clusters)[1]
  s2 <- subset_apply(s,list(list(type="meta",column="seurat_clusters",op="in",levels=k)))
  expect_equal(s2$stage,"loaded"); expect_true(all(s2$object$prev_seurat_clusters==k)); expect_equal(s2$subset$history[[1]]$stage_before,"clustered")
  expect_match(paste(unlist(methods_text(s2)$sections),collapse=" "),"cells were subset")
  expect_true(any(vapply(flow_steps(s2),function(z) identical(z$title,"Cell subset"),TRUE)))
  expect_equal(aggregate_context(s2)$subset$cells_kept,ncol(s2$object))
})
test_that("SUB-05 tools: preview is agent-callable with aggregates only; apply and restore are researcher-only", {
  s <- sb_fixture(); r <- as.character(json(list(list(type="gene",genes=list(rownames(s$object)[1]),op=">",value=0))))
  z <- dispatch(s,"preview_subset",list(rules=r),"agent"); expect_true(isTRUE(z$result$ok)); js <- json(z$result); expect_false(grepl(colnames(s$object)[1],js,fixed=TRUE))
  expect_false(registry[["subset_cells"]]$agent_allowed); expect_false(registry[["restore_all_cells"]]$agent_allowed)
  z2 <- dispatch(s,"subset_cells",list(rules=r),"manual"); expect_true(isTRUE(z2$result$ok)); expect_lt(ncol(z2$state$object),ncol(s$object))
  expect_equal(subset_parse_rules('{"type":"meta","column":"sample","op":"in","levels":["A"]}')[[1]]$levels,"A")
})
