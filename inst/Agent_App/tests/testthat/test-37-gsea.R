# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
gsea_fixture <- function() {
  s <- fx_clustered(); s$object$harmonized_label <- paste("Type",as.character(s$object$seurat_clusters))
  s$object$condition <- rep(c("WT","KO"),length.out=ncol(s$object)); s$object$sample <- paste0(s$object$condition,rep(1:2,each=2,length.out=ncol(s$object)))
  g <- rownames(s$object); up <- g[1:15]; dn <- g[16:30]
  x <- SeuratObject::LayerData(s$object,assay="RNA",layer="data"); ko <- which(s$object$condition=="KO")
  wt <- which(s$object$condition=="WT"); x[up,ko] <- x[up,ko]+2; x[dn,wt] <- x[dn,wt]+2; SeuratObject::LayerData(s$object,assay="RNA",layer="data") <- x
  s$condition$design <- list(condition_field="condition",test="KO",reference="WT",replicate_field="sample")
  list(s=s,up=up,dn=dn,other=g[31:60])
}
with_fake_library <- function(f,code) {
  old <- as.list(.gsea_cache); on.exit({rm(list=ls(.gsea_cache),envir=.gsea_cache); for(k in names(old)) assign(k,old[[k]],envir=.gsea_cache)})
  sets <- list(SET.UP=tolower(f$up),SET.DOWN=f$dn,SET.NULL=f$other)
  assign("sets",list(HS=sets,MM=sets),envir=.gsea_cache); assign("file","fake.rds",envir=.gsea_cache); assign("cat_file","fake.txt",envir=.gsea_cache)
  assign("cats",data.frame(Organism=rep(c("Homo sapiens","Mus musculus"),each=3),GeneSet_Database="Test",GeneSet_Category="T: Test sets",
    GeneSet_Sub_Category="Test",GeneSet_Name=rep(names(sets),2),GeneSet_Count=15),envir=.gsea_cache)
  force(code)
}
test_that("GSEA-01 DE per cell type keeps every gene, adds CPM, FDR and counts", {
  f <- gsea_fixture(); s <- f$s
  z <- dispatch(s,"run_gsea_de",list(group_by="harmonized_label",min_cells=3),"manual"); expect_true(z$result$ok); s <- z$state
  de <- s$gsea$de; expect_equal(de$test,"KO"); expect_equal(de$reference,"WT"); expect_true(all(de$summary$status=="Completed"))
  t <- de$tables[[1]]; expect_equal(nrow(t),nrow(s$object)); expect_true(all(c("Condition1_CPM","Condition2_CPM","CPM_log2FC","FDR","Condition1_nSamples") %in% names(t)))
  expect_true(all(t$avg_log2FC[t$gene %in% f$up]>0,na.rm=TRUE))
  r <- gsea_rank(t); expect_true(all(f$up %in% names(r)[1:40])); expect_true(all(f$dn %in% names(r)[(length(r)-39):length(r)]))
  s$object$condition[s$object$harmonized_label==unique(s$object$harmonized_label)[1]] <- "WT"
  expect_equal(run_gsea_de(s,"harmonized_label")$gsea$de$summary$status[1],"Insufficient_cells")
})
test_that("GSEA-02 pre-ranked GSEA finds the planted sets with the right sign (case-insensitive gene matching)", {
  skip_if_not_installed("fgsea"); f <- gsea_fixture()
  with_fake_library(f,{
    s <- run_gsea_de(f$s,"harmonized_label")
    z <- dispatch(s,"run_gsea",list(collections="T: Test sets",min_size=5),"manual"); expect_true(z$result$ok); s <- z$state
    x <- gsea_all(s); expect_true(all(x$NES[x$pathway=="SET.UP"]>0)); expect_true(all(x$NES[x$pathway=="SET.DOWN"]<0))
    expect_true(all(x$FDR[x$pathway %in% c("SET.UP","SET.DOWN")]<0.05))
    p <- gsea_summary_text(s); expect_match(p[1],"Pre-ranked GSEA \\(KO vs WT\\)")
    a <- dispatch(s,"get_gsea_summary",list(n=10),"agent"); expect_true(a$result$ok)
    expect_identical(model_guard_check(gsea_agent_summary(s,10),s),character(0))
    expect_gt(nrow(gsea_leading_edge(s,names(s$gsea$results$tables)[1],"SET.UP")),0)
    for(q in list(quote(gsea_fig_dot(s)),quote(gsea_fig_enrich(s,names(s$gsea$results$tables)[1],"SET.DOWN")),quote(gsea_fig_across(s,"SET.UP"))))
      expect_no_error(fig_write(list(q=q,env=environment()),tempfile(fileext=".png"),"png",8,6,72))
    f2 <- tempfile(fileext=".xlsx"); gsea_write_de_xlsx(s,f2); expect_equal(length(openxlsx::getSheetNames(f2)),1+length(s$gsea$de$tables))
    expect_match(paste(unlist(methods_text(s)$sections),collapse=" "),"pre-ranked GSEA")
  })
})
test_that("GSEA-03 long-list picker: sorted by lineage, groups, counts, minimum-cells data", {
  suppressPackageStartupMessages(library(shiny))
  v <- c("NK cell \u00b7 Memory","CD8 T cell \u00b7 Naive","CD8 T cell \u00b7 Exhausted","B cell","NK cell \u00b7 Cytotoxic")
  h <- as.character(ct_picker("x","Cell types",v,v[1:2],info=paste0("(",1:5," cells)"),n_min=c(50,10,200,5,80)))
  expect_match(h,"2 of 5 selected"); expect_match(h,"ctp-chip"); expect_match(h,"CD8 T cell\\s*<span class=\"ctp-n\">2</span>")
  pos <- vapply(c("B cell","CD8 T cell \u00b7 Exhausted","CD8 T cell \u00b7 Naive","NK cell \u00b7 Cytotoxic"),function(k) regexpr(k,h,fixed=TRUE)[1],1)
  expect_true(all(diff(pos[pos>0])>0)); expect_match(h,"&quot;CD8 T cell \u00b7 Exhausted&quot;:200",fixed=TRUE)
})
