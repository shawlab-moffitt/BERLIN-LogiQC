# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# UCell pathway scores and the feature explorer (metadata or gene; groups and conditions; replicate-aware statistics).
fx_fixture <- function() {
  s <- fx_clustered(); n <- ncol(s$object)
  s$object$condition <- rep(c("WT","KO"),length.out=n); s$object$sample <- paste0(s$object$condition,rep(1:3,each=2,length.out=n))
  s$condition$design <- list(condition_field="condition",test="KO",reference="WT",replicate_field="sample"); s
}

test_that("FX-01 UCell scores own gene sets into metadata columns", {
  s <- fx_fixture(); g <- rownames(s$object)
  s2 <- ucell_score(s,custom=paste0("Set A: ",paste(g[1:10],collapse=", "),"\nTiny: ",g[1],", NotAGene"))
  expect_true("UCell_Set_A" %in% names(s2$object[[]])); expect_false("UCell_Tiny" %in% names(s2$object[[]]))
  v <- s2$object$UCell_Set_A; expect_true(all(v>=0 & v<=1) || s2$ucell$method!="UCell")
  expect_equal(s2$ucell$too_small,"Tiny"); expect_equal(ucell_summary(s2)$genes_used,10L)
  expect_error(ucell_score(s,custom=""),"Choose at least one pathway")
  expect_true("UCell_Set_A" %in% fx_meta_choices(s2))
  # re-scoring replaces the column rather than duplicating it
  s3 <- ucell_score(s2,custom=paste0("Set A: ",paste(g[11:20],collapse=", "))); expect_equal(sum(grepl("^UCell_Set_A",names(s3$object[[]]))),1)
  skip_if_not(isTRUE(tryCatch(gsea_available(),error=function(e) FALSE)),"gene-set library not installed")
  L <- gsea_library(gsea_org(s)); h <- grep("^HALLMARK",names(L$sets),value=TRUE)
  ov <- vapply(h,function(k) sum(toupper(L$sets[[k]]) %in% toupper(rownames(s$object))),0); skip_if(max(ov)<3,"fixture genes do not overlap the library")
  p <- h[which.max(ov)]; s4 <- ucell_score(s,pathways=p); expect_true(ucell_col(p) %in% names(s4$object[[]]))
  expect_error(ucell_score(s,pathways="NOT.A.PATHWAY"),"Not in the gene-set library")
})

test_that("FX-02 numeric feature: across groups and replicate-aware within-group tests", {
  s <- fx_fixture(); ko <- s$object$condition=="KO"; set.seed(2)
  s$object$score_x <- ifelse(ko,1,0)+stats::rnorm(ncol(s$object),0,.2)
  st <- fx_stats(s,"score_x",group_by="cluster",cond_field="condition")
  expect_equal(st$type,"numeric"); expect_true(is.data.frame(st$across) && all(c("p_wilcoxon","fdr") %in% names(st$across)))
  w <- st$within; expect_equal(w$group[1],"All cells"); expect_true(all(w$diff>0.8))
  expect_true(all(w$reps_test==3 & w$reps_reference==3)); expect_true(all(!is.na(w$p_replicate_t)))
  expect_true(all(w$test_primary %in% c("mixed model (replicate random effect)","t-test on replicate means")))
  expect_true(w$fdr_primary[1]<0.05)
  # no replicate column: cell-level test, flagged in the notes
  st2 <- fx_stats(s,"score_x",cond_field="condition",rep_field="none"); expect_true(all(st2$within$test_primary=="cell-level Wilcoxon (no replicates)"))
  expect_true(any(grepl("overstates significance",st2$notes)))
  # two replicates per condition: t-test on replicate means is primary (mixed model LRT is anticonservative)
  s$object$sample <- paste0(s$object$condition,rep(1:2,each=2,length.out=ncol(s$object)))
  st3 <- fx_stats(s,"score_x",cond_field="condition",rep_field="sample"); expect_true(all(st3$within$test_primary=="t-test on replicate means"))
  expect_true(any(grepl("little power",st3$notes)))
})

test_that("FX-03 genes, categorical features, group subsets and plots", {
  s <- fx_fixture(); g <- rownames(s$object)[3]
  st <- fx_stats(s,tolower(g),source="gene",group_by="cluster",cond_field="condition"); expect_equal(st$feature,g); expect_match(st$source,"^gene")
  s$object$cat_x <- ifelse(s$object$condition=="KO" & seq_len(ncol(s$object))%%2==0,"A","B")
  sc <- fx_stats(s,"cat_x",group_by="cluster",cond_field="condition"); expect_equal(sc$type,"categorical"); expect_true(all(c("pct_test","pct_reference","fdr_primary") %in% names(sc$within)))
  lv <- fx_order(fx_groups(s,"cluster")); sub <- fx_stats(s,"nFeature_RNA",group_by="cluster",cond_field="condition",groups=lv[1:2])
  expect_setequal(setdiff(sub$within$group,"All cells"),lv[1:2])
  for(t in c("violin","box","umap")) expect_s3_class(fx_plot(s,"nFeature_RNA",type=t,group_by="cluster",cond_field="condition",stats=fx_stats(s,"nFeature_RNA",cond_field="condition")),"ggplot")
  expect_s3_class(fx_plot(s,"cat_x",type="violin",group_by="cluster",cond_field="condition"),"ggplot")
  expect_s3_class(fx_plot(s,g,source="gene",type="violin",group_by="cluster",stats=fx_stats(s,g,source="gene")),"ggplot")
  tb <- fx_stats_table(fx_stats(s,"nFeature_RNA",cond_field="condition")); expect_true(all(c("comparison","group") %in% names(tb)))
  expect_error(fx_values(s,"NotAGene_xyz"),"Not a metadata column or a measured gene")
  expect_equal(fig_keywords("fx_plot"),"feature_plot")
})

test_that("FX-04 agent tools: score_pathways_ucell mutates; compare_feature returns aggregates only", {
  s <- fx_fixture(); g <- rownames(s$object)
  z <- dispatch(s,"score_pathways_ucell",list(custom=paste0("Agent set: ",paste(g[1:8],collapse=", "))),"test"); expect_true(isTRUE(z$result$ok))
  expect_true("UCell_Agent_set" %in% names(z$state$object[[]]))
  z2 <- dispatch(z$state,"compare_feature",list(feature="UCell_Agent_set",group_by="cluster",condition="design"),"test"); expect_true(isTRUE(z2$result$ok))
  js <- jsonlite::toJSON(z2$result,auto_unbox=TRUE,force=TRUE); expect_false(grepl(colnames(s$object)[1],js,fixed=TRUE))
  expect_equal(agent_tab_for("compare_feature"),"expression")
})

test_that("FX-05 Annotation tab sits between Expression plots and Condition comparison", {
  src <- readLines(file.path(Sys.getenv("BERLIN_APP_DIR","."),"app.R")); i <- grep("^\\s*(expression_ui|annotation_ui|trajectory_ui|condition_ui)\\(\\),",src)
  expect_equal(gsub("[^a-z_]","",src[i]),c("expression_ui","annotation_ui","trajectory_ui","condition_ui"))
})

test_that("FX-06 dot heatmap can be flipped (genes as rows)", {
  s <- fx_fixture(); z <- dispatch(s,"run_marker_dotplot",list(),"test"); skip_if_not(isTRUE(z$result$ok)); s <- z$state
  p <- be_dot_fig(s,style="basic",flip=TRUE); expect_s3_class(p,"ggplot")
  expect_equal(rlang::as_label(p$mapping$y),"gene"); expect_equal(rlang::as_label(be_dot_fig(s,style="basic")$mapping$y),"cluster")
  n <- length(s$berlin$dotplot$genes); a <- be_dot_size(s,flip=TRUE); b <- be_dot_size(s)
  expect_true(a[["height"]]>=2.2+.26*n); expect_true(b[["width"]]>=4.5+.33*n)
})
