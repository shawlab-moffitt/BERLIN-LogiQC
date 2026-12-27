# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Biological findings between conditions: themes, strength rules, targeted-gene check, report and slide integration.
bf_fixture <- function() {
  s <- fx_clustered(); n <- ncol(s$object)
  s$object$condition <- rep(c("WT","KO"),length.out=n); s$object$sample <- paste0(s$object$condition,rep(1:2,each=2,length.out=n))
  s$condition$design <- list(condition_field="condition",test="KO",reference="WT",replicate_field="sample")
  # Proliferation program clearly lower in every KO replicate; a stemness program clearly higher.
  set.seed(1); ko <- s$object$condition=="KO"
  s$object$prog_Proliferation <- ifelse(ko,0.10,0.30)+stats::runif(n,0,0.02)
  s$object$prog_Stemness_self_renewal_TCF1 <- ifelse(ko,0.40,0.20)+stats::runif(n,0,0.02)
  s$programs <- list(labels=c(prog_Proliferation="Proliferation",prog_Stemness_self_renewal_TCF1="Stemness / self-renewal (TCF1+)"))
  tab <- function(g,genes,fc) data.frame(identity=paste("Type",g),comparison="KO vs WT",gene=genes,log2FC=fc,logCPM=5,p_value=1e-6,fdr=1e-4,
    pct_reference=10,pct_test=20,mean_log_reference=.1,mean_log_test=.3,stringsAsFactors=FALSE)
  s$condition$diffexp <- list(assay="RNA",group_by="cluster",group_label="Clusters",method="pseudobulk",min_cells=10,fdr=0.05,min_log2fc=0.5,design=s$condition$design,
    summary=data.frame(group=c("0","1"),identity=c("Type 0","Type 1"),replicates_reference=2L,replicates_test=2L,up_in_test=c(5,1),down_in_test=c(3,1)),
    tables=list(`0`=tab("0",c("Mki67","Top2a","Ccnb1","Gzmc","Gzmd","Gzmf","Klrg1","Hspa1a","Pdcd1","Odd1"),c(-2,-1.5,-1.2,6,5,4,2,1.5,1,7)),
      `1`=tab("1",c("Cdc20","Hspa1b"),c(-1,-1.3))),caveat="Pseudobulk edgeR.")
  s
}

test_that("BIO-01 themes get direction and strength from agreeing sources", {
  s <- bf_fixture(); f <- bio_findings(s); tb <- f$themes
  expect_true(is.data.frame(tb) && nrow(tb)>0)
  p <- tb[tb$key=="proliferation",]; expect_equal(p$dir,-1); expect_equal(p$strength,"strong")        # 4 DE genes down + program down
  st <- tb[tb$key=="stemness",]; expect_equal(st$dir,1); expect_equal(st$strength,"suggestive")       # program only
  cy <- tb[tb$key=="cytotoxic",]; expect_equal(cy$dir,1); expect_equal(cy$strength,"moderate")         # 4 DE genes up, one source
  expect_equal(tb$strength[1],"strong")                                                                 # strongest first
  expect_match(f$text[1],"lower proliferation / cell cycle in KO")
  expect_true(any(grepl("Odd1",f$text)))                                                                # strong genes outside themes are listed
  expect_true(any(grepl("^Caveats: only 2 replicate",f$text)))
  # A theme whose genes split both ways is called mixed
  sx <- tb[tb$key=="stress",]; expect_equal(sx$strength,"mixed")
})

test_that("BIO-02 conflicting sources give 'mixed'; a split source caps the strength at moderate", {
  s <- bf_fixture(); s$object$prog_Proliferation <- ifelse(s$object$condition=="KO",0.5,0.1)   # program now up, DE down
  expect_equal(bio_findings(s)$themes$strength[bio_findings(s)$themes$key=="proliferation"],"mixed")
  st <- bf_strength(list(n_genes=5,n_groups=2,dir=1,mixed=FALSE),list(n=2,dir=1,mixed=FALSE),list(dir=0,mixed=TRUE))
  expect_equal(st$strength,"moderate"); expect_equal(st$dir,1)
  expect_equal(bf_strength(list(n_genes=5,n_groups=2,dir=1),list(n=2,dir=1),NULL)$strength,"strong")
})

test_that("BIO-03 targeted gene, figures, report section; nothing without a design", {
  s <- bf_fixture(); g <- rownames(s$object)[9]; s$upload_name <- paste0(g,"_KO_vs_WT.rds")
  expect_equal(bf_target_genes(s),g)
  tg <- bf_target_check(s); expect_equal(tg$gene,g); expect_true(all(c("pct_test","pct_reference","replicates") %in% names(tg)))
  f <- bio_findings(s); expect_true(any(grepl(paste0("^Check of the targeted gene: ",g),f$text)))
  expect_s3_class(bf_fig_evidence(s,f),"ggplot")
  R <- rep_sections(); h <- bf_report_html(s,R,f); expect_match(h,"<figure>"); expect_match(h,"Suggested validation")
  expect_true(length(bf_bullets(f))>=2); expect_false(any(grepl("\u2014",bf_bullets(f))))
  s$condition$design <- NULL; expect_null(bio_findings(s))
  # aggregate-only summary for the AI writer: no barcodes or replicate names
  s2 <- bf_fixture(); a <- bf_agent_summary(s2); js <- jsonlite::toJSON(a,auto_unbox=TRUE)
  expect_false(grepl(colnames(s2$object)[1],js,fixed=TRUE)); expect_false(grepl("WT1|KO2",js))
})

test_that("BIO-04 reports lead with the biological findings", {
  s <- bf_fixture(); r <- pp_results(s); expect_match(r[[1]]$title,"^Biological themes: KO vs WT")
  ev <- NULL; old <- options(berlin.send=function(...) stop("no network")); on.exit(options(old))
  src <- paste(deparse(write_analysis_report_v2),collapse="\n"); expect_match(src,"Biological findings: ",fixed=TRUE)
  expect_match(paste(deparse(report_ai_summaries),collapse=" "),"biological_findings")
})

test_that("BIO-05 lead-gene dot plot: theme choice, genes per theme, own genes, group subset, CSV values", {
  s <- bf_fixture(); f <- bio_findings(s)
  sets <- bf_gene_sets(f,themes=c("proliferation","cytotoxic"),per_theme=2)
  expect_equal(names(sets),c("Proliferation / cell cycle","Cytotoxic / effector molecules")[order(match(c("proliferation","cytotoxic"),f$themes$key))])
  expect_true(all(lengths(sets)<=2)); expect_equal(sets[["Proliferation / cell cycle"]],c("Mki67","Top2a"))
  expect_equal(length(unlist(bf_gene_sets(f,per_theme=15,n=3))),3)
  # the fixture genes are human symbols; Mki67 etc. are absent, so plot the user's own genes
  g <- rownames(s$object)[1:3]; lv <- bf_order_levels(unique(bf_group_labels(s,NULL)))
  d <- bf_gene_data(s,list(`Your genes`=tolower(g)),groups=lv[1:2])
  expect_setequal(as.character(unique(d$gene)),g); expect_setequal(as.character(unique(d$group)),lv[1:2])
  expect_equal(levels(d$condition),c("WT","KO")); expect_true(all(d$pct>=0 & d$pct<=100))
  p <- bf_fig_genes(s,f,themes=character(),extra=g,groups=lv[1:2],scale="mean"); expect_s3_class(p,"ggplot")
  expect_error(bf_gene_data(s,list(x="NotAGene")),"None of the genes")
  expect_equal(fig_keywords("cmp_bf_genes"),"lead_gene_dot_plot")
  expect_true("biological_findings" %in% names(fig_context(s,"cmp_bf_genes")))
})
