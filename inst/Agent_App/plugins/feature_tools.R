# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Pathway scores (UCell) and feature comparisons across groups and conditions.
register_tool("score_pathways_ucell",paste("Score every cell with UCell for gene sets from the gene-set library (names such as HALLMARK.E2F.TARGETS, comma-separated)",
  "and/or your own sets ('Name: GENE1, GENE2, GENE3; Name2: ...'). Adds one metadata column per set, named UCell_<set>."),"clustered",
  list(pathways=ann_str_default("Comma-separated gene-set names from the library, or none",3000,"none"),
       custom=ann_str_default("Own gene sets 'Name: GENE1, GENE2, GENE3; Name2: ...' or none",3000,"none")),
  function(s,a) ucell_score(s,if(identical(a$pathways,"none")) character() else trimws(strsplit(a$pathways,",",fixed=TRUE)[[1]]),if(identical(a$custom,"none")) "" else a$custom))
register_tool("compare_feature",paste("Compare one metadata column (e.g. a UCell_ score) or gene across groups (Kruskal-Wallis; each group vs the rest) and between",
  "conditions within each group (replicate-level t-test or mixed model; cell-level Wilcoxon for reference). Returns aggregate statistics only."),"clustered",
  list(feature=ann_str_default("Metadata column or gene symbol",200,""),group_by=ann_str_default("cluster, identity, level:<res>, custom:<name> or a metadata column",200,"cluster"),
       condition=ann_str_default("Condition column to compare within each group, 'design' for the comparison design, or none",200,"design")),
  function(s,a) {if(!nzchar(a$feature)) stop("Give a metadata column or gene.")
    cf <- if(identical(a$condition,"design")) s$condition$design$condition_field else if(identical(a$condition,"none")) NULL else a$condition
    fx_stats_brief(fx_stats(s,a$feature,group_by=a$group_by,cond_field=cf))},mutates=FALSE)
