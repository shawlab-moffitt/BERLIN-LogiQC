# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Condition comparison (treatment / genotype). The design itself is set by the researcher in the tab.
register_tool("get_condition_design",paste("Read the treatment/genotype comparison design (condition column, reference and test groups, replicate column, group descriptions),",
  "replicate counts per group, user-defined cell groupings, and the latest differential-expression and composition summaries. If the design is not confirmed,",
  "returns a suggestion: ask the user to confirm it in the Condition comparison tab."),"loaded",list(),function(s,a) cmp_agent_summary(s),mutates=FALSE)
register_tool("define_cell_grouping",paste("Define a named grouping of cells that merges clusters, identities or metadata levels, for composition plots and per-group DE.",
  "mapping: one group per line or separated by ';', as 'Group name: level, level' (levels of the source). Unlisted levels become 'other'."),"loaded",
  list(name=str_param("Grouping name, e.g. T cell states",40),source=str_param("cluster, identity, or a categorical metadata column",80),
       mapping=str_param("e.g. 'Tpex: 0, 1; Ttex: 3, 5'",1000),other=list(type="string",description="Label for unlisted levels",maxLength=40,default="Other")),
  function(s,a) cmp_define_grouping(s,a$name,a$source,a$mapping,a$other))
register_tool("run_condition_de",paste("Differential expression between the test and reference group of the confirmed design, within each cluster (or identity,",
  "grouping or metadata column). pseudobulk = edgeR on counts summed per replicate (needs >= 2 replicates per group; recommended);",
  "wilcox = cell-level, exploratory. Returns per-group counts of significant genes and top genes."),"clustered",
  list(group_by=ann_str_default("cluster, identity, custom:<grouping name>, or a metadata column",80,"cluster"),
       method=list(type="string",description="pseudobulk or wilcox",maxLength=12,default="pseudobulk"),
       min_cells=num("Minimum cells per group and condition (and per replicate for pseudobulk)",10,3,500,TRUE),
       fdr=num("FDR cutoff for counting significant genes",0.05,0.001,0.25),min_log2fc=num("Minimum absolute log2 fold change for counting",0.5,0,5)),
  function(s,a) do.call(cmp_de,c(list(s),a)))
register_tool("get_condition_de_genes","Read the top differential genes (test vs reference) for one group from the latest run_condition_de.","clustered",
  list(group=str_param("Group name as in the summary, e.g. a cluster number",80),n=num("Genes to return",25,1,100,TRUE),
       direction=list(type="string",description="up, down or both",maxLength=5,default="both")),
  function(s,a) {x<-s$condition$diffexp; if(is.null(x)) stop("Run run_condition_de first."); t<-x$tables[[a$group]]
    if(is.null(t)) stop(paste0("No results for that group. Choose one of: ",paste(head(names(x$tables),20),collapse=", ")))
    t<-t[t$fdr<x$fdr,,drop=FALSE]; if(a$direction=="up") t<-t[t$log2FC>0,] else if(a$direction=="down") t<-t[t$log2FC<0,]
    list(group=a$group,method=x$method,test=x$design$test,reference=x$design$reference,genes=head(t[,c("gene","log2FC","fdr","pct_reference","pct_test")],a$n),caveat=x$caveat)},mutates=FALSE)
register_tool("run_composition",paste("Proportion of each cluster (or identity, grouping or metadata column) per replicate or condition for the confirmed design,",
  "with a per-group test across replicates when each group has >= 2. Draws the stacked bar plot in the Condition comparison tab."),"clustered",
  list(group_by=ann_str_default("cluster, identity, custom:<grouping name>, or a metadata column",80,"cluster"),
       bars_by=ann_str_default("replicate or condition",20,"replicate")),
  function(s,a) cmp_composition(s,a$group_by,a$bars_by))
