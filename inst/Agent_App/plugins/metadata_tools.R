# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Metadata explorer: column overview, summaries and enrichment tests (aggregate results only).
register_tool("list_metadata_columns","List per-cell metadata columns with type (categorical or numeric), number of distinct values and missing values, plus saved cell subsets (names and sizes).","loaded",
  list(),function(s,a) list(columns=meta_agent_columns(s),subsets=lapply(meta_subsets(s),function(g) list(cells=length(g$cells),filter=g$description))),mutates=FALSE)
register_tool("summarize_metadata","Summarize one metadata column (counts and % for categories; mean, median and quartiles for numbers), optionally split by a categorical column, in all cells or a saved subset.","loaded",
  list(column=str_param("Metadata column",80),by=ann_str_default("Categorical column to split by, or none",80,"none"),subset=ann_str_default("Saved subset name, or all",40,"all")),
  function(s,a) {z<-meta_summary(s,a$column,a$by,a$subset); z$values<-NULL; z$groups<-NULL; z$table<-head(z$table,200); z},mutates=FALSE)
register_tool("test_metadata_enrichment",paste("Test whether a categorical feature (e.g. clusters) is enriched in some groups (e.g. condition), or whether a numeric feature differs:",
  "observed vs expected cells with Fisher's exact test one-vs-rest (odds ratio, BH) and chi-square; or Wilcoxon each group vs rest and Kruskal-Wallis.",
  "With a replicate column, also tests per-replicate proportions, which is the test to report when replicates exist."),"loaded",
  list(groups=str_param("Categorical column defining the groups",80),feature=str_param("Column to test (categorical or numeric)",80),
       replicate=ann_str_default("Replicate column (mouse, donor, sample) or none",80,"none"),subset=ann_str_default("Saved subset name, or all",40,"all")),
  function(s,a) meta_enrichment_agent(meta_enrichment(s,a$groups,a$feature,a$replicate,a$subset)),mutates=FALSE)
