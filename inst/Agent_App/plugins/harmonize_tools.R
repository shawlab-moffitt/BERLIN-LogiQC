# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Harmonized final annotation (R/harmonize.R): identity from the consensus of methods + declared sort, state from the
# enriched functional program. Local, no model. Staging makes proposals only; approval stays with the researcher.
register_tool("harmonize_annotation",paste("Merge every annotation and reference-mapping method into one label per cluster: identity = consensus lineage",
  "(finer label only when it separates clusters; the declared sort refines a generic T call), state = the functional program enriched vs other clusters,",
  "with confidence and the evidence used. stage=yes also stages the labels as proposals for human review (never approves)."),"clustered",
  list(stage=list(type="string",description="yes to stage the labels as proposals for review, no to only compute the table",maxLength=3,default="no")),
  function(s,a) {
    if(!a$stage %in% c("yes","no")) stop("stage must be yes or no.")
    s <- harmonize_annotation(s); if(a$stage=="yes") s <- ann_stage_harmonized(s); s
  })
register_tool("get_harmonized_annotation","Read the harmonized final annotation per cluster (label, identity, state, confidence, evidence, flags; AI-reviewed if that ran).","clustered",
  list(),function(s,a) harm_summary(s) %||% list(note="Not computed yet: call harmonize_annotation."),mutates=FALSE)
register_tool("run_annotation_gene_evidence",paste("For the harmonized labels, list the genes that should support each cluster's label (identity genes of its lineage,",
  "the most raised genes of each enriched program, key markers) and test each one: identity genes detected in >= 25% of the cluster, state/marker genes",
  "z >= 0.5 across clusters and >= 10% detected. Draws a dot heatmap marking genes that agree with the label, and gives a support score per cluster;",
  "with split (e.g. genotype) it also checks each cluster per group, so a label supported in KO but not WT is visible."),"clustered",
  list(n_per_program=num("Genes per program",3,1,6,TRUE),
       split=list(type="string",description="none, or a metadata column with 2-6 groups (e.g. the genotype/treatment column) to also show each cluster per group",maxLength=60,default="none")),
  function(s,a) harm_gene_evidence(s,a$n_per_program,a$split))
register_tool("harmonize_all_levels",paste("Annotate every kept clustering resolution (e.g. 0.2, 0.5, 1.0, 2.0) with the harmonized rules, each on its own clusters",
  "(markers, ranking, reference calls and program enrichment recomputed per level). Writes harmonized_label_res_<r>, harmonized_state_res_<r>, ...",
  "columns; the active level keeps its reviewed annotation. Rules only (no model); nothing is staged or approved."),"clustered",
  list(levels=list(type="string",description="all, others (every kept level except the active one), or comma-separated kept resolutions such as 0.5,1.0",maxLength=60,default="all"),
       mode=list(type="string",description="full (markers and marker-panel ranking per level) or fast (cell-level reference calls and programs only, about 1 s per level)",maxLength=4,default="full")),
  function(s,a) harmonize_all_levels(s,if(a$levels %in% c("all","others")) a$levels else as.numeric(trimws(strsplit(a$levels,",")[[1]])),mode=a$mode))
register_tool("get_harmonized_levels","Read the harmonized label of every cluster at every annotated resolution.","clustered",list(),
  function(s,a) level_summary(s) %||% list(note="Not computed yet: call harmonize_all_levels."),mutates=FALSE)
