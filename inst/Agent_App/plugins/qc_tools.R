# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
register_tool("qc_diagnose","Run intensive QC on original counts: per-capture distributions, robust MAD outliers, coverage, technical proxies, sample issues and sensitivity. Does not remove cells.","loaded",
 list(mad_k=num("MAD multiplier for diagnostic flags",3,1.5,6)),function(s,a) qc_diagnose(s,a$mad_k))
register_tool("preview_qc_global","Preview exact global filters and per-capture losses without removing cells. Only a human may approve. MT exclusion off by default.","loaded",
 list(min_features=num("Minimum detected genes",200,0,50000,TRUE),
      max_features=num("Maximum detected genes",100000,1,100000,TRUE),
      min_umis=num("Minimum UMI count",0,0,100000000,TRUE),
      max_umis=num("Maximum UMI count",100000000,1,100000000,TRUE),
      max_mt=num("Maximum mitochondrial percent IF use_mt=1",20,0,100),
      use_mt=num("1 to apply mitochondrial threshold, 0 to disable",0,0,1,TRUE),
      remove_doublets=num("1 to exclude existing scDblFinder predictions; 0 to retain",0,0,1,TRUE)),
 function(s,a) do.call(qc_preview,c(list(s,mode="global"),a)))
register_tool("preview_qc_adaptive","Preview lower UMI and lower detected gene MAD thresholds, optionally high mitochondrial or existing doublet scores. High-depth, stress and other flags are diagnostic only. No cells removed.","loaded",
 list(mad_k=num("MAD multiplier",3,1.5,6),
      by_group=num("1 for capture-specific thresholds, 0 for pooled",1,0,1,TRUE),
      use_mt=num("1 to apply high mitochondrial outlier threshold, 0 disable",0,0,1,TRUE),
      remove_doublets=num("1 to exclude prior predicted doublets",0,0,1,TRUE)),
 function(s,a) do.call(qc_preview,c(list(s,mode="adaptive"),a)))
register_tool("score_doublets","Optional scDblFinder scoring on positive called cells or the current QC-eligible subset. No removal. Requires installed Bioconductor packages, confirmed called cells, and user-supplied expected capture doublet rate.","loaded",
 list(expected_rate=list(type="number",description="Expected doublet fraction confirmed by user for capture protocol (e.g. 0.05). Do not guess.",minimum=.001,maximum=.3)),function(s,a) qc_score_doublets(s,a$expected_rate))
register_tool("review_cluster_qc","Check retained-cell quality by graph cluster and QC metric correlations with PCs; assess capture dominance descriptively.","clustered",
 list(detail=num("Standard review",1,1,1,TRUE)),function(s,a) qc_cluster_review(s))
register_tool("apply_qc_preview","Human-only approval of exact QC plan; not available to agent.","loaded",
 list(preview_id=list(type="integer",description="Current plan ID",minimum=1,maximum=1e9)),function(s,a) qc_approve(s,a$preview_id),agent_allowed=FALSE)
