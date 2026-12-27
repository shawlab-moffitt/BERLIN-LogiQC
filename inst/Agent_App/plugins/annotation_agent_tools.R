# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Model-based annotation: the agent reads each cluster's upregulated gene table; debate results are read-only.
register_tool("run_agent_marker_annotation",paste("Annotate every cluster from its upregulated marker genes (top genes with log2FC and % detected) and the study context,",
  "using the model's own knowledge. Stored as the annotation method 'Agent marker reading', so it joins the consensus. Needs find_markers."),"clustered",
  list(n_genes=num("Upregulated genes per cluster sent to the model",20,5,50,TRUE)),function(s,a) ann_agent_markers(s,a$n_genes))
register_tool("get_annotation_debate","Read the three-agent debate's final table (cluster, final label, lineage, agreement, justification), if a debate has run.","clustered",
  list(),function(s,a) {z<-ann_debate_summary(s); if(is.null(z)) stop("No debate has run yet: the user starts it with Final consolidation, three-agent debate."); z},mutates=FALSE)
