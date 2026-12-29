# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Researcher-only: set cluster labels directly (writes the cluster_label column). Never agent-callable.
register_tool("set_cluster_labels","Human-only: set the label of one or more clusters from the cluster label editor. Writes a named per-cell metadata column (and cluster_label) and records each change in the annotation review history. Never agent-callable.","clustered",
 list(edits=list(type="string",description="One 'cluster = label' per line, or none to only write the column",maxLength=20000,default="none"),note=list(type="string",description="Researcher's note for the review history, or none",maxLength=1000,default="none"),
   column=list(type="string",description="Metadata column to write (new name, or one this editor made)",maxLength=60,default="cluster_label")),
 function(s,a) {un <- function(x) if(is.null(x) || identical(trimws(x),"none")) "" else x
   set_cluster_labels(s,un(a$edits),un(a$note),a$column %||% "cluster_label")},agent_allowed=FALSE)
