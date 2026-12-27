# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Slingshot trajectory analysis.
register_tool("run_trajectory",paste("Fit slingshot lineages through the groups and compute pseudotime per lineage (metadata slingshot_pt, slingshot_pt_Lineage1, ...).",
  "group_by: cluster, identity, level:<res>, custom:<name> or a metadata column. reduction: umap or the PCA / integrated space. start: auto (naive / stem-like group if",
  "programs were scored), or a group name. ends and groups: ';;'-separated group names or none (groups restricts the analysis to those groups, e.g. one cell type)."),"clustered",
  list(group_by=ann_str_default("Grouping",200,"cluster"),reduction=ann_str_default("umap, pca, integrated or harmony",50,"umap"),
       start=ann_str_default("auto or a group name",200,"auto"),ends=ann_str_default("End groups separated by ;; or none",2000,"none"),
       groups=ann_str_default("Groups to include separated by ;; or none (all)",3000,"none"),min_cells=list(type="integer",description="Minimum cells per group",minimum=5,maximum=1000,default=20L)),
  function(s,a) {sp <- function(x) if(identical(x,"none") || !nzchar(x)) character() else trimws(strsplit(x,";;",fixed=TRUE)[[1]])
    run_trajectory(s,a$group_by,a$reduction,a$start,sp(a$ends),sp(a$groups),a$min_cells)})
register_tool("get_trajectory_summary","Read the slingshot lineages (group paths, cells, pseudotime range) and, with a comparison design, where each condition sits along each lineage.","clustered",
  list(),function(s,a) {z <- traj_summary(s); if(is.null(z)) stop("Run run_trajectory first."); z},mutates=FALSE)
