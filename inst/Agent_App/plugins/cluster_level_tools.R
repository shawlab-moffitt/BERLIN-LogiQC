# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Clustering levels: every kept resolution, the cluster tree, and switching the active level.
register_tool("compare_cluster_levels",paste("Read the kept clustering levels: clusters, smallest cluster, silhouette, how cleanly each level nests in the one below,",
  "and top markers per cluster at each level where computed (run_cluster_level_markers). Use it to recommend which level to make active."),"clustered",
  list(),function(s,a) {z<-cl_agent_summary(s); if(is.null(z)) stop("Cluster the data first (step 5) to build the resolution levels."); z},mutates=FALSE)
register_tool("run_cluster_level_markers","Compute the top upregulated markers of each cluster at one kept resolution (fast settings), to judge whether its extra splits are biologically distinct.","clustered",
  list(resolution=ann_str_default("A kept resolution, e.g. 1.0, or all",10,"all"),top_n=num("Markers per cluster",5,2,15,TRUE)),
  function(s,a) {if(identical(tolower(a$resolution),"all")) {need(s,"clustered"); if(!cl_levels_available(s)) stop("Cluster the data first (step 5) to build the resolution levels.")
    for(r in s$clustering$levels) s<-cl_level_markers(s,r,a$top_n); s} else cl_level_markers(s,suppressWarnings(as.numeric(a$resolution)),a$top_n)})
register_tool("set_active_cluster_level",paste("Make one kept resolution the active clustering (markers, annotation, expression plots and condition comparison use it).",
  "Clears markers, annotation proposals and comparison results, as reclustering does; re-run find_markers afterwards."),"clustered",
  list(resolution=num("A kept resolution, e.g. 0.5",0.5,0.01,5)),function(s,a) set_cluster_level(s,a$resolution))
