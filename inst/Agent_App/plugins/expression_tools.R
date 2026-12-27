# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Expression plots tab: preset lineage gene sets for the dot heatmap.
register_tool("list_lineage_gene_sets","List the preset lineage and cell-state gene sets (name, category, genes for the dataset's species) usable with run_lineage_dotplot.","loaded",
  list(),function(s,a) {sp<-lineage_species(s);list(species=sp,sets=data.frame(category=lineage_kb$category,group=lineage_kb$group,genes=lineage_kb[[sp]]))},mutates=FALSE)
register_tool("run_lineage_dotplot",paste("Draw a dot heatmap of preset lineage gene sets across clusters (dot size = % detected, colour = z-scored log expression),",
  "genes grouped by set, clusters labelled by identity. Use it to check lineage evidence, e.g. whether a cluster expresses non-T-cell lineage genes in a sorted T-cell sample."),"clustered",
  list(groups=str_param("Comma-separated exact set names from list_lineage_gene_sets",600)),function(s,a) be_lineage_dotplot(s,a$groups))
register_tool("set_expression_values",paste("Choose the expression values used for cluster markers, dot heatmaps, violins, per-cluster FindMarkers and markers per clustering level:",
  "RNA (log-normalized RNA assay, default) or SCT (VST-corrected SCT assay, needs SCTransform). Pseudobulk DE always uses raw RNA counts. Re-run markers afterwards."),"loaded",
  list(values=str_param("RNA or SCT",3)),function(s,a) set_expression_values(s,a$values))
