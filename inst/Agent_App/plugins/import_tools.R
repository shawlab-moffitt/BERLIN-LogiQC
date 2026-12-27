# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Quick QC by an existing cluster / annotation column (aggregate table only).
register_tool("quick_qc_by_group",paste("Quick QC per group of a cluster or annotation column: cells, median UMI / genes / % mitochondrial / % ribosomal, % outlier cells,",
  "doublet scores if present, dominant sample, and review flags (robust z > 3 against all groups). Does not change the data."),"clustered",
  list(group_col=ann_str_default("Cluster or annotation column",200,"seurat_clusters")),
  function(s,a) {r <- qc_by_group(s,a$group_col); list(group_col=r$group_col,flagged=r$flagged,notes=r$notes,
    table=r$table[,c("group","cells","pct_cells","flags","median_UMI","median_genes","median_pct_mt","median_pct_ribo","pct_outlier_cells","top_sample_pct")])},mutates=FALSE)
