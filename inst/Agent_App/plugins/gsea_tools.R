# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Pre-ranked GSEA per cell type. The agent receives aggregate tables only.
gsea_split <- function(x) {if(is.null(x) || identical(x,"none") || !nzchar(x)) return(NULL); v <- trimws(strsplit(x,";;",fixed=TRUE)[[1]]); v[nzchar(v)]}
register_tool("run_gsea_de",paste("Differential expression for GSEA: for every cell type, Wilcoxon FindMarkers of test vs reference cells over all genes",
  "(min.pct 0, no log2FC threshold), with CPM per condition, CPM log2FC, BH FDR and cell/sample counts."),"clustered",
 list(group_by=list(type="string",description="Metadata column with the cell types (auto = harmonized_label)",maxLength=80,default="auto"),
      condition_field=list(type="string",description="Condition column (auto = the comparison design's)",maxLength=80,default="auto"),
      test=list(type="string",description="Test condition (condition 1; auto = design's test)",maxLength=80,default="auto"),
      reference=list(type="string",description="Reference condition (condition 2; auto = design's reference)",maxLength=80,default="auto"),
      sample_field=list(type="string",description="Column counted as samples (auto = replicate field or sample)",maxLength=80,default="auto"),
      min_cells=num("Minimum cells per condition in a cell type",3,2,100,TRUE)),
 function(s,a) run_gsea_de(s,a$group_by,a$condition_field,a$test,a$reference,a$sample_field,a$min_cells))
register_tool("run_gsea",paste("Pre-ranked GSEA (fgsea) per cell type on the DE from run_gsea_de, genes ranked by -log10(p) x sign(log2FC).",
  "Gene sets: whole collections (e.g. 'H: Hallmark Gene Sets', or 'C2: Curated Gene Sets | REACTOME') and/or pathway names; separate several with ';;'."),"clustered",
 list(collections=list(type="string",description="Collections separated by ;; or none",maxLength=4000,default="H: Hallmark Gene Sets"),
      pathways=list(type="string",description="Gene-set names separated by ;; or none",maxLength=20000,default="none"),
      cell_types=list(type="string",description="Cell types separated by ;; or none for all",maxLength=4000,default="none"),
      fc=list(type="string",description="avg_log2FC or CPM_log2FC for the sign",maxLength=12,default="avg_log2FC"),
      min_size=num("Minimum gene-set size",10,1,500,TRUE),max_size=num("Maximum gene-set size",500,10,10000,TRUE),seed=num("Random seed",101,1,1e6,TRUE)),
 function(s,a) run_gsea(s,gsea_split(a$collections),gsea_split(a$pathways),gsea_split(a$cell_types),
   if(identical(a$fc,"CPM_log2FC")) "CPM_log2FC" else "avg_log2FC",a$min_size,a$max_size,a$seed))
register_tool("get_gsea_summary","Read the GSEA result: DE summary per cell type, significant pathways per cell type, top results with NES, FDR and leading-edge genes, and the summary paragraphs.",
 "clustered",list(n=num("Rows of top results",10,5,50,TRUE)),function(s,a) {if(is.null(s$gsea$results)) stop("Run GSEA first."); gsea_agent_summary(s,a$n)},FALSE)
register_tool("list_gsea_collections","List the gene-set collections in the library for the dataset's species (category, sub-category, number of sets).",
 "clustered",list(),function(s,a) gsea_collections(s),FALSE)
