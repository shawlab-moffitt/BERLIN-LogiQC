# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# CellChat between annotated cell types. Returns only aggregate summaries to the agent.
register_tool("run_cellchat",paste("Infer cell-cell communication with CellChat between annotated cell types (harmonized_label by default):",
  "ligand-receptor pairs with permutation p < 0.05, signaling pathways, sender/receiver roles; optionally separately per condition and compared.",
  "Takes 1-3 minutes. Needs the CellChat R package."),"clustered",
 list(group_by=list(type="string",description="Metadata column holding the cell types (auto = harmonized_label, else final_cell_type, else clusters)",maxLength=80,default="auto"),
      min_cells=num("Minimum cells for a cell type to be included",10,3,200,TRUE),
      categories=list(type="string",description=paste("Comma-separated CellChatDB categories:",paste(cc_categories,collapse=", ")),maxLength=200,
        default="Secreted Signaling,ECM-Receptor,Cell-Cell Contact"),
      split_by=list(type="string",description="Categorical column to compare (2-4 groups, e.g. condition), or none",maxLength=80,default="none"),
      method=list(type="string",description="triMean (default) or truncatedMean (10%, more sensitive)",maxLength=20,default="triMean"),
      short_labels=list(type="string",description="yes = shorten harmonized labels to identity and first program; no = full labels",maxLength=3,default="yes")),
 function(s,a) {cats <- trimws(strsplit(a$categories,",",fixed=TRUE)[[1]])
   run_cellchat(s,group_by=a$group_by,min_cells=a$min_cells,categories=cats,split_by=a$split_by,method=a$method,short_labels=!identical(tolower(a$short_labels),"no"))})
register_tool("get_cellchat_summary","Read the CellChat result: cell types used, top pathways, strongest sender-receiver pairs and L-R links, signaling roles, and the condition comparison (information flow per pathway with p-values).",
 "clustered",list(n=num("Rows per table",15,5,50,TRUE)),function(s,a) cc_summary(s,a$n),FALSE)
