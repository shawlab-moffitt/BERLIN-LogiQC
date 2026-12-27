# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Only fixed catalog IDs, registered custom reference IDs and typed parameters may reach adapters.
register_tool("list_annotation_references","List installed optional methods and documented reference catalog with species/tissue fit, local reference IDs, available gates and download permission. Catalog availability does not prove an atlas is downloaded.","loaded",
 list(),function(s,a)ref_list(s),FALSE)
register_tool("run_singler","Run actual SingleR on a species-matched celldex or registered local atlas; cell mode returns pruned cell calls summarized by graph cluster, cluster mode returns one prediction per cluster. Keep raw labels alongside pruning locally.","clustered",
 list(reference_id=str_param("Catalog SingleR ID or registered custom ID",80),level=ann_str_default("main or fine",12,"main"),
 scope=ann_str_default("cell or cluster",15,"cell")),function(s,a)do.call(ref_singler,c(list(s),a)))
register_tool("run_scgate","Run actual scGate on a temporary Seurat copy using a local positive-only species-aware curated marker panel. Return fraction passing the gate per cluster; do not remove cells or automatically assign labels.","clustered",
 list(panel_id=str_param("Identity panel ID listed in catalog",80),pos_thr=num("Exploratory positive threshold",.2,.01,1),neg_thr=num("Negative threshold (no negative signature in local gate)",.2,.01,1)),
 function(s,a)do.call(ref_scgate,c(list(s),a)))
register_tool("load_scgate_database","Download the official scGate model database for the confirmed species only after researcher authorizes public reference downloads. Then list models before selecting one.","clustered",
 list(),function(s,a)ref_load_gate_db(s))
register_tool("run_scgate_database_model","Run a loaded official scGate hierarchical model identified by exact catalog model ID, on a copy, without filtering or applying labels.","clustered",
 list(model_id=str_param("Exact ID returned by list_annotation_references",180),pos_thr=num("Positive threshold",.2,.01,1),neg_thr=num("Negative threshold",.2,.01,1)),
 function(s,a)do.call(ref_scgate_db,c(list(s),a)))
register_tool("run_scgate_database_collection","Run every model of one loaded official scGate collection together (for mouse use HiTME; for human HiTME, PBMC, TME_HiRes, CD8_TIL or CD4_TIL), giving one label per cell (Unassigned or Multi stay unresolved), on a copy, without filtering or applying labels. Prefer this over local panel gates for human or mouse data.","clustered",
 list(collection=str_param("Collection name returned by list_annotation_references (scGate_db_collections)",40),pos_thr=num("Positive threshold",.2,.01,1),neg_thr=num("Negative threshold",.2,.01,1)),
 function(s,a)do.call(ref_scgate_db_collection,c(list(s),a)))
register_tool("run_seurat_reference","Perform Seurat FindTransferAnchors/TransferData on a registered species-matched local tissue atlas. No changes to query clustering. Return threshold-screened label transfers and their cluster heterogeneity.","clustered",
 list(reference_id=str_param("Registered local custom reference ID",40),dims=num("Requested PCs",20,3,50,TRUE),
 min_score=num("Exploratory min transfer score",.5,0,1)),
 function(s,a)do.call(ref_seurat,c(list(s),a)))
register_tool("run_azimuth","Run local Azimuth mapping against a documented species-matched organ reference; public ref download requires manual permission. Return score-screened per-cell predictions summarized by original graph cluster.","clustered",
 list(reference_id=str_param("Exact Azimuth catalog ID",40),level=ann_str_default("auto or exact annotation level",100,"auto"),
 min_score=num("Exploratory minimum transfer score",.5,0,1)),
 function(s,a)do.call(ref_azimuth,c(list(s),a)))
register_tool("compare_annotation_methods","Compare method-specific aggregate annotations on each original cluster. Do not pool incompatible scores or vote by count. Inspect one cluster when possible; all is bounded.","clustered",
 list(cluster=ann_str_default("Graph cluster ID or all",40,"all")),function(s,a) {
   x<-ref_compare(s,a$cluster)
   list(n_rows=nrow(x),table=head(x,if(a$cluster=="all")60 else 100),pairwise_latest_eight=ref_agreement(s,a$cluster),
     method_provenance=lapply(tail(s$reference$runs,12),function(r) r$provenance),
     caution="Compare biological granularity, predicted label fractions, pruned/unresolved and scGate pass fractions, not numeric scores across methods. Gate-only evidence is not independent of markers. No labels assigned.")
 },FALSE)
register_tool("get_annotation_consensus","Per-cluster table combining every annotation method that ran (marker ranking, scFlowGate cluster call and QC status, scGate, SingleR, Azimuth): each method's call, the consensus lineage, how many methods agree, a suggested label and flags (outside sort, REVIEW). Use it before proposing final identities.","clustered",
 list(),function(s,a) {z<-annotation_consensus(s); list(clusters=z,note="Agreement counts methods whose coarse lineage matches; a generic T call agrees with CD8/CD4 T. Suggested label prefers scFlowGate, then scGate, then marker ranking within the consensus lineage.")},mutates=FALSE)
