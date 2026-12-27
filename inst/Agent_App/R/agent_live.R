# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Live view of what the agent is doing while a request runs.
# Shiny holds back outputs and tab updates until a request finishes, so live progress is pushed
# straight to the browser with custom messages (handled in www/agent_live.js). Everything here is
# local display only: nothing is sent to the model provider.

agent_tab_for <- function(name) {
  tabs <- c(run_playbook_audit="playbook",record_playbook_decision="playbook",next_playbook_check="playbook",get_playbook_check="playbook",
    get_playbook_step="playbook",compare_qc_candidates="playbook",preview_ranked_candidate="qc",qc_diagnose="qc",preview_qc_global="qc",
    preview_qc_adaptive="qc",score_doublets="qc",review_cluster_qc="qc",normalize="embedding",pca="embedding",cluster_umap="embedding",
    find_markers="markers",inspect_gene="expression",rank_cell_identities="annotation",run_singler="reference",run_scgate="reference",
    load_scgate_database="reference",run_scgate_database_model="reference",run_scgate_database_collection="reference",run_seurat_reference="reference",run_azimuth="reference",
    propose_cell_identity="annotation",inspect_annotation_cluster="annotation",inspect_annotation_genes="annotation",
    compare_annotation_methods="reference",screen_connectivity="connectivity",run_cellchat="connectivity",run_gsea_de="gsea",run_gsea="gsea",get_gsea_summary="gsea",get_cellchat_summary="connectivity",run_berlin_sctype="reference",run_berlin_marker_overlap="markers",
    run_berlin_dotplot="expression",score_berlin_cell_cycle="qc",run_berlin_tsne="embedding",compare_berlin_resolutions="embedding",
    run_berlin_custom_scgate="reference",score_berlin_doubletfinder="qc",run_berlin_signature_gate="reference",preview_berlin_regression="qc",compare_integration="embedding",propose_study_context="playbook",run_scflowgate="reference",get_scflowgate_summary="reference",run_marker_dotplot="expression",score_functional_programs="reference",score_tam_subtypes="reference",get_tam_subtypes="reference",get_functional_programs="reference",set_expression_values="markers",list_metadata_columns="metadata",summarize_metadata="metadata",test_metadata_enrichment="metadata",compare_cluster_levels="embedding",run_cluster_level_markers="embedding",set_active_cluster_level="embedding",run_agent_marker_annotation="reference",get_annotation_debate="reference",run_condition_de="condition",get_condition_de_genes="condition",run_composition="condition",define_cell_grouping="condition",get_condition_design="condition",run_lineage_dotplot="expression",list_lineage_gene_sets="expression",harmonize_annotation="harmonized",get_harmonized_annotation="harmonized",run_annotation_gene_evidence="harmonized",harmonize_all_levels="harmonized",get_harmonized_levels="harmonized",score_pathways_ucell="expression",compare_feature="expression",run_trajectory="trajectory",get_trajectory_summary="trajectory",preview_subset="playbook",subset_cells="playbook",restore_all_cells="playbook",get_subset_summary="playbook",quick_qc_by_group="qc")
  if(name %in% names(tabs)) unname(tabs[name]) else NULL
}

agent_live_label <- function(name) {
  # Noun phrases: shown with a status icon (done / refused), so no verb tense is implied.
  lab <- c(inspect_dataset="Dataset summary",qc_diagnose="QC diagnostics",preview_qc_global="Fixed-threshold QC plan preview",
    preview_qc_adaptive="Adaptive (MAD) QC plan preview",compare_qc_candidates="Comparison of candidate QC plans",score_doublets="Doublet scoring",
    apply_qc_preview="Approve QC plan (human-only)",run_playbook_audit="68-check QC playbook",next_playbook_check="Next playbook check",
    get_playbook_check="Playbook check details",get_playbook_step="Playbook stage details",record_playbook_decision="Playbook recommendation recorded",
    normalize="Normalization",pca="PCA",cluster_umap="Clustering and UMAP",find_markers="Cluster marker genes",inspect_gene="Gene expression",
    review_cluster_qc="QC review by cluster",rank_cell_identities="Candidate cell identities ranked",propose_cell_identity="Cell identity proposed for your review",
    review_cell_identity="Approve cell identity (human-only)",inspect_annotation_cluster="Cluster identity evidence",
    inspect_annotation_genes="Marker genes in a cluster",screen_connectivity="Ligand-receptor screen",run_cellchat="CellChat cell-cell communication",run_gsea_de="DE per cell type for GSEA",run_gsea="Pre-ranked GSEA",get_cellchat_summary="CellChat summary",run_berlin_sctype="ScType cell-type scores",
    run_berlin_dotplot="Dot heatmap of chosen genes",run_marker_dotplot="Dot heatmap of top markers per cluster",run_scflowgate="scFlowGate flow-style gating",harmonize_annotation="Harmonized annotation (methods + programs)",run_annotation_gene_evidence="Genes supporting each label (dot heatmap)",harmonize_all_levels="Harmonized annotation at every resolution",get_harmonized_levels="Reading per-resolution labels",get_harmonized_annotation="Reading the harmonized annotation",get_scflowgate_summary="scFlowGate cluster summary",run_singler="SingleR reference mapping",run_scgate="scGate gating",run_azimuth="Azimuth mapping",
    compare_annotation_methods="Comparison of annotation methods",list_annotation_references="Available references",
    compare_integration="Integration check",score_functional_programs="Functional programs scored",score_tam_subtypes="Macrophage (TAM) subtypes scored",get_tam_subtypes="Macrophage (TAM) subtypes",get_functional_programs="Functional programs",list_metadata_columns="Metadata columns",summarize_metadata="Metadata summary",test_metadata_enrichment="Metadata enrichment test",compare_cluster_levels="Clustering levels",run_cluster_level_markers="Top markers at each clustering level",set_active_cluster_level="Active clustering level changed",run_agent_marker_annotation="Agent reading of marker genes",get_annotation_debate="Three-agent debate result",run_condition_de="Differential genes by condition",run_composition="Cluster composition by condition",define_cell_grouping="Cell grouping defined",get_condition_design="Comparison design",get_condition_de_genes="Differential genes in one group",run_lineage_dotplot="Lineage dot heatmap",list_lineage_gene_sets="Lineage gene sets")
  if(name %in% names(lab)) unname(lab[name]) else gsub("_"," ",name)
}

# Small inline plot after key steps (base64 PNG). Returns NULL when there is nothing to show.
agent_live_thumb <- function(s,name) {
  f <- switch(name,qc_diagnose=function() qc_depth_plot(s),preview_qc_global=,preview_qc_adaptive=function() qc_retention_plot(s),
    pca=function() pca_plot(s),cluster_umap=function() umap_plot(s),inspect_gene=function() feature_plot(s),
    screen_connectivity=function() connectivity_plot(s),run_cellchat=function() cc_fig_role_scatter(s),run_gsea=function() gsea_fig_dot(s,top=15),run_lineage_dotplot=function() be_dot_fig(s,style="basic"),run_composition=function() cmp_composition_plot(s),NULL)
  if(is.null(f)) return(NULL)
  tryCatch({
    p <- f(); if(is.null(p)) return(NULL)
    tmp <- tempfile(fileext=".png"); on.exit(unlink(tmp))
    grDevices::png(tmp,width=560,height=360,res=90); print(p); grDevices::dev.off()
    paste0("data:image/png;base64,",base64enc::base64encode(tmp))
  },error=function(e) {try(grDevices::dev.off(),silent=TRUE); NULL})
}

# What changed, in one line, from the local state after a tool ran.
agent_live_state_note <- function(s) {
  if(is.null(s$object)) return("")
  parts <- c(paste("stage:",s$stage),paste(format(ncol(s$object),big.mark=","),"cells"))
  md <- s$object[[]]
  if("seurat_clusters" %in% colnames(md)) parts <- c(parts,paste(length(unique(md$seurat_clusters)),"clusters"))
  paste(parts,collapse=" \u00b7 ")
}

agent_live_args <- function(raw) {
  a <- tryCatch(jsonlite::fromJSON(raw,simplifyVector=TRUE),error=function(e) NULL)
  if(!length(a)) return("")
  a <- a[!names(a) %in% c("decision_json")]            # long structured payloads are shown in their own tab
  if(!length(a)) return("")
  v <- vapply(a,function(x) {x<-paste(format(x,digits=3),collapse=","); if(nchar(x)>40) paste0(substr(x,1,40),"\u2026") else x},"")
  substr(paste(paste0(names(v),"=",v),collapse=", "),1,140)
}

# Convert one trace step into a feed item. tool_call steps are merged into their result.
agent_live_item <- function(step,s,last_call) {
  short <- function(x,n=320) {x<-gsub("\\s+"," ",x); if(nchar(x)>n) paste0(substr(x,1,n),"\u2026") else x}
  switch(step$kind,
    reasoning=list(kind="thinking",title="Thinking",detail=short(step$content)),
    assistant_note=list(kind="note",title="Agent note",detail=short(step$content)),
    tool_result={
      ok <- identical(step$ok,"TRUE"); r <- tryCatch(jsonlite::fromJSON(step$content,simplifyVector=FALSE),error=function(e) list())
      list(kind=if(ok) "done" else "failed",title=agent_live_label(step$tool),
        detail=if(ok) paste(c(agent_live_args(last_call$arguments),agent_live_state_note(s)),collapse="  \u00b7  ") else short(if(is.null(r$error)) "refused" else r$error,200),
        tab=if(ok) agent_tab_for(step$tool) else NULL, img=if(ok) agent_live_thumb(s,step$tool) else NULL)},
    blocked=list(kind="failed",title="Blocked before sending",detail=short(step$content)),
    error=list(kind="failed",title="Request failed",detail=short(step$content,200)),
    NULL)
}
