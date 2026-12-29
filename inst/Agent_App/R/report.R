# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Self-contained HTML report, no Pandoc needed. Escape all uploaded and model-derived text.
esc <- function(x) as.character(htmltools::htmlEscape(as.character(x)))
html_table <- function(x,limit=100L) {
  if (is.null(x)||!nrow(x)) return("<p>No rows available.</p>")
  y <- head(x,limit)
  paste0("<table><thead><tr>",paste0("<th>",esc(names(y)),"</th>",collapse=""),"</tr></thead><tbody>",
    paste(vapply(seq_len(nrow(y)),function(i) paste0("<tr>",paste0("<td>",esc(unlist(y[i,],use.names=FALSE)),"</td>",collapse=""),"</tr>"),character(1)),collapse=""),
    "</tbody></table>",if(nrow(x)>limit) paste0("<p>Showing ",limit," of ",nrow(x)," rows. Full table is downloadable in the app.</p>") else "")
}
plot_html <- function(p,width=1000,height=620) {
  f <- tempfile(fileext=".png")
  on.exit(unlink(f))
  grDevices::png(f,width=width,height=height,res=115)
  tryCatch(print(p),finally=grDevices::dev.off())
  paste0('<img alt="Analysis plot" src="data:image/png;base64,',base64enc::base64encode(f),'"/>')
}
safe_plot <- function(expr) tryCatch(plot_html(expr),error=function(e) "<p>Plot unavailable.</p>")
qc_report_sections <- function(s,sec) {
  d<-s$qc_diagnostics
  if(is.null(d)) return(sec("QC workbench","<p>Intensive QC diagnostics have not been run. No adaptive threshold or technical finding can be claimed.</p>"))
  cfg<-s$qc_config
  config<-data.frame(setting=c("Preparation","Input status","Capture grouping","Confirmed expected doublet fraction"),value=c(cfg$preparation,cfg$data_kind,if(nzchar(cfg$group_field)) "Selected capture metadata field" else "Pooled",if(cfg$doublet_rate>0) cfg$doublet_rate else "Unknown"))
  plan<-function(p,heading) {
    if(is.null(p)) return(NULL)
    z<-p$summary
    sec(heading,paste0("<p>Strategy: ",esc(z$mode),"; ",z$retained," / ",z$before," retained (",z$retained_pct,"%). ",z$removed," removed or proposed for removal. ",z$overlap_multiple," meet multiple exclusion rules.</p>",
      "<p>MT filter: ",esc(z$use_mt),"; predicted doublet exclusion: ",esc(z$remove_predicted_doublets),".</p>",
      paste0("<p>",esc(unlist(z$warnings)),"</p>",collapse=""),
      html_table(z$groups),html_table(z$reasons),"<h3>Exact cutoffs</h3>",html_table(p$cutoffs,200)))
  }
  c(sec("QC configuration and findings",paste0(html_table(config),"<p>Prespecified diagnostic MAD multiplier: ",d$mad_k,". Outliers and enrichment panels are exploratory flags, not diagnoses. Missing mitochondrial or other marker sets are unavailable, not zero.</p>",html_table(d$findings),html_table(d$coverage))),
    sec("Agent QC evaluation",if(is.null(s$qc_narrative)) "<p>No saved AI QC interpretation. Deterministic findings above remain available.</p>" else paste0("<p>AI-assisted evaluation; verify against the data.</p><pre>",esc(s$qc_narrative$text),"</pre>")),
    sec("Original sparse matrix review",paste0(html_table(data.frame(metric=names(d$dataset)[names(d$dataset)!="top_genes"],value=unlist(d$dataset[names(d$dataset)!="top_genes"]))),
      "<h3>Highest-abundance genes</h3>",html_table(d$dataset$top_genes),safe_plot(qc_depth_plot(s)),safe_plot(qc_mito_depth_plot(s)))),
    sec("Capture-level QC",paste0("<p>Capture codes are pseudonyms. Compare pooled and capture-adaptive flags; a low-quality capture can appear normal relative to itself.</p>",
      html_table(d$groups),"<h3>Metric distributions</h3>",html_table(d$distributions,200),safe_plot(qc_capture_plot(s)),safe_plot(qc_flag_plot(s)),html_table(d$flag_counts))),
    sec("Identity and mixture consistency",paste0("<p>",esc(d$identity$caveat),"</p>",html_table(d$identity$coverage),html_table(d$identity$groups))),
    sec("Filtering sensitivity",paste0(html_table(d$sensitivity),safe_plot(qc_sensitivity_plot(s)))),
    plan(s$qc_applied,"Approved filtering plan (applied)"),
    plan(s$qc_preview,"Current filtering preview (not applied)"),
    if(!is.null(s$qc_preview)||!is.null(s$qc_applied)) sec("Retention by capture",safe_plot(qc_retention_plot(s))) else NULL,
    if(!is.null(s$qc_doublets)) sec("Optional doublet scoring",paste0("<p>scDblFinder expected rate: ",s$qc_doublets$summary$expected_rate,"; scored: ",s$qc_doublets$summary$scored,"; not scored: ",s$qc_doublets$summary$not_scored,".</p><p>",esc(s$qc_doublets$summary$caveat),"</p>",html_table(s$qc_doublets$summary$groups),safe_plot(qc_doublet_plot(s)))) else
      sec("Doublet and ambient RNA status","<p>No model-based doublet scores available. Complexity flags are not doublet calls. Ambient RNA is not estimated; raw and called droplets are required for many contamination workflows.</p>"),
    if(!is.null(s$qc_post)) sec("Post-clustering QC",paste0("<p>",esc(s$qc_post$caveat),"</p>",html_table(s$qc_post$clusters),safe_plot(qc_pc_plot(s)),html_table(s$qc_post$correlations),safe_plot(qc_umap_plot(s,"umis")))) else NULL)
}
playbook_report_sections <- function(s,sec) {
  p<-s$playbook;r<-p$run
  if(is.null(r)) return(sec("Ordered QC playbook","<p>Audit not run. No complete check coverage claim can be made.</p>"))
  led<-pb_ledger(s)
  context<-p$context[setdiff(names(p$context),c("donor_field","condition_field","batch_field"))]
  ctx<-data.frame(field=names(context),value=unlist(context),stringsAsFactors=FALSE)
  counts<-data.frame(status=names(r$status_counts),count=unlist(r$status_counts))
  rank<-r$design$confounding
  dtab<-r$design$donor_counts
  decisions<-p$decisions
  c(sec("Versioned QC playbook and study context",paste0("<p>Knowledge base ",esc(r$kb_version)," · ordered audit ",r$audit_id," · evidence revision ",r$revision," · ",
       if(pb_is_current(s)) "current" else "STALE — refresh audit before using decisions",".</p><p>All 68 catalog records are enumerated. Screen clear applies only to the measured proxy; unavailable, not-yet and review do not establish a pass.</p>",
       html_table(ctx),html_table(counts),"<h3>Independent donor counts by anonymized condition</h3>",html_table(dtab),
       if(!is.null(rank)) paste0("<p>Estimable condition degrees of freedom after batch: ",rank$estimable_condition_df," / ",rank$required_condition_df,". ",if(rank$rank_deficiency) "Rank deficient: descriptive interpretation only." else "Rank screen clear; other design assumptions require review.","</p>",html_table(rank$observed_combinations,200)) else "<p>Condition × batch estimability not measured.</p>")),
    sec("Full ordered check ledger",html_table(led,100)),
    sec("Recorded check-level recommendations",if(!length(decisions)) "<p>No structured agent recommendations recorded.</p>" else paste(vapply(decisions,function(d) paste0("<h3>",esc(d$check_id)," · audit ",d$audit_id,"</h3><p>",esc(d$recommendation)," / ",esc(d$confidence)," confidence. Human review required; action not applied.</p><pre>",esc(json(d,TRUE)),"</pre>"),character(1)),collapse="")),
    if(!is.null(p$comparison)) sec("Counterfactual filtering comparison",paste0("<p>",if(p$comparison$revision==s$revision) "Current comparison." else "Historical/stale comparison; rerun before previewing.", " ",esc(p$comparison$caveat),"</p>",html_table(p$comparison$ranking))) else NULL,
    sec("Approved QC mask versions",paste0("<p>These are reconstructible QC subset masks retained in the session, not serialized copies of all normalized or integrated objects. Rollback requires preview and approval.</p>",html_table(pb_versions_table(s)))),
    sec("Prior-check re-evaluation",if(!length(r$regressions)) "<p>No previously screen-clear checks changed to flagged or unavailable in the last audit comparison. This is not a guarantee against biological regression.</p>" else paste0("<pre>",esc(json(r$regressions,TRUE)),"</pre>")))
}
annotation_report_sections <- function(s,sec) {
  a<-s$cell_annotation;ctx<-ann_context(s)
  ctx_tab<-data.frame(field=names(ctx),value=vapply(ctx,function(x)paste(unlist(x),collapse=", "),character(1)))
  led<-ann_ledger(s)
  detail<-if(is.null(a$ranking)) "<p>Candidate ranking not run with confirmed context.</p>" else
    paste(vapply(a$ranking$clusters,function(x) paste0("<h3>Graph cluster ",esc(x$cluster),"</h3>",
      "<p>Suggested panel: ",esc(x$suggested_candidate),". ",esc(x$caution),"</p>",
      html_table(head(x$ranking[,c("cell_type","molecular_score","score","evidence_tier","context_fit","support_genes","conflicting_genes")],5)),
      "<h4>Functional state evidence</h4>",html_table(x$states[,c("state","upregulated_markers","support_genes","state_evidence","caution")])),character(1)),collapse="")
  questions<-if(!length(a$proposals)) "<p>No staged proposals.</p>" else paste(vapply(a$proposals,function(p)paste0("<h3>Cluster ",esc(p$cluster),": ",esc(p$cell_type),"</h3><p>",esc(p$status)," · ",esc(p$evidence_tier)," · ",esc(p$context_fit$status),"</p><p><strong>",esc(p$question),"</strong></p><p>",esc(p$rationale),"</p>",html_table(p$panel_support),html_table(p$panel_conflicts),
    "<h4>Reference evidence at proposal creation</h4>",html_table(p$reference_evidence$methods,60)),character(1)),collapse="")
  reviews<-if(!length(a$reviews)) "<p>No human decisions recorded.</p>" else paste(vapply(a$reviews,function(r)paste0("<h3>Cluster ",esc(r$proposal$cluster)," · ",esc(r$proposal$cell_type)," · revision ",r$revision,"</h3><p>",esc(r$proposal$question),"</p><p>Context answer: ",esc(r$plausibility),". Decision: ",esc(r$decision),". Applied at review: ",r$applied,".</p><p>Researcher reasoning: ",esc(r$user_note),"</p><p>Review answers may be historical; the current ledger determines active labels.</p>"),character(1)),collapse="")
  c(sec("Experimental-context cell annotation",paste0("<p>Marker panel KB ",esc(ann_kb$version),". Ranked identities are hypotheses, not model probabilities or confirmed labels. Identity and functional states are distinct. Every proposed identity must be explicitly reviewed in its study context.</p>",html_table(ctx_tab),html_table(led,200),
    "<p>",esc(paste(unlist(ann_kb$limitations),collapse=" ")),"</p>")),
    sec("Ranked cell identities and functional programs",detail),
    sec("Current proposals and experimental-plausibility questions",questions),
    sec("Human annotation review history",paste0(reviews,if(length(a$invalidations))paste0("<h3>Invalidations</h3><pre>",esc(json(a$invalidations,TRUE)),"</pre>")else "")))
}
reference_report_sections <- function(s,sec) {
  r<-s$reference
  if(!length(r$runs)) return(c(sec("Reference mapping","<p>No reference mapping or scGate runs on the current data. Marker annotation is not reference validation.</p>"),
    if(length(r$history)) sec("Reference evidence history",paste0("<p>Invalidated runs are historical, not current evidence.</p><pre>",esc(json(r$history,TRUE)),"</pre>")) else NULL))
  details<-paste(vapply(r$runs,function(x)paste0("<h3>",esc(x$method)," · ",esc(x$reference),"</h3><p>",esc(x$provenance$caution),"</p>",html_table(x$summary,200),
    "<h4>Reference, parameters and score interpretation</h4><pre>",esc(json(x$provenance,TRUE)),"</pre>"),character(1)),collapse="")
  c(sec("Reference mapping evidence",paste0("<p>Method-specific predictions are advisory, not approved identity labels. Cell-level percentages use all active cluster cells as denominator; cluster-level SingleR does not estimate cellular concordance; scGate reports gate passing, not exclusive classification. Scores cannot be pooled across methods. Existing human-reviewed labels may need new review after evidence changes.</p>",html_table(ref_compare(s,"all"),250))),
    sec("Pairwise descriptive agreement",paste0("<p>Latest eight runs, exact retained-label spelling only among jointly assigned cells; differences do not measure ontology-level disagreement. Gate overlap is fraction passing both gates, not classification accuracy.</p>",html_table(ref_agreement(s,"all"),100))),
    sec("Reference mapping run details",details),
    sec("Reference evidence history",if(length(r$history))paste0("<p>Prior or invalidated runs are historical; not current evidence.</p><pre>",esc(json(r$history,TRUE)),"</pre>")else"<p>No superseded reference runs.</p>"))
}
write_report <- function(s,path,qc_only=FALSE) {
  need(s,"loaded")
  q <- qc_summary(s$object)
  sec <- function(title,body) paste0("<section><h2>",esc(title),"</h2>",body,"</section>")
  pieces <- c(
    sec("Dataset and quality control",paste0("<p>Dataset: ",esc(s$source),". Workflow stage: ",esc(s$stage),
      ". Analysis revision: ",s$revision,".</p>",html_table(data.frame(metric=names(q),value=vapply(q,function(x) paste(x,collapse=" – "),character(1)))),
      if(q$mt_detected==0) "<p><strong>Warning:</strong> no MT-/mt- gene symbols were identified; mitochondrial QC is unavailable, not zero.</p>" else "",
      if(!is.null(s$qc)) html_table(data.frame(parameter=names(s$qc),value=unlist(s$qc))) else "<p>No filtering performed.</p>",
      safe_plot(qc_plot(s)))),
    playbook_report_sections(s,sec),
    qc_report_sections(s,sec),
    if(!qc_only && at_least(s,"embedded")) sec("Principal components",safe_plot(pca_plot(s))) else NULL,
    if(!qc_only && at_least(s,"clustered")) sec("Clustering and provisional annotations",paste0(safe_plot(umap_plot(s)),html_table(cluster_table(s)))) else NULL,
    if(!qc_only && !is.null(s$markers)) sec("Exploratory cluster markers",paste0("<p>Positive cell-level Wilcoxon markers versus other clusters. Cells are not independent biological replicates; do not interpret these as condition-level differential expression.</p>",
       html_table(s$markers,150))) else NULL,
    if(!qc_only && at_least(s,"clustered")) annotation_report_sections(s,sec) else NULL,
    if(!qc_only && at_least(s,"clustered")) reference_report_sections(s,sec) else NULL,
    if(!qc_only) sec("BERLIN analyses",be_report(s)) else NULL,
    if(!qc_only) sec("Condition comparison",cmp_report(s)) else NULL,
    if(!qc_only && !is.null(s$feature)) sec(paste("Feature:",paste(s$feature$genes %||% s$feature$gene,collapse=", ")),paste0(safe_plot(feature_plot(s)),"<pre>",esc(json(s$feature$summary,TRUE)),"</pre>")) else NULL,
    if(!qc_only && !is.null(s$connectivity)) sec("Candidate cell-cell connectivity",paste0("<p>",esc(s$connectivity$caveat),"</p>",safe_plot(connectivity_plot(s)),html_table(s$connectivity$table,100))) else NULL,
    sec("Interpretation",if(is.null(s$narrative)) "<p>No agent interpretation saved. Generate it in the app or interpret from the evidence above.</p>" else
      paste0("<p>AI-assisted narrative for revision ",s$narrative$revision,"; verify independently.</p><pre>",esc(s$narrative$text),"</pre>")),
    sec("Methods and limitations",paste0("<p>Seurat RNA raw UMI counts; seed 42. Normalization: ",esc(if(exists("norm_label",mode="function")) norm_label(s$norm) else "LogNormalize"),
  " (PCA, clustering and UMAP use this space; markers and expression plots use log-normalized RNA). QC thresholds, PCA, clustering settings and marker cutoffs are recorded in the audit log. Optional scDblFinder scores are predictions when available. Ambient RNA correction, cell calling, FASTQ/alignment QC, biological replicate-aware testing and statistically calibrated ligand-receptor inference are not implemented.</p>",
     "<p>When comparing conditions, first check sample replication, batch effects and compositional confounding. Validate labels and candidate signaling with independent assays.</p>")),
    if(!qc_only && !is.null(s$agent) && length(s$agent$steps)) sec("Agent decision trace",paste0(
      "<p>Every agent request in this session: reasoning summaries returned by the model, tool calls with validated arguments, tool results and answers, in order. ",
      "Reasoning summaries are model-generated text, not verified evidence; tool results are the measured outputs.</p>",
      html_table(trace_steps_table(s$agent,1500),5000))) else NULL,
    sec("Analysis provenance",paste0(html_table(audit_table(s),500),"<h3>Environment</h3><pre>",esc(paste(capture.output(sessionInfo()),collapse="\n")),"</pre>"))
  )
  doc <- paste0('<!doctype html><html lang="en"><meta charset="utf-8"><title>BERLIN analysis report</title>',
    '<style>body{font:16px system-ui,sans-serif;max-width:1000px;margin:36px auto;padding:0 24px;color:#203341;background:#f6f8f9}header{padding:26px 0}section{background:white;padding:24px;margin:18px 0;border:1px solid #dce5e9;border-radius:12px;overflow:auto}h1{font-size:34px;margin:0}h2{font-size:22px;border-bottom:1px solid #dce5e9;padding-bottom:8px}table{border-collapse:collapse;width:100%;font-size:13px}th,td{text-align:left;padding:7px;border-bottom:1px solid #e1e7e9;vertical-align:top}th{background:#edf4f4}img{max-width:100%;height:auto}pre{white-space:pre-wrap;overflow-wrap:anywhere;font:inherit}p{line-height:1.55}</style>',
    '<header><h1>BERLIN analysis report</h1><p>',esc(format(Sys.time(),tz="UTC",usetz=TRUE)),' · Exploratory single-cell RNA analysis</p></header>',
    paste(pieces,collapse=""),"</html>")
  writeLines(doc,path,useBytes=TRUE)
}

be_report <- function(s) {
  x<-s$berlin
  paste0("<p>BERLIN evidence is exploratory. ScType and scGate predictions are included under Reference mapping; all labels require experimental-context review.</p>",
    if(!is.null(x$overlap)) paste0("<h3>Marker overlap</h3><p>",esc(x$overlap$caveat),"</p>",html_table(x$overlap$table,150)) else "",
    if(!is.null(x$dotplot)) paste0("<h3>Expression dot plot</h3>",safe_plot(be_dot_fig(s)),html_table(x$dotplot$table,150),"<p>Missing: ",esc(paste(x$dotplot$missing,collapse=", ")),"</p>") else "",
    if(!is.null(x$cycle)) paste0("<h3>Cell-cycle scoring</h3><p>",esc(x$cycle$caveat),"</p>",html_table(x$cycle$table)) else "",
    if(!is.null(x$tsne)) paste0("<h3>tSNE</h3>",safe_plot(fp_plot(Seurat::DimPlot(s$object,reduction="tsne",group.by=if(at_least(s,"clustered")) "seurat_clusters" else "orig.ident"),s,group=if(at_least(s,"clustered")) "seurat_clusters" else "orig.ident",reduction="tsne"))) else "",
    if(!is.null(x$resolutions)) paste0("<h3>Resolution sensitivity</h3><p>",esc(x$resolutions$caveat),"</p>",html_table(x$resolutions$table)) else "",
    if(!is.null(x$regression)) paste0("<h3>Regression sensitivity</h3><p>",esc(x$regression$caveat),"</p>",html_table(x$regression$table)) else "",
    if(!is.null(x$df)) paste0("<h3>DoubletFinder</h3><p>",esc(x$df$caveat),"</p>",html_table(x$df$table)) else "")
}
cmp_report <- function(s) {
  d<-s$condition$design; if(is.null(d)) return("<p>No comparison design was confirmed.</p>")
  x<-s$condition$diffexp; z<-s$condition$composition
  paste0("<p>Design: ",esc(d$test)," vs ",esc(d$reference)," in '",esc(d$condition_field),"'; replicate column: ",esc(d$replicate_field),".</p>",
    if(nzchar(d$descriptions)) paste0("<p>Groups: ",esc(d$descriptions),"</p>") else "",
    if(!is.null(z)) paste0("<h3>Composition (",esc(z$group_label),")</h3>",safe_plot(cmp_composition_plot(s)),
      if(!is.null(z$stats)) html_table(z$stats) else "","<p>",esc(z$caveat),"</p>") else "",
    if(!is.null(x)) paste0("<h3>Differential genes within each group (",esc(x$group_label),", ",esc(x$method),")</h3><p>",esc(x$caveat),
      " FDR < ",x$fdr,", |log2FC| >= ",x$min_log2fc,".</p>",html_table(x$summary,100)) else "")
}
