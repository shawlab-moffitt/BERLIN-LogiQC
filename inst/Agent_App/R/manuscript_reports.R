# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Three outputs (Report tab): (1) QC report, (2) analysis report, each with summary paragraphs, and (3) a Methods
# section for a manuscript with references cited by PMID. Figures are drawn by the same functions as the app, each at
# its own size (the old report drew every plot at 1000 x 620 px, which squeezed wide figures).
# Methods text is assembled from the parameters actually used (audit log and state), never written by the model;
# every reference comes from knowledge/methods_references.csv (PMIDs and DOIs checked against PubMed).

.rep_env <- new.env()
rep_refs <- function() {
  if(is.null(.rep_env$refs)) .rep_env$refs <- utils::read.csv(rep_app_file(file.path("knowledge","methods_references.csv")),stringsAsFactors=FALSE,colClasses="character")
  .rep_env$refs
}
rep_ref_short <- function(r) {
  a <- if(as.integer(r$n_authors)>=3) paste(r$first_author,"et al.") else if(nzchar(r$second_author)) paste(r$first_author,"and",r$second_author) else r$first_author
  paste0(a,", ",r$year,"; PMID: ",r$pmid)
}
# In-text citation, e.g. "(Hafemeister and Satija, 2019; PMID: 31870423)". Records the keys used.
rep_cite <- function(keys,used) {
  R <- rep_refs(); keys <- keys[keys %in% R$key]; if(!length(keys)) return("")
  used$keys <- unique(c(used$keys,keys))
  paste0(" (",paste(vapply(keys,function(k) rep_ref_short(R[R$key==k,][1,]),""),collapse="; "),")")
}
rep_ref_list <- function(keys) {
  R <- rep_refs(); R <- R[R$key %in% keys,,drop=FALSE]; R <- R[order(R$first_author,R$year),,drop=FALSE]
  vapply(seq_len(nrow(R)),function(i) {r <- R[i,]
    au <- if(as.integer(r$n_authors)>=3) paste0(r$first_author," et al.") else if(nzchar(r$second_author)) paste0(r$first_author," and ",r$second_author) else r$first_author
    paste0(au," (",r$year,"). ",r$title," ",r$journal,if(nzchar(r$volume)) paste0(" ",r$volume) else "",if(nzchar(r$pages)) paste0(":",r$pages) else "",
      ". PMID: ",r$pmid,". doi:",r$doi)},"")
}
rep_audit_args <- function(s,tool) {a <- Filter(function(e) identical(e$tool,tool) && identical(e$status,"OK"),s$audit %||% list()); if(length(a)) a[[length(a)]]$args else NULL}
rep_pkg <- function(p) tryCatch(as.character(utils::packageVersion(p)),error=function(e) NA_character_)
rep_v <- function(p) {v <- rep_pkg(p); if(is.na(v)) p else paste0(p," v",v)}
rep_esc <- function(x) {x <- as.character(x); u <- Encoding(x)=="unknown" & !validUTF8(x); x[!u] <- enc2utf8(x[!u]); Encoding(x)[Encoding(x)=="unknown"] <- "UTF-8"; esc(x)}
rep_tab <- function(d,limit=100L) {if(is.null(d) || !NROW(d)) return(""); d <- as.data.frame(d); for(k in names(d)) if(is.numeric(d[[k]])) d[[k]] <- signif(round(d[[k]],3),4); html_table(d,limit)}
rep_fmt <- function(x,d=1) format(round(x,d),big.mark=",",nsmall=0,trim=TRUE)

# ---------------- Methods ----------------
rep_metric_name <- function(m) {nm <- c(umis="UMI count",features="detected genes",mt_pct="mitochondrial read fraction",ribo_pct="ribosomal read fraction",
  complexity="library complexity",top_pct="share of the top transcripts",stress="stress signature",hb_pct="haemoglobin read fraction")
  w <- sub(" (low|high)$","",m); d <- sub("^.* ","",m); paste0(ifelse(w %in% names(nm),nm[w],w)," (",ifelse(d=="low","lower","upper")," bound)")}
rep_group_word <- function(x) {g <- tolower(x$group_label %||% x$group_by %||% "cluster"); g <- sub("^clusters?$","cluster",g); if(grepl("identit",g)) "annotated cell type" else if(grepl("^level",g)) "cluster" else g}
methods_text <- function(s) {
  need(s,"loaded"); used <- new.env(); used$keys <- character(); c_ <- function(...) rep_cite(c(...),used); P <- list()
  ctx <- tryCatch(ann_context(s),error=function(e) list()); sp <- tryCatch(lineage_species(s),error=function(e) "unknown")
  # Data and QC
  qa <- s$qc_applied; qd <- s$qc_diagnostics; n0 <- if(!is.null(qd)) qd$dataset$cells else ncol(s$raw %||% s$object)
  qc <- paste0("Single-cell RNA-sequencing data (",if(sp %in% c("human","mouse")) paste0(sp," ") else "","gene-by-cell UMI count matrix; ",rep_fmt(n0,0)," cells and ",
    rep_fmt(if(!is.null(qd)) qd$dataset$genes else nrow(s$object),0)," genes",if(!is.null(s$qc_config$group_field) && !s$qc_config$group_field %in% c("","none")) paste0(" across ",
    length(unique(as.character(s$raw[[s$qc_config$group_field]][,1] %||% character())))," captures") else "",") were analysed in R ",paste(R.version$major,R.version$minor,sep="."),
    " with Seurat",if(!is.na(rep_pkg("Seurat"))) paste0(" v",rep_pkg("Seurat")) else "",c_("seurat5","seurat3"),". ")
  if(!is.null(s$imported)) qc <- paste0(qc,"A previously processed Seurat object was used: its embeddings (",paste(s$imported$reductions,collapse=", "),
    "), clusters ('",s$imported$cluster_col,"')",if(length(s$imported$annotation_cols)) paste0(" and cell annotations (",paste(s$imported$annotation_cols,collapse=", "),")") else "",
    " were imported, and quality control, normalization and clustering were not rerun in this analysis",if(isTRUE(s$imported$reused_normalized)) "; its log-normalized expression values were reused" else "; expression values were log-normalized (scale factor 10,000)",
    ". Groups were screened for quality by comparing each group's median UMI count, detected genes and mitochondrial fraction with the medians of all groups (robust z-score > 3). ")
  if(!is.null(s$prev_cleared)) qc <- paste0(qc,"Metadata from an earlier analysis of these cells (",length(s$prev_cleared$cols)," columns: ",
    paste(gsub("_"," ",names(s$prev_cleared$groups)),collapse=", "),") was removed before reanalysis, so clusters, embeddings and annotations were derived anew. ")
  if(!is.null(s$subset)) qc <- paste0(qc,"Before analysis, cells were subset (",s$subset$text,"), retaining ",rep_fmt(s$subset$n_kept,0)," of ",
    rep_fmt(s$subset$n_full,0)," cells; all subsequent steps were run on this subset. ")
  if(!is.null(qa)) {
    cut <- qa$cutoffs; mets <- if(!is.null(cut) && nrow(cut)) unique(paste(cut$metric,cut$direction)) else character()
    qc <- paste0(qc,"Cells were filtered with ",if(identical(qa$summary$mode,"adaptive")) paste0("data-adaptive thresholds set at ",qd$mad_k %||% 3,
      " median absolute deviations from the median of each capture",c_("scater","osca")) else "fixed thresholds",
      " on ",paste(unique(rep_metric_name(mets)),collapse=", "),if(isTRUE(qa$summary$use_mt)) ", including the mitochondrial read fraction" else
      ", without excluding cells on the mitochondrial read fraction",". ",rep_fmt(qa$summary$retained,0)," of ",rep_fmt(qa$summary$before,0)," cells (",qa$summary$retained_pct,
      "%) were retained. ")
  } else qc <- paste0(qc,"No cells were excluded in the app's QC step; cells were analysed as provided. ")
  cc <- s$qc_diagnostics$cell_cycle
  if(!is.null(cc)) qc <- paste0(qc,"Cell-cycle phase was estimated on log-normalized counts with Seurat CellCycleScoring and the S and G2/M gene lists",c_("cellcycle"),
    " (",cc$genes$s_used," S and ",cc$genes$g2m_used," G2/M genes measured); a proliferation score was defined as the mean of the S and G2/M scores and a cell-cycle difference score as S minus G2/M. ")
  if(!is.null(s$qc_doublets)) qc <- paste0(qc,"Doublets were scored per capture with scDblFinder",c_("scdblfinder"),if(isTRUE(qa$summary$remove_predicted_doublets)) " and predicted doublets were removed. " else " for review; predicted doublets were not removed automatically. ")
  P$`Quality control` <- qc
  # Normalization, integration, reduction
  n <- s$norm
  if(!is.null(n)) {
    t <- paste0("Counts were normalized with ",switch(n$method %||% "lognorm",
      sct=paste0("SCTransform",c_("sctransform","sctransform2")," (vst.flavor v2, regularized negative binomial regression, ",n$nfeatures %||% 3000," variable features)"),
      paste0("log-normalization (counts per ",rep_fmt(n$scale_factor %||% 1e4,0),", natural log1p) with ",n$nfeatures %||% 2000," variable features")),
      ". Log-normalized RNA values were also computed and used for marker detection, dot plots and differential expression. ")
    if(length(n$regress)) t <- paste0(t,"The following covariates were regressed out during normalization (vars.to.regress): ",paste(n$regress,collapse=", "),
      if("CC.Difference" %in% n$regress) paste0(" (the difference between S and G2/M scores, recomputed on the filtered cells",c_("cellcycle"),", which removes differences between cycling phases while keeping cycling and non-cycling cells apart)")
      else if(any(n$regress %in% c("S.Score","G2M.Score"))) paste0(" (S and G2/M scores",c_("cellcycle"),", removing cell-cycle signal)") else "",". ")
    if(!identical(n$batch_field %||% "none","none")) t <- paste0(t,"Samples were integrated across '",paste(c(n$batch_field,n$harmony_vars[n$harmony_vars!="none"]),collapse="' and '"),"' with ",
      switch(n$integration %||% "cca",harmony=paste0("Harmony",c_("harmony")),cca=paste0("Seurat canonical correlation analysis (CCA) anchors",c_("seurat3")),
        rpca=paste0("Seurat reciprocal PCA anchors",c_("seurat3")),n$integration),"; clustering and UMAP used the integrated space so that clusters are shared between conditions. ")
    pa <- rep_audit_args(s,"pca"); ca <- rep_audit_args(s,"cluster_umap"); cl <- s$clustering
    t <- paste0(t,"Principal component analysis was run on the scaled variable features (",pa$npcs %||% 30," components). ")
    if(!is.null(cl)) t <- paste0(t,"A shared nearest-neighbour graph (",ca$k %||% 20," neighbours, first ",cl$dims %||% ca$dims %||% 20," ",if(identical(cl$reduction,"integrated")) "integrated " else "",
      "dimensions) was clustered with the Louvain algorithm at resolutions ",paste(cl$levels,collapse=", "),"; resolution ",cl$active," (",
      length(unique(s$object$seurat_clusters))," clusters) was used for downstream analysis. Cells were embedded with UMAP",c_("umap"),". ")
    P$`Normalization, integration and clustering` <- t
  }
  # Markers
  ma <- rep_audit_args(s,"find_markers")
  if(!is.null(s$markers)) P$`Marker genes` <- paste0("Cluster marker genes were identified with Seurat FindMarkers (Wilcoxon rank-sum test, each cluster against all other cells, ",
    "log-normalized RNA, minimum detection fraction ",ma$min_pct %||% 0.1,", minimum log2 fold change ",ma$logfc %||% 0.25,if(!is.null(ma$max_cells)) paste0(", up to ",ma$max_cells," cells per cluster") else "",
    ", Bonferroni-adjusted p < 0.05). For display and annotation, markers detected in at least 25% of the cluster were ranked by log2 fold change multiplied by the difference in detection fraction. ")
  # Annotation
  runs <- s$reference$runs %||% list(); meth <- vapply(runs,function(r) r$method,""); ann <- character()
  if(any(meth=="scFlowGate")) {sr <- runs[meth=="scFlowGate"][[sum(meth=="scFlowGate")]]; sv <- sub(" \\(bundled copy\\)","",sfg_version(sr$provenance$source %||% ""))
    ann <- c(ann,paste0("flow-cytometry-style hierarchical gating (scFlowGate",if(!is.na(sv)) paste0(" v",sv),", Shaw Lab, Moffitt Cancer Center; ",sfg_url,
      "; CD45, lineage and cell-type gates from a curated marker table with a key paper for each marker, ",sp," gate table)"))}
  if(any(grepl("scGate",meth))) ann <- c(ann,paste0("scGate marker-based gating",c_("scgate")))
  if(any(grepl("SingleR",meth))) {refs <- unique(vapply(runs[grepl("SingleR",meth)],function(r) r$reference,""))
    ann <- c(ann,paste0("SingleR",c_("singler")," against ",paste(refs,collapse=" and "),if(any(grepl("ImmGen",refs))) c_("immgen") else "",if(any(grepl("MouseRNAseq",refs))) c_("mouserna") else ""))}
  if(any(grepl("Azimuth",meth))) ann <- c(ann,paste0("Azimuth reference mapping",c_("azimuth")))
  if(any(meth=="Agent marker reading")) ann <- c(ann,"a large language model reading each cluster's top upregulated genes (aggregate statistics only)")
  if(!is.null(s$cell_annotation$ranking)) ann <- c(ann,"curated marker-panel scoring of positive cluster markers")
  if(length(ann)) {
    t <- paste0("Clusters were annotated with ",paste(ann,collapse="; "),". ")
    if(!is.null(s$programs)) t <- paste0(t,"Functional programs (e.g. stemness, proliferation, effector, tissue-resident memory, metabolic and activation programs; ",length(s$programs$genes),
      " gene sets) were scored per cell with UCell",c_("ucell"),"; for each cluster, the program with the highest mean score relative to the other clusters (z \u2265 0.5) was taken as its prioritized program. ")
    if(!is.null(s$sex_check)) {sx <- s$sex_check
      t <- paste0(t,"Each cell was called female-like or male-like from raw counts of ",paste(c(sx$genes$female,sx$genes$male),collapse=", "),
        " (female-like: at least ",sx$min_umi," UMI of ",if(length(sx$genes$female)) paste(sx$genes$female,collapse="/") else "Xist"," and none of the Y-chromosome genes; male-like: the reverse; cells with reads from both were called by the side with at least four times the reads, otherwise left as both), and a cluster was given the sex of at least 80% of its called cells (mixed otherwise)",
        if(!is.na(sx$reference_sex)) paste0("; clusters whose sex differed from the ",if(sx$host_sex=="unknown") "dataset majority" else paste0(sx$host_sex," host")," were flagged as candidate tumour, graft or donor cells") else "",". ")}
    if(!is.null(s$tam)) t <- paste0(t,"Macrophage-like clusters were further scored for the tumour-associated macrophage subsets of Ma et al.",c_("tam_ma"),". ")
    h <- s$cell_annotation$harmonized
    if(!is.null(h)) t <- paste0(t,"A harmonized label was then assigned to each cluster as identity plus state: identity was the lineage supported by most methods ",
      "(a finer label was kept only when it separated clusters, and ",{sl<-tryCatch(harm_sort_lineage(s),error=function(e) NA); if(!is.na(sl)) paste0("the declared ",harm_lineage_name[[sl]]," sort") else "a declared sort"},
      " refined a generic T-cell call), and state was the cluster's prioritized functional program(s). ",if(grepl("AI",h$source %||% "")) "A language model reviewed the rule-based labels against each cluster's top markers. " else "",
      "Labels were reviewed and approved by the investigators. ",
      if(!is.null(h$gene_evidence)) paste0("Support for each label was assessed gene by gene: identity genes were required to be detected in at least 25% of the cluster's cells, and state genes to be enriched ",
        "(z \u2265 0.5 across clusters) and detected in at least 10%",if(!identical(h$gene_evidence$split,"none")) paste0(", in all cells and separately per ",h$gene_evidence$split," group") else "",". ") else "")
    P$`Cell-type annotation` <- t
  }
  # Condition comparison
  d <- s$condition$design; x <- s$condition$diffexp; z <- s$condition$composition
  if(!is.null(d) && (!is.null(x) || !is.null(z))) {
    t <- paste0(d$test," and ",d$reference," samples ('",d$condition_field,"'",if(!identical(d$replicate_field,"none")) paste0("; biological replicates defined by '",d$replicate_field,"'") else "",") were compared. ")
    if(!is.null(x)) t <- paste0(t,if(identical(x$method,"pseudobulk")) paste0("Differential expression within each ",rep_group_word(x)," used pseudobulk counts summed per replicate",c_("pseudobulk"),
      " and edgeR quasi-likelihood tests",c_("edger","edgerql")," (genes filtered with filterByExpr, TMM normalization)") else
      paste0("Differential expression within each ",rep_group_word(x)," used Seurat FindMarkers (Wilcoxon rank-sum test, ",d$test," vs ",d$reference,"); because cells are not independent replicates, these results are exploratory"),
      "; genes with Benjamini-Hochberg FDR < ",x$fdr," and |log2 fold change| \u2265 ",x$min_log2fc," were called differentially expressed (groups with fewer than ",x$min_cells," cells per condition were skipped). ")
    if(!is.null(z)) t <- paste0(t,"Cluster proportions were compared between conditions across replicates with a propeller-style test",c_("propeller"),
      " (arcsine square-root transformed proportions, t-test, Benjamini-Hochberg correction). ")
    P$`Comparison between conditions` <- t
  }
  g <- s$gsea
  if(!is.null(g$de)) {
    t <- paste0("For gene set enrichment analysis, cells of each cell type ('",g$de$group_by,"') were compared between ",g$de$test," and ",g$de$reference,
      " ('",g$de$condition_field,"') with the Wilcoxon rank-sum test in Seurat FindMarkers",c_("seurat5")," on log-normalized RNA expression of all ",format(g$de$n_genes,big.mark=","),
      " genes (no minimum detection or fold-change threshold; cell types with fewer than ",g$de$min_cells," cells in either condition were skipped); ",
      "counts per million per condition and Benjamini\u2013Hochberg FDR over all genes were also computed.")
    r <- g$results
    if(!is.null(r)) t <- paste0(t," Genes were ranked by \u2212log10(p-value) \u00d7 sign of the ",if(identical(r$fc,"CPM_log2FC")) "CPM-based" else "average"," log2 fold change, ",
      "and pre-ranked GSEA",c_("gsea")," was run with fgsea v",r$version," (multilevel, set size ",r$min_size,"\u2013",r$max_size,", seed ",r$seed,
      ") on ",format(length(r$sets),big.mark=",")," ",if(identical(r$org,"MM")) "mouse" else "human"," gene sets",
      if(any(grepl("MSigDB|Hallmark",c(r$collections,r$categories$GeneSet_Category),ignore.case=TRUE)) || any(grepl("^HALLMARK",r$sets))) paste0(" from MSigDB",c_("msigdb_hallmark")) else "",
      if(length(r$collections)) paste0(" (",paste(r$collections,collapse="; "),")") else "","; FDR was computed with Benjamini\u2013Hochberg within each cell type.")
    P$`Gene set enrichment analysis` <- t
  }
  cc <- s$cellchat
  if(!is.null(cc)) {
    P$`Cell–cell communication` <- paste0("Cell–cell communication between annotated cell types ('",cc$group_by,"'; ",length(cc$levels),
      " cell types with at least ",cc$min_cells," cells) was inferred with CellChat v",cc$version,c_("cellchat","cellchat2")," using the ",cc$species,
      " CellChatDB (",paste(cc$categories,collapse=", "),") on log-normalized RNA expression. Over-expressed ligands and receptors were identified per cell type, ",
      "communication probabilities were computed with the ",if(identical(cc$method,"truncatedMean")) "10% truncated mean" else "trimean"," of expression (",cc$nboot,
      " permutations; population size not weighted), interactions with p < 0.05 were kept, links supported by fewer than ",cc$min_cells,
      " cells were removed, and probabilities were summarized per signaling pathway and as sender, receiver, mediator and influencer network centralities.",
      if(!is.null(cc$by)) paste0(" CellChat was run separately for each '",cc$split_by,"' group (",paste(names(cc$by),collapse=", "),") with the same cell-type groups, ",
        "the objects were merged, and the number and strength of interactions and the information flow of each pathway were compared (paired Wilcoxon test).") else "")
  }
  P$`Software and reproducibility` <- paste0("Analyses were run in the BERLIN-LogiQC Shiny application (Shaw Lab, Moffitt Cancer Center; https://github.com/shawlab-moffitt/BERLIN-LogiQC) with a fixed random seed (42). ",
    "Package versions: ",paste(na.omit(vapply(c("Seurat","SeuratObject","sctransform","harmony","SingleR","scGate","UCell","edgeR","scDblFinder","CellChat","fgsea"),function(p) if(is.na(rep_pkg(p))) NA_character_ else rep_v(p),"")),collapse=", "),". ",
    "An AI agent (",agent_config()$model %||% "language model",") proposed QC plans and cell identities from aggregate statistics only; no expression matrix, cell barcode or sample identifier was sent to the model, ",
    "and every QC plan and identity was approved by the investigators. Plots were drawn with ggplot2",if(!is.na(rep_pkg("SCpubr"))) " and SCpubr" else "",".")
  list(sections=P,refs=rep_ref_list(used$keys),keys=used$keys)
}
methods_markdown <- function(m) paste0("# Methods\n\n",paste0("**",names(m$sections),".** ",unlist(m$sections),collapse="\n\n"),
  "\n\n## References\n\n",paste0(seq_along(m$refs),". ",m$refs,collapse="\n"),"\n")
methods_html <- function(m) paste0("<h2>Methods</h2>",paste0("<p><b>",esc(names(m$sections)),".</b> ",esc(unlist(m$sections)),"</p>",collapse=""),
  "<h3>References</h3><ol>",paste0("<li>",esc(m$refs),"</li>",collapse=""),"</ol>")

# ---------------- Summary paragraphs (computed) ----------------
qc_summary_paragraphs <- function(s) {
  d <- s$qc_diagnostics; a <- s$qc_applied; out <- character()
  if(!is.null(d)) out <- c(out,paste0("The input matrix had ",rep_fmt(d$dataset$cells,0)," cells and ",rep_fmt(d$dataset$genes,0)," genes (",d$dataset$matrix_zero_pct,"% zero entries; ",
    d$dataset$zero_cells," empty cells). The genes with the largest share of all counts were ",paste(head(d$dataset$top_genes$gene,5),collapse=", "),"."))
  if(!is.null(a)) {g <- a$summary$groups; rr <- a$summary$reasons
    out <- c(out,paste0("QC used ",a$summary$mode," thresholds",if(!is.null(d)) paste0(" (",d$mad_k," MADs, set per capture)") else "","; ",rep_fmt(a$summary$retained,0)," of ",rep_fmt(a$summary$before,0)," cells (",
      a$summary$retained_pct,"%) were kept",if(!is.null(g) && nrow(g)>1) paste0(", ranging from ",min(g$retained_pct),"% to ",max(g$retained_pct),"% across captures") else "",". ",
      if(!is.null(rr) && any(rr$count>0)) paste0("Removal reasons: ",paste0(rr$reason," (",rr$count,")",collapse=", "),". ") else "No cell failed a threshold. ",
      if(isTRUE(a$summary$use_mt)) "The mitochondrial fraction was used as a filter." else "The mitochondrial fraction was not used as a filter."))}
  else out <- c(out,"No QC plan has been applied yet, so all cells were kept.")
  if(!is.null(d) && !is.null(d$findings) && nrow(d$findings)) {f <- d$findings[d$findings$level %in% c("REVIEW","WARN","FAIL","CRITICAL"),,drop=FALSE]
    if(nrow(f)) out <- c(out,paste0("Points to review: ",paste0(tolower(f$issue)," (",gsub("\\( ","(",gsub(" %\\)","%)",sub("\\s*\\.$","",f$evidence))),")",collapse="; "),"."))}
  if(!is.null(s$qc_doublets)) out <- c(out,paste0("scDblFinder scored ",rep_fmt(s$qc_doublets$summary$scored %||% NA,0)," cells; ",rep_fmt(s$qc_doublets$summary$called %||% s$qc_doublets$summary$predicted %||% NA,0)," were predicted doublets."))
  if(!is.null(s$qc_post)) out <- c(out,paste0("After clustering, ",nrow(s$qc_post$clusters %||% data.frame())," clusters were checked for capture dominance and QC-driven principal components; see the post-clustering section."))
  out
}
analysis_summary_paragraphs <- function(s) {
  out <- character(); n <- s$norm; cl <- s$clustering
  if(!is.null(cl)) out <- c(out,paste0(rep_fmt(ncol(s$object),0)," cells were ",if(!is.null(n)) paste0("normalized with ",norm_label(n),", then ") else "","clustered at resolutions ",paste(cl$levels,collapse=", "),
    "; at the active resolution (",cl$active,") there are ",length(unique(s$object$seurat_clusters))," clusters."))
  h <- tryCatch(harm_current(s),error=function(e) NULL)
  if(!is.null(h)) {tb <- table(factor(h$confidence,levels=c("high","medium","low")))
    out <- c(out,paste0("Harmonized annotation (",s$cell_annotation$harmonized$source,"): ",paste0("cluster ",h$cluster," ",h$harmonized_label," (",h$n_cells," cells, ",h$confidence,")",collapse="; "),
      ". Confidence: ",tb[["high"]]," high, ",tb[["medium"]]," medium, ",tb[["low"]]," low.",
      if(any(nzchar(h$flags))) paste0(" Flags: ",paste0("cluster ",h$cluster[nzchar(h$flags)],": ",h$flags[nzchar(h$flags)],collapse="; "),".") else ""))
    ge <- s$cell_annotation$harmonized$gene_evidence
    if(!is.null(ge)) {sm <- ge$summary; weak <- sm[!is.na(sm$support) & sm$support<0.7,,drop=FALSE]
      out <- c(out,paste0("Gene-level support for the labels ranged from ",min(sm$support,na.rm=TRUE)," to ",max(sm$support,na.rm=TRUE)," (fraction of expected genes supported)",
        if(nrow(weak)) paste0("; weakest: ",paste0("cluster ",weak$cluster," (",weak$support,", not supported: ",weak$not_supported,")",collapse="; ")) else "",
        if(!identical(ge$split,"none")) {g <- grep("^support_",names(sm),value=TRUE); dif <- if(length(g)==2) sm[abs(sm[[g[1]]]-sm[[g[2]]])>=0.15 & !is.na(sm[[g[1]]]) & !is.na(sm[[g[2]]]),,drop=FALSE] else sm[0,]
          if(nrow(dif)) paste0(". Split by ",ge$split,", support differs by \u2265 0.15 in ",paste0("cluster ",dif$cluster," (",sub("^support_","",g[1])," ",dif[[g[1]]]," vs ",sub("^support_","",g[2])," ",dif[[g[2]]],")",collapse="; ")) else paste0(". Split by ",ge$split,", support was similar between groups")} else "","."))}}
  x <- s$condition$diffexp
  if(!is.null(x)) {sm <- x$summary; sm <- sm[order(-(sm$up_in_test+sm$down_in_test)),,drop=FALSE]; top <- head(sm[(sm$up_in_test+sm$down_in_test)>0,,drop=FALSE],3)
    out <- c(out,paste0("Differential expression (",x$design$test %||% s$condition$design$test," vs ",x$design$reference %||% s$condition$design$reference,", ",x$method,", FDR < ",x$fdr,"): ",
      sum(sm$up_in_test)," genes up and ",sum(sm$down_in_test)," down across ",nrow(sm)," groups",if(nrow(top)) paste0("; most changed: ",paste0(top$group," (",top$up_in_test," up, ",top$down_in_test," down)",collapse="; ")) else "",
      ". ",x$caveat %||% ""))}
  z <- s$condition$composition
  if(!is.null(z) && !is.null(z$stats) && nrow(z$stats)) {sg <- z$stats[!is.na(z$stats$fdr) & z$stats$fdr<0.1,,drop=FALSE]
    out <- c(out,paste0("Across replicates, ",if(nrow(sg)) paste0(nrow(sg)," group(s) changed in proportion (FDR < 0.1): ",paste(sg[[1]],collapse=", ")) else "no cluster changed in proportion at FDR < 0.1",
      " (",nrow(z$stats)," tested)."))}
  if(!is.null(s$gsea$results)) out <- c(out,utils::head(tryCatch(gsea_summary_text(s),error=function(e) character()),2))
  if(!is.null(s$cellchat)) out <- c(out,utils::head(tryCatch(cc_summary_text(s),error=function(e) character()),2))
  out
}

# ---------------- AI-written summaries (optional; aggregate statistics only) ----------------
report_ai_summaries <- function(s,config=agent_config(),send=getOption("berlin.send",post_api)) {
  ev <- list(qc_facts=qc_summary_paragraphs(s),analysis_facts=analysis_summary_paragraphs(s),
    context=tryCatch(ann_context_text(s),error=function(e) ""),qc_findings=s$qc_diagnostics$findings,
    harmonized=tryCatch(harm_summary(s),error=function(e) NULL),condition=tryCatch(cmp_agent_summary(s),error=function(e) NULL),
    programs=tryCatch(prog_summary(s),error=function(e) NULL),
    gsea=if(!is.null(s$gsea$results)) tryCatch(gsea_summary_text(s),error=function(e) NULL) else NULL,
    cell_communication=if(!is.null(s$cellchat)) tryCatch(cc_summary_text(s),error=function(e) NULL) else NULL,
    biological_findings=tryCatch(bf_agent_summary(s),error=function(e) NULL))
  sys <- paste("You write the summary paragraphs of a single-cell RNA-seq QC report and analysis report for a biology lab.",
    "Use only facts and numbers in the evidence; do not invent values, genes or statistics. Be specific and plain; give the main findings first, then",
    "caveats (pseudoreplication, low-confidence labels, missing replicates). When biological_findings is present, the analysis summary leads with the biological differences",
    "between the test and reference condition (genotype or treatment): which themes change, in which direction, how strong the evidence is, and which cell types;",
    "keep the technical description (clustering, annotation) brief. Report themes as hypotheses at the strength given, never stronger. No headings or bullet points. JSON only.")
  usr <- paste0("EVIDENCE\n",jsonlite::toJSON(ev,auto_unbox=TRUE,null="null",dataframe="rows",digits=4),
    "\n\nReturn {\"qc_summary\":[\"paragraph\",\"paragraph\"],\"analysis_summary\":[\"paragraph\",\"paragraph\",\"paragraph\"]} with 2-3 paragraphs each, at most 120 words per paragraph.")
  j <- llm_json(s,sys,usr,config,send,"report summaries")
  s$reports$ai <- list(qc=as.character(unlist(j$qc_summary)),analysis=as.character(unlist(j$analysis_summary)),model=config$model,time=format(Sys.time(),tz="UTC",usetz=TRUE),revision=s$revision)
  s
}

# ---------------- HTML assembly ----------------
fig_png64 <- function(p,width=8,height=5,dpi=150) {
  f <- tempfile(fileext=".png"); on.exit(unlink(f))
  fig_write(list(q=quote(p),env=environment()),f,"png",width,height,dpi)
  paste0('<img alt="figure" style="width:100%;max-width:',round(width*96),'px" src="data:image/png;base64,',base64enc::base64encode(f),'"/>')
}
rep_doc <- function(title,subtitle,body) paste0('<!doctype html><html lang="en"><meta charset="utf-8"><title>',esc(title),'</title><style>',
  'body{font:15px/1.55 system-ui,-apple-system,sans-serif;max-width:1180px;margin:30px auto;padding:0 24px;color:#1f2f3a;background:#f6f8f9}',
  'header{padding:18px 0}h1{margin:0 0 4px}section{background:#fff;padding:20px 24px;margin:16px 0;border:1px solid #dce5e9;border-radius:12px;overflow-x:auto}',
  'h2{margin-top:0;color:#123b48}figure{margin:14px 0}figcaption{font-size:13px;color:#4b5563;margin-top:4px}table{border-collapse:collapse;font-size:12.5px;margin:8px 0}',
  'td,th{border:1px solid #dfe7ea;padding:4px 7px;text-align:left;vertical-align:top}th{background:#eef4f6}.summary p{font-size:15.5px}.note{color:#6b7280;font-size:13px}</style>',
  '<header><h1>',esc(title),'</h1><p class="note">',esc(subtitle),'</p></header>',body,'</html>')
rep_sections <- function() {e <- new.env(); e$n <- 0L; e$html <- character()
  e$sec <- function(title,body) e$html <- c(e$html,paste0("<section><h2>",esc(title),"</h2>",body,"</section>"))
  e$fig <- function(expr,caption,w=8,h=5) {p <- tryCatch(expr,error=function(err) NULL); if(is.null(p)) return("")
    img <- tryCatch(fig_png64(p,w,h),error=function(err) ""); if(!nzchar(img)) return(""); e$n <- e$n+1L
    paste0("<figure>",img,"<figcaption><b>Figure ",e$n,".</b> ",esc(caption),"</figcaption></figure>")}
  # For figures drawn by side effect (base graphics, ComplexHeatmap): the expression is evaluated inside the PNG device.
  e$figd <- function(expr,caption,w=8,h=5) {q <- substitute(expr); env <- parent.frame(); f <- tempfile(fileext=".png"); on.exit(unlink(f))
    ok <- tryCatch({fig_write(list(q=q,env=env),f,"png",w,h,150); TRUE},error=function(err) FALSE); if(!ok) return(""); e$n <- e$n+1L
    paste0("<figure>",'<img alt="figure" style="width:100%;max-width:',round(w*96),'px" src="data:image/png;base64,',base64enc::base64encode(f),'"/>',
      "<figcaption><b>Figure ",e$n,".</b> ",esc(caption),"</figcaption></figure>")}
  e}
rep_summary_html <- function(computed,ai,label) paste0('<div class="summary">',
  if(length(ai)) paste0(paste0("<p>",rep_esc(ai),"</p>",collapse=""),'<p class="note">Written by ',esc(label),' from aggregate statistics; check it against the figures and tables below.</p>') else "",
  '<h3>Key numbers</h3>',paste0("<p>",rep_esc(computed),"</p>",collapse=""),'</div>')

write_qc_report_v2 <- function(s,path) {
  need(s,"loaded"); R <- rep_sections(); ai <- if(!is.null(s$reports$ai)) s$reports$ai$qc else character()
  R$sec("Summary",rep_summary_html(qc_summary_paragraphs(s),ai,paste("an AI model",s$reports$ai$model %||% "")))
  d <- s$qc_diagnostics
  if(!is.null(d)) {
    R$sec("Dataset",rep_tab(data.frame(metric=c("Cells","Genes","Expressed genes","Zero entries (%)","Empty cells"),
      value=c(d$dataset$cells,d$dataset$genes,d$dataset$expressed_genes,d$dataset$matrix_zero_pct,d$dataset$zero_cells))))
    R$sec("Depth, complexity and mitochondrial fraction",paste0(R$fig(qc_depth_plot(s),"UMI counts against detected genes per cell, coloured by QC flag.",9,5.5),
      R$fig(qc_mito_depth_plot(s),"Mitochondrial read fraction against depth.",9,5.5),R$fig(qc_flag_plot(s),"Cells flagged by each QC metric.",9,5)))
    if(!is.null(d$cell_cycle)) R$sec("Cell cycle",paste0("<p>",rep_esc(paste0(d$cell_cycle$overall$cycling_pct,"% of cells are in S or G2M (G1 ",d$cell_cycle$overall$G1_pct,"%, S ",d$cell_cycle$overall$S_pct,"%, G2M ",d$cell_cycle$overall$G2M_pct,"%).")),"</p>",
      R$fig(qc_cell_cycle_plot(s),"Cell-cycle phase per capture and S/G2M scores per cell (Seurat CellCycleScoring).",11,4.8),rep_tab(d$cell_cycle$by_group)))
    R$sec("Captures",paste0(R$fig(qc_capture_plot(s),"QC metrics per capture.",10,5.5),rep_tab(d$groups %||% data.frame())))
    R$sec("Thresholds and findings",paste0(rep_tab(d$thresholds %||% data.frame(),80),rep_tab(d$findings %||% data.frame(),40)))
    R$sec("Filtering sensitivity",paste0(R$fig(qc_sensitivity_plot(s),"Cells retained under alternative threshold choices.",9,5),rep_tab(d$sensitivity %||% data.frame(),40)))
  } else R$sec("QC diagnostics","<p>QC diagnostics were not run.</p>")
  if(!is.null(s$qc_applied)) R$sec("Applied QC plan",paste0(R$fig(qc_retention_plot(s),"Cells retained per capture under the applied plan.",9,5),
    rep_tab(s$qc_applied$summary$groups %||% data.frame()),rep_tab(s$qc_applied$cutoffs %||% data.frame(),60),rep_tab(s$qc_applied$summary$reasons %||% data.frame())))
  if(!is.null(s$qc_doublets)) R$sec("Doublet scores",R$fig(qc_doublet_plot(s),"scDblFinder doublet scores per capture.",9,5))
  if(!is.null(s$qc_post)) R$sec("Post-clustering QC",paste0(R$fig(qc_pc_plot(s),"Correlation of QC metrics with principal components.",9,5),rep_tab(s$qc_post$clusters %||% data.frame(),60)))
  {rf <- rf_report_html(s,R,"qc"); if(!is.null(rf)) R$sec("Selected figures",rf)}
  R$sec("Methods (QC)",paste0("<p>",esc(methods_text(s)$sections$`Quality control`),"</p>"))
  writeLines(rep_doc("BERLIN-LogiQC QC report",paste(s$source,"\u00b7",format(Sys.time(),tz="UTC",usetz=TRUE)),paste(R$html,collapse="")),path,useBytes=TRUE)
}

write_analysis_report_v2 <- function(s,path) {
  need(s,"clustered"); R <- rep_sections(); ai <- if(!is.null(s$reports$ai)) s$reports$ai$analysis else character()
  bf <- tryCatch(bio_findings(s),error=function(e) NULL)
  R$sec("Summary",rep_summary_html(c(if(!is.null(bf)) bf$text[1],analysis_summary_paragraphs(s)),ai,paste("an AI model",s$reports$ai$model %||% "")))
  if(!is.null(bf)) {b <- tryCatch(bf_report_html(s,R,bf),error=function(e) paste0("<p>Biological findings unavailable: ",esc(conditionMessage(e)),"</p>"))
    if(!is.null(b)) R$sec(paste0("Biological findings: ",bf$test," vs ",bf$reference),b)}
  k <- length(unique(s$object$seurat_clusters)); h <- tryCatch(harm_current(s),error=function(e) NULL)
  ump <- function(g,title) fp_plot(Seurat::DimPlot(s$object,reduction="umap",group.by=g,label=g=="seurat_clusters",repel=TRUE,pt.size=.5)+ggplot2::labs(title=title)+plot_style()+ggplot2::theme(aspect.ratio=1),s,group=g,reduction="umap")
  cond <- s$condition$design$condition_field
  R$sec("Clusters",paste0(R$fig(ump("seurat_clusters",(if(identical(s$clustering$active,"imported")) paste0("Imported clusters (",s$imported$cluster_col,")") else paste("Clusters at resolution",s$clustering$active))),"UMAP coloured by cluster.",8,7),
    if(!is.null(h)) R$fig(ump("harmonized_label","Harmonized annotation")+ggplot2::theme(legend.text=ggplot2::element_text(size=8)),"UMAP coloured by harmonized label.",11,7) else "",
    if(length(cond) && cond %in% names(s$object[[]])) R$fig(fp_plot(Seurat::DimPlot(s$object,reduction="umap",group.by="seurat_clusters",split.by=cond,label=TRUE,pt.size=.4)+ggplot2::labs(title=paste("Clusters by",cond))+plot_style()+ggplot2::theme(aspect.ratio=1),s,group="seurat_clusters",split=cond,reduction="umap"),
      paste("UMAP split by",cond,"."),5+3.5*length(unique(s$object[[cond]][,1])),5.5) else "",
    if(!is.null(s$clustering)) paste0(R$fig(cl_tree_plot(s),"Cluster tree across the kept resolutions.",9,6),R$fig(cl_umap_grid(s)+ggplot2::theme(aspect.ratio=1),"UMAP at each kept resolution.",10,9)) else ""))
  if(!is.null(s$integration)) R$sec("Integration",R$fig(integration_umaps(s,"batch"),"UMAP before and after integration, coloured by batch.",11,5.5))
  if(!is.null(s$berlin$dotplot)) R$sec("Top markers per cluster",R$fig(be_dot_fig(s,"scaled",style="scpubr"),"Top upregulated markers per cluster (dot size: % detected; colour: z-scored mean expression).",be_dot_size(s)[["width"]],be_dot_size(s)[["height"]]))
  if(!is.null(h)) {ge <- s$cell_annotation$harmonized$gene_evidence
    R$sec("Harmonized annotation",paste0(rep_tab(h[,intersect(c("cluster","n_cells","harmonized_label","confidence","identity_basis","state_basis","flags"),names(h))]),
      if(!is.null(ge)) paste0(R$fig(harm_gene_dotplot(s),"Genes supporting each cluster's label. Black ring: expected and supported; orange: expected but not supported.",harm_gene_dot_size(s)[["width"]],harm_gene_dot_size(s)[["height"]]),
        if(!identical(ge$split,"none")) R$fig(harm_gene_dotplot_split(s),paste("Same genes split by",ge$split,"."),harm_gene_dot_size(s,TRUE)[["width"]],harm_gene_dot_size(s,TRUE)[["height"]]) else "",
        rep_tab(ge$summary)) else ""))}
  L <- s$cell_annotation$harmonized_levels
  if(length(L)) R$sec("Harmonized annotation at every resolution",paste0(R$fig(level_umap_grid(s),"Harmonized label per cluster at each kept resolution (columns harmonized_label_res_*).",16,6*ceiling(length(L)/2)),rep_tab(level_summary(s),200)))
  if(!is.null(s$programs)) R$sec("Functional programs",R$fig(prog_heatmap(s),"Functional program scores (UCell), z-scored across clusters; \u2605 marks each cluster's prioritized program.",10,2.5+0.4*k))
  if(!is.null(s$tam)) R$sec("Macrophage subtypes",R$fig(tam_plot(s),"Tumour-associated macrophage subtypes (Ma et al. 2022) per macrophage-like cluster.",9,5))
  z <- s$condition$composition
  if(!is.null(z)) R$sec("Composition",paste0(R$fig(cmp_composition_plot(s,"bars"),"Cluster proportions per replicate/condition.",max(7,2+.7*length(unique(z$table$bar))),5.5),rep_tab(z$stats %||% data.frame())))
  x <- s$condition$diffexp
  if(!is.null(x)) {sm <- x$summary; top <- head(sm$group[order(-(sm$up_in_test+sm$down_in_test))],4)
    R$sec("Differential expression between conditions",paste0("<p>",esc(x$caveat %||% ""),"</p>",rep_tab(sm),
      paste(vapply(top,function(g) R$fig(cmp_volcano(s,g),paste0("Volcano plot, ",cmp_group_title(x,g),"."),7,5.5),""),collapse="")))}
  if(!is.null(s$feature)) R$sec("Genes on UMAP",R$fig(feature_plot(s),paste("Expression of",paste(s$feature$genes %||% s$feature$gene,collapse=", "),"."),3.6*min(3,length(s$feature$genes %||% 1))+.4,3.4*ceiling(length(s$feature$genes %||% 1)/3)+.2))
  if(!is.null(s$gsea$results) && nrow(gsea_all(s))) {de <- s$gsea$de
    R$sec(paste0("Gene set enrichment (",de$test," vs ",de$reference,")"),paste0(paste0("<p>",esc(tryCatch(gsea_summary_text(s),error=function(e) "")),"</p>",collapse=""),
      rep_tab(de$summary),R$fig(gsea_fig_dot(s,top=25),"GSEA per cell type: colour = NES (positive = higher in the test condition), size = \u2212log10 FDR, black ring = FDR < 0.05.",
        gsea_dot_size(s,NULL,25)[["width"]],gsea_dot_size(s,NULL,25)[["height"]]),rep_tab(gsea_summary_table(s)),
      rep_tab(utils::head({x <- gsea_all(s); x <- x[order(x$FDR,-abs(x$NES)),c("cell_type","pathway","set_size","NES","pval","FDR","leading_edge_n")]; x},40))))}
  cc <- s$cellchat
  if(!is.null(cc)) {
    pw <- cc_pathway_table(cc$all); top <- utils::head(pw$pathway,1)
    R$sec("Cell\u2013cell communication (CellChat)",paste0(
      paste0("<p>",esc(tryCatch(cc_summary_text(s),error=function(e) "")),"</p>",collapse=""),
      R$fig(cc_fig_lr_dot(s,"all",25,NULL,!is.null(cc$by)),"Ligands (top) and receptor subunits (bottom) of the 25 strongest L\u2013R pairs per cell type; size = % detected, colour = z-scored mean expression, black ring = used in a significant link.",
        cc_lr_dot_size(s,"all",25,NULL,!is.null(cc$by))[["width"]],cc_lr_dot_size(s,"all",25,NULL,!is.null(cc$by))[["height"]]),
      rep_tab(utils::head(cc_lr_expr_table(s,"all",25),40)),
      R$figd(cc_fig_circle(s),"Number (left) and summed strength (right) of significant interactions between cell types; node size = cells.",11,5.5),
      R$figd(cc_fig_heatmap(s),"Interaction strength from sender (rows) to receiver (columns).",cc_fig_size(s,"heatmap")[["width"]],cc_fig_size(s,"heatmap")[["height"]]),
      R$fig(cc_fig_role_scatter(s),"Outgoing and incoming interaction strength of each cell type.",7,6),
      R$figd(cc_fig_role_heatmap(s),"Relative outgoing and incoming strength of each pathway per cell type.",12,cc_fig_size(s,"role")[["height"]]),
      if(length(top)) R$figd(cc_fig_pathway(s,top,"circle"),paste("Strongest pathway,",top,"."),9,6.5) else "",
      rep_tab(utils::head(pw,25)),rep_tab(utils::head(cc_lr_table(cc$all)[,c("source","target","interaction","prob","pval","pathway")],30)),
      if(!is.null(cc$merged)) paste0("<h3>",esc(paste("Comparison:",paste(names(cc$by),collapse=" vs "))),"</h3>",rep_tab(cc_compare_table(cc)),
        R$figd(cc_fig_diff_circle(s),paste0("Change in number and strength of interactions, ",names(cc$by)[2]," vs ",names(cc$by)[1],"."),11,5.5),
        R$fig(cc_fig_flow(s),"Information flow per pathway in each condition (paired Wilcoxon test; coloured pathway names differ significantly).",12,cc_fig_size(s,"flow")[["height"]]),
        rep_tab(cc_flow_table(cc) %||% data.frame(),40)) else ""))
  }
  {rf <- rf_report_html(s,R,"analysis"); if(!is.null(rf)) R$sec("Selected figures",rf)}
  m <- methods_text(s); R$sec("Methods",paste0(paste0("<p><b>",esc(names(m$sections)),".</b> ",esc(unlist(m$sections)),"</p>",collapse=""),"<h3>References</h3><ol>",paste0("<li>",esc(m$refs),"</li>",collapse=""),"</ol>"))
  writeLines(rep_doc("BERLIN-LogiQC analysis report",paste(s$source,"\u00b7",format(Sys.time(),tz="UTC",usetz=TRUE)),paste(R$html,collapse="")),path,useBytes=TRUE)
}
write_methods_file <- function(s,path,format=c("md","html")) {
  format <- match.arg(format); m <- methods_text(s)
  if(format=="md") writeLines(methods_markdown(m),path,useBytes=TRUE) else
    writeLines(rep_doc("Methods","Generated by BERLIN-LogiQC from the parameters used in this session",paste0("<section>",methods_html(m),"</section>")),path,useBytes=TRUE)
}
