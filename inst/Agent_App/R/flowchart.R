# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Analysis flowchart: one box per analysis step that was actually run (in order), with the program and version, key
# parameters, the user's inputs and decisions (separate boxes on the right), who ran the step (user / agent / Autopilot)
# and when (from the audit log). Built from the session state and audit log; nothing is sent anywhere.

flow_who <- function(o) {o <- unique(o[!is.na(o)]); if(!length(o)) return(NA_character_)
  w <- c(manual="user",agent="agent",survey="Autopilot",autopilot="Autopilot",replay="replay",test="test"); v <- unique(ifelse(o %in% names(w),w[o],o)); paste(v,collapse=" + ")}
flow_audit <- function(s,tools) {
  a <- Filter(function(e) e$tool %in% tools && identical(e$status,"OK"),s$audit %||% list())
  if(!length(a)) return(list(time=NA_character_,who=NA_character_,n=0L))
  t <- vapply(a,function(e) e$time %||% NA_character_,"")
  tt <- suppressWarnings(as.POSIXct(t,tz="UTC")); last <- if(all(is.na(tt))) NA else max(tt,na.rm=TRUE)
  list(time=if(is.na(last)) NA_character_ else format(last,"%Y-%m-%d %H:%M",tz=Sys.timezone() %||% "UTC"),who=flow_who(vapply(a,function(e) e$origin %||% NA_character_,"")),n=length(a))
}
flow_pkg <- function(p) {v <- rep_pkg(p); if(is.na(v)) p else paste0(p," ",v)}

# The steps, each: stage, title, program, params (character), inputs (user inputs/decisions), audit tools.
flow_steps <- function(s) {
  need(s,"loaded"); st <- list(); add <- function(...) st[[length(st)+1L]] <<- list(...)
  sp <- tryCatch(lineage_species(s),error=function(e) "unknown"); ctx <- tryCatch(ann_context(s),error=function(e) list()); pc <- s$playbook$context %||% list()
  qd <- s$qc_diagnostics; n0 <- if(!is.null(qd)) qd$dataset$cells else ncol(s$raw %||% s$object); g0 <- if(!is.null(qd)) qd$dataset$genes else nrow(s$raw %||% s$object)
  inp <- c(if(!is.null(s$upload_name)) paste0("File: ",s$upload_name) else paste0("Source: ",s$source %||% "dataset"),
    if(!is.null(pc$tissue) && !pc$tissue %in% c("","unknown")) paste0("Tissue: ",pc$tissue),
    if(!is.null(ctx$specimen) && !ctx$specimen %in% c("","unknown")) paste0("Specimen: ",ctx$specimen),
    if(!is.null(ctx$enrichment) && !ctx$enrichment %in% c("","unknown","none")) paste0("Sorted population: ",ctx$enrichment),
    if(nzchar(pc$question %||% "")) paste0("Question: ",pc$question))
  add(stage="Input",title="Input data",program=paste0("R ",R.version$major,".",R.version$minor,"; ",flow_pkg("Seurat")),
    params=c(paste0(rep_fmt(n0,0)," cells \u00d7 ",rep_fmt(g0,0)," genes"),paste0("Species: ",sp),
      if(!is.null(s$qc_config$group_field) && !s$qc_config$group_field %in% c("","none")) paste0("Captures: '",s$qc_config$group_field,"'")),
    inputs=inp,tools=c("load","load_data","attach_metadata","propose_study_context","save_study_context"))
  if(!is.null(s$imported)) add(stage="Input",title="Imported existing analysis",program="Seurat object (pre-processed)",
    params=c(paste0("Embeddings: ",paste(s$imported$reductions,collapse=", ")),paste0("Clusters: '",s$imported$cluster_col,"' (",s$imported$n_clusters,")"),
      if(length(s$imported$annotation_cols)) paste0("Annotations: ",paste(s$imported$annotation_cols,collapse=", ")),
      if(!is.null(s$imported$qc)) paste0("Quick QC by '",s$imported$qc$group_col,"': ",length(s$imported$qc$flagged)," of ",nrow(s$imported$qc$table)," groups flagged")),
    inputs="QC, normalization and clustering not rerun",tools=c("import_existing_analysis","quick_qc_by_group"))
  if(!is.null(s$subset)) add(stage="Input",title="Cell subset",program="BERLIN subset builder",
    params=c(vapply(s$subset$history,function(h) paste0(h$text," (",rep_fmt(h$n_kept,0)," of ",rep_fmt(h$n_before,0)," cells)"),"")),
    inputs="Rules set by the researcher",tools=c("subset_cells","preview_subset"))
  if(!is.null(qd) || !is.null(s$qc_applied)) {
    qa <- s$qc_applied; cut <- qa$cutoffs; mets <- if(!is.null(cut) && nrow(cut)) unique(rep_metric_name(unique(paste(cut$metric,cut$direction)))) else character()
    add(stage="QC",title="Quality control",program=paste(c("BERLIN QC playbook",if(!is.null(s$qc_doublets)) flow_pkg("scDblFinder"),if(!is.null(qd$cell_cycle)) "Seurat CellCycleScoring"),collapse="; "),
      params=c(if(!is.null(qa)) paste0(if(identical(qa$summary$mode,"adaptive")) paste0("Adaptive thresholds (",qd$mad_k %||% 3," MAD per capture)") else "Fixed thresholds",
          if(length(mets)) paste0(" on ",paste(mets,collapse=", ")) else ""),
        if(!is.null(qa)) paste0("Kept ",rep_fmt(qa$summary$retained,0)," of ",rep_fmt(qa$summary$before,0)," cells (",qa$summary$retained_pct,"%)") else "No cells removed",
        if(!is.null(s$qc_doublets)) paste0("Doublets scored per capture",if(isTRUE(qa$summary$remove_predicted_doublets)) "; predicted doublets removed" else ""),
        if(!is.null(qd$cell_cycle)) paste0("Cell cycle scored: ",tryCatch(paste0(round(100*mean(qd$cell_cycle$cells$Phase!="G1",na.rm=TRUE),1),"% cycling"),error=function(e) "S/G2M scores"))),
      inputs=c(if(!is.null(qa)) paste0("QC plan ",if(grepl("agent|Autopilot",flow_audit(s,c("apply_qc_preview","apply_qc","approve_qc_plan"))$who %||% "")) "applied" else "approved",
        " (",flow_audit(s,c("apply_qc_preview","apply_qc","approve_qc_plan"))$who %||% "user",")")),
      tools=c("qc_diagnose","preview_qc_adaptive","preview_qc","apply_qc_preview","apply_qc","run_doublets","approve_qc_plan"))
  }
  n <- s$norm
  if(!is.null(n)) {
    add(stage="Normalize",title="Normalization",program=if(identical(n$method,"sct")) paste0(flow_pkg("Seurat")," SCTransform; ",flow_pkg("sctransform")) else paste0(flow_pkg("Seurat")," LogNormalize"),
      params=c(if(identical(n$method,"sct")) paste0("vst.flavor v2, ",n$nfeatures %||% 3000," variable features") else paste0("Scale factor ",rep_fmt(n$scale_factor %||% 1e4,0),", ",n$nfeatures %||% 2000," variable features"),
        if(length(n$regress)) paste0("Regressed: ",paste(n$regress,collapse=", ")) else "No covariates regressed","Log-normalized RNA kept for markers / DE"),
      inputs=c(if(length(n$regress)) paste0("Chose to regress ",paste(n$regress,collapse=", "))),tools=c("normalize"))
    if(!identical(n$batch_field %||% "none","none"))
      add(stage="Integrate",title="Integration",program=switch(n$integration %||% "cca",harmony=flow_pkg("harmony"),cca="Seurat CCA anchors",rpca="Seurat RPCA anchors",n$integration),
        params=c(paste0("Batch: '",paste(c(n$batch_field,n$harmony_vars[n$harmony_vars!="none"]),collapse="', '"),"'"),"Clustering and UMAP on the integrated space"),
        inputs=c(paste0("Integrated across '",n$batch_field,"'")),tools=c("normalize","integrate"))
  }
  cl <- s$clustering
  if(!is.null(cl)) {
    pa <- rep_audit_args(s,"pca"); ca <- rep_audit_args(s,"cluster_umap")
    add(stage="Cluster",title="Dimensionality reduction & clustering",program=paste0(flow_pkg("Seurat")," (PCA, SNN graph, Louvain, UMAP)"),
      params=c(paste0(pa$npcs %||% 30," PCs; ",ca$k %||% 20," neighbours; ",cl$dims %||% ca$dims %||% 20," dims"),
        paste0("Resolutions ",paste(cl$levels,collapse=", ")),paste0("Active: ",cl$active," (",length(unique(s$object$seurat_clusters))," clusters)")),
      inputs=c(paste0("Resolution ",cl$active," used downstream")),tools=c("pca","cluster_umap","set_cluster_level","build_cluster_levels"))
  }
  if(!is.null(s$markers)) {ma <- rep_audit_args(s,"find_markers")
    add(stage="Markers",title="Cluster marker genes",program=paste0(flow_pkg("Seurat")," FindMarkers",if(requireNamespace("presto",quietly=TRUE)) " (presto)" else ""),
      params=c(paste0("Wilcoxon, each cluster vs rest; min.pct ",ma$min_pct %||% 0.1,", log2FC \u2265 ",ma$logfc %||% 0.25),"Bonferroni-adjusted p < 0.05"),
      inputs=character(),tools=c("find_markers","run_cluster_level_markers"))}
  runs <- s$reference$runs %||% list(); meth <- unique(vapply(runs,function(r) r$method,""))
  if(length(meth) || !is.null(s$cell_annotation$harmonized) || !is.null(s$cell_annotation$ranking)) {
    h <- s$cell_annotation$harmonized; rv <- s$cell_annotation$reviews %||% list()
    refs <- unique(unlist(lapply(runs,function(r) if(grepl("SingleR",r$method)) r$reference)))
    add(stage="Annotate",title="Cell-type annotation",program=paste(c(if("scFlowGate" %in% meth) {sv <- sub(" \\(bundled copy\\)","",sfg_version(Filter(function(r) identical(r$method,"scFlowGate"),s$reference$runs %||% list())[[1]]$provenance$source %||% "")); if(is.na(sv)) "scFlowGate" else paste("scFlowGate",sv)},if(any(grepl("SingleR",meth))) flow_pkg("SingleR"),
        if(any(grepl("scGate",meth))) flow_pkg("scGate"),if(!is.null(s$cell_annotation$ranking)) "marker panels",if(!is.null(s$programs)) flow_pkg("UCell")),collapse="; "),
      params=c(if(length(refs)) paste0("SingleR references: ",paste(refs,collapse=", ")),
        if(!is.null(h)) paste0("Harmonized identity \u00b7 state (",h$source %||% "rules",")"),
        if(!is.null(s$programs)) paste0(length(s$programs$genes)," functional programs scored"),
        if(length(s$cell_annotation$harmonized_levels)) paste0("Annotated at ",length(s$cell_annotation$harmonized_levels)+1L," resolutions")),
      inputs=c(if(isTRUE(s$cell_annotation$context$confirmed)) paste0("Annotation context confirmed",if(!is.null(ctx$enrichment) && !ctx$enrichment %in% c("","none","unknown")) paste0(" (sort: ",ctx$enrichment,")") else ""),
        if(length(rv)) paste0(length(rv)," cluster decision(s): ",sum(vapply(rv,function(r) r$decision %in% c("approve","approve_exception"),TRUE))," approved, ",
          sum(vapply(rv,function(r) identical(r$decision,"unassigned"),TRUE))," unassigned"),
        if(length(rv) && any(nzchar(vapply(rv,function(r) r$user_note %||% "",""))) ) "Notes recorded with decisions"),
      tools=c("run_scflowgate","run_singler","run_scgate","run_azimuth","rank_cell_identities","harmonize_annotation","harmonize_all_levels","score_functional_programs",
        "review_cluster","consolidate_annotation","agent_annotate_markers","stage_harmonized"))
  }
  d <- s$condition$design; x <- s$condition$diffexp; z <- s$condition$composition
  if(!is.null(d) && (!is.null(x) || !is.null(z)))
    add(stage="Compare",title="Condition comparison",program=paste(c(if(identical(x$method,"pseudobulk")) flow_pkg("edgeR") else if(!is.null(x)) "Seurat FindMarkers (Wilcoxon)",
        if(!is.null(z)) "propeller-style test"),collapse="; "),
      params=c(paste0(d$test," vs ",d$reference," ('",d$condition_field,"')"),if(!identical(d$replicate_field %||% "none","none")) paste0("Replicates: '",d$replicate_field,"'"),
        if(!is.null(x)) paste0(if(identical(x$method,"pseudobulk")) "Pseudobulk QL test" else "Wilcoxon"," per ",rep_group_word(x),"; FDR < ",x$fdr,", |log2FC| \u2265 ",x$min_log2fc),
        if(!is.null(z)) "Composition across replicates"),
      inputs=c(paste0("Design: test ",d$test,", reference ",d$reference)),tools=c("set_condition_design","run_condition_de","run_composition"))
  g <- s$gsea
  if(!is.null(g$de)) {r <- g$results
    add(stage="GSEA",title="Gene set enrichment (GSEA)",program=paste(c("Seurat FindMarkers (Wilcoxon, all genes)",if(!is.null(r)) paste0("fgsea ",r$version)),collapse="; "),
      params=c(paste0(g$de$test," vs ",g$de$reference," per cell type ('",g$de$group_by,"'); min ",g$de$min_cells," cells"),
        if(!is.null(r)) "Rank: \u2212log10(p) \u00d7 sign(log2FC)",
        if(!is.null(r)) paste0(format(length(r$sets),big.mark=",")," gene sets",if(length(r$collections)) paste0(" (",paste(r$collections,collapse="; "),")") else "","; size ",r$min_size,"\u2013",r$max_size)),
      inputs=c(if(!is.null(r) && length(r$pathways)) paste0(length(r$pathways)," pathway(s) chosen by the user"),if(!is.null(r)) paste0(length(r$tables)," cell type(s) selected")),
      tools=c("run_gsea_de","run_gsea"))}
  cc <- s$cellchat
  if(!is.null(cc))
    add(stage="CellChat",title="Cell\u2013cell communication",program=paste0("CellChat ",cc$version),
      params=c(paste0(length(cc$levels)," cell types from '",cc$group_by,"' (\u2265 ",cc$min_cells," cells)"),paste0(cc$species," CellChatDB: ",paste(cc$categories,collapse=", ")),
        paste0(cc$method,", ",cc$nboot," permutations, p < 0.05"),if(!is.null(cc$by)) paste0("Compared: ",paste(names(cc$by),collapse=" vs "))),
      inputs=character(),tools=c("run_cellchat"))
  if(!is.null(s$connectivity))
    add(stage="CellChat",title="Quick ligand\u2013receptor screen",program="BERLIN curated pairs",params=c(paste0("Grouped by '",s$connectivity$group_by %||% "clusters","'"),"Descriptive scores; no statistics"),
      inputs=character(),tools=c("screen_connectivity"))
  for(i in seq_along(st)) {a <- flow_audit(s,st[[i]]$tools); st[[i]]$time <- a$time; st[[i]]$who <- a$who}
  if(length(st) && is.na(st[[1]]$time) && !is.null(s$loaded_at)) {t <- suppressWarnings(as.POSIXct(s$loaded_at,tz="UTC"))
    if(!is.na(t)) {st[[1]]$time <- format(t,"%Y-%m-%d %H:%M",tz=Sys.timezone() %||% "UTC"); st[[1]]$who <- "user"}}
  st
}

flow_colors <- c(Input="#4F7CAC",QC="#C9772B",Normalize="#5E9C76",Integrate="#3F8F8A",Cluster="#7A68A6",Markers="#B0567A",Annotate="#2F6E85",
  Compare="#A0613D",GSEA="#5A7D2B",CellChat="#8A5A9E")

# Draw the flowchart (ggplot). Units are inches so the figure keeps its proportions at any export size.
flow_plot <- function(s,steps=flow_steps(s),when=Sys.time()) {
  wrap <- function(x,w) unlist(lapply(x,function(t) strwrap(t,w)))
  lh <- .19; pad <- .12; head_h <- .34; gap <- .34; mw <- 6.3; ux <- mw+.55; uw <- 3.9
  boxes <- list(); y <- 0
  for(i in seq_along(steps)) {st <- steps[[i]]
    body <- c(wrap(paste0("Program: ",st$program),88),wrap(st$params,88)); inp <- wrap(st$inputs,50)
    h <- max(head_h+pad*2+lh*length(body),if(length(inp)) .3+pad*2+lh*length(inp) else 0)
    boxes[[i]] <- list(top=y,h=h,body=body,inp=inp,st=st); y <- y-h-gap}
  rect <- do.call(rbind,lapply(seq_along(boxes),function(i) {b <- boxes[[i]]
    data.frame(i=i,xmin=0,xmax=mw,ymin=b$top-b$h,ymax=b$top,stage=b$st$stage)}))
  hdr <- do.call(rbind,lapply(seq_along(boxes),function(i) {b <- boxes[[i]]; data.frame(xmin=0,xmax=mw,ymin=b$top-head_h,ymax=b$top,stage=b$st$stage)}))
  ttl <- do.call(rbind,lapply(seq_along(boxes),function(i) {b <- boxes[[i]]; data.frame(x=.12,y=b$top-head_h/2,lab=paste0(i,". ",b$st$title))}))
  meta <- do.call(rbind,lapply(seq_along(boxes),function(i) {b <- boxes[[i]]
    data.frame(x=mw-.12,y=b$top-head_h/2,lab=paste(c(if(!is.na(b$st$who)) paste0("by ",b$st$who),if(!is.na(b$st$time)) b$st$time),collapse="  \u00b7  "))}))
  txt <- do.call(rbind,lapply(seq_along(boxes),function(i) {b <- boxes[[i]]; if(!length(b$body)) return(NULL)
    data.frame(x=.16,y=b$top-head_h-pad-lh*(seq_along(b$body)-.5),lab=b$body,bold=startsWith(b$body,"Program: "))}))
  ub <- do.call(rbind,lapply(seq_along(boxes),function(i) {b <- boxes[[i]]; if(!length(b$inp)) return(NULL)
    hh <- .3+pad*2+lh*length(b$inp); data.frame(xmin=ux,xmax=ux+uw,ymin=b$top-hh,ymax=b$top,yc=b$top-min(b$h,hh)/2)}))
  ut <- do.call(rbind,lapply(seq_along(boxes),function(i) {b <- boxes[[i]]; if(!length(b$inp)) return(NULL)
    data.frame(x=ux+.14,y=c(b$top-.2,b$top-.3-pad-lh*(seq_along(b$inp)-.5)),lab=c("User input / decision",b$inp),bold=c(TRUE,rep(FALSE,length(b$inp))))}))
  arr <- if(length(boxes)>1) data.frame(x=mw/2,y=vapply(boxes[-length(boxes)],function(b) b$top-b$h,1)-.02,yend=vapply(boxes[-1],function(b) b$top,1)+.03) else NULL
  stages <- unique(vapply(steps,function(z) z$stage,"")); col <- flow_colors[stages]; col[is.na(col)] <- "#607D8B"; names(col) <- stages
  p <- ggplot2::ggplot()+
    ggplot2::geom_rect(data=rect,ggplot2::aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax),fill="white",colour="#9AA9AE",linewidth=.4)+
    ggplot2::geom_rect(data=hdr,ggplot2::aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=stage),colour=NA)+
    ggplot2::scale_fill_manual(values=col,guide="none")+
    ggplot2::geom_text(data=ttl,ggplot2::aes(x,y,label=lab),hjust=0,colour="white",fontface="bold",size=3.6)+
    ggplot2::geom_text(data=meta,ggplot2::aes(x,y,label=lab),hjust=1,colour="white",size=2.7)
  if(!is.null(txt)) p <- p+ggplot2::geom_text(data=txt,ggplot2::aes(x,y,label=lab,fontface=ifelse(bold,"bold","plain")),hjust=0,size=2.95,colour="#22343A")
  if(!is.null(arr)) p <- p+ggplot2::geom_segment(data=arr,ggplot2::aes(x=x,xend=x,y=y,yend=yend),arrow=grid::arrow(length=grid::unit(.09,"in"),type="closed"),colour="#5E6E73",linewidth=.6)
  if(!is.null(ub)) p <- p+ggplot2::geom_segment(data=ub,ggplot2::aes(x=mw,xend=ux,y=yc,yend=yc),linetype=2,colour="#E08A2E",linewidth=.45)+
    ggplot2::geom_rect(data=ub,ggplot2::aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax),fill="#FFF4E5",colour="#E08A2E",linewidth=.45)+
    ggplot2::geom_text(data=ut,ggplot2::aes(x,y,label=lab,fontface=ifelse(bold,"bold","plain")),hjust=0,size=2.85,colour="#5B3A12")
  ds <- if(!is.null(s$upload_name)) s$upload_name else s$source %||% "dataset"
  p+ggplot2::coord_fixed(xlim=c(-.05,ux+uw+.05),ylim=c(y+gap-.05,.05),expand=FALSE)+
    ggplot2::labs(title=paste0("Analysis workflow \u2014 ",ds),
      subtitle=paste0("Generated ",format(when,"%Y-%m-%d %H:%M %Z")," \u00b7 BERLIN-LogiQC \u00b7 R ",R.version$major,".",R.version$minor," \u00b7 ",flow_pkg("Seurat"),
        " \u00b7 ",length(steps)," steps"))+
    ggplot2::theme_void(base_size=11)+ggplot2::theme(plot.title=ggplot2::element_text(face="bold",size=13),plot.subtitle=ggplot2::element_text(colour="#55666B",size=9.5),
      plot.margin=ggplot2::margin(10,10,10,10),plot.background=ggplot2::element_rect(fill="white",colour=NA))
}
flow_size <- function(s,steps=flow_steps(s)) {
  h <- sum(vapply(steps,function(st) {nb <- length(c(strwrap(paste0("Program: ",st$program),88),unlist(lapply(st$params,strwrap,88))))
    ni <- length(unlist(lapply(st$inputs,strwrap,50))); max(.34+.24+.19*nb,if(ni) .3+.24+.19*ni else 0)},1))+.34*(length(steps)-1)
  c(width=10.9,height=max(4,h+1.1))
}

# Figure legend summarising the flowchart (fixed rules, no model).
flow_legend <- function(s,steps=flow_steps(s),when=Sys.time()) {
  who <- unique(unlist(strsplit(stats::na.omit(vapply(steps,function(z) z$who,"")),"\\s*\\+\\s*")))
  ni <- sum(vapply(steps,function(z) length(z$inputs)>0,TRUE)); t <- stats::na.omit(vapply(steps,function(z) z$time,""))
  qa <- s$qc_applied; cl <- s$clustering
  key <- c(if(!is.null(qa)) paste0(rep_fmt(qa$summary$retained,0)," of ",rep_fmt(qa$summary$before,0)," cells passed QC"),
    if(!is.null(cl)) paste0(length(unique(s$object$seurat_clusters))," clusters at resolution ",cl$active),
    if(!is.null(s$cell_annotation$harmonized)) paste0(length(unique(stats::na.omit(s$object$harmonized_label %||% character())))," harmonized cell types"),
    if(!is.null(s$condition$design)) paste0("comparison ",s$condition$design$test," vs ",s$condition$design$reference))
  paste0("Analysis workflow. The flowchart lists, in order, ",if(length(steps)==1) "the analysis step" else paste0("the ",length(steps)," analysis steps")," performed in this BERLIN-LogiQC session",
    if(length(t)) {if(min(t)==max(t)) paste0(" at ",min(t)) else paste0(" between ",min(t)," and ",max(t))} else "","; it was generated on ",format(when,"%Y-%m-%d at %H:%M %Z"),". ",
    "Each box gives the step, the program and version used and its key parameters; the coloured header shows who ran the step (",if(length(who)) paste(who,collapse=", ") else "not recorded",
    ") and when it was last run, taken from the session's audit log. Orange boxes on the right show the inputs and decisions supplied by the user (",ni," step",if(ni!=1) "s",
    "), such as the study context, the QC plan approval, the comparison design and annotation decisions. Arrows show the order of the steps; each step uses the output of the one before it.",
    if(length(key)) paste0(" Key outcomes: ",paste(key,collapse="; "),".") else "",
    " Parameters are those of the most recent run of each step. Steps not run in this session are not shown.")
}

# Stand-alone HTML report: flowchart (SVG, scales without loss), legend and a step table.
write_flowchart_report <- function(s,file,when=Sys.time()) {
  steps <- flow_steps(s); sz <- flow_size(s,steps); svg <- tempfile(fileext=".svg"); on.exit(unlink(svg),add=TRUE)
  fig_write(list(q=quote(flow_plot(s,steps,when)),env=environment()),svg,"svg",sz[["width"]],sz[["height"]],300)
  svg_txt <- paste(readLines(svg,warn=FALSE),collapse="\n"); svg_txt <- sub("^<\\?xml[^>]*>\\s*","",svg_txt)
  tab <- data.frame(Step=seq_along(steps),Analysis=vapply(steps,function(z) z$title,""),Program=vapply(steps,function(z) z$program,""),
    `Key parameters`=vapply(steps,function(z) paste(z$params,collapse="; "),""),`User input`=vapply(steps,function(z) paste(z$inputs,collapse="; "),""),
    `Run by`=vapply(steps,function(z) z$who %||% "",""),`Last run`=vapply(steps,function(z) z$time %||% "",""),check.names=FALSE)
  html <- paste0('<!doctype html><html><head><meta charset="utf-8"><title>BERLIN-LogiQC analysis workflow</title><style>',
    'body{font-family:-apple-system,Segoe UI,Helvetica,Arial,sans-serif;color:#1f2d33;max-width:1150px;margin:24px auto;padding:0 16px}',
    'h1{font-size:22px;margin:0 0 4px}.sub{color:#5a6b70;margin-bottom:16px}.fig svg{width:100%;height:auto;border:1px solid #e3e8ea}',
    '.legend{font-size:14px;line-height:1.5;margin:10px 0 24px}table{border-collapse:collapse;font-size:12.5px;width:100%}th,td{border:1px solid #d8e0e2;padding:4px 7px;vertical-align:top;text-align:left}',
    'th{background:#eef3f4}</style></head><body>',
    '<h1>Analysis workflow</h1><div class="sub">Generated ',esc(format(when,"%Y-%m-%d %H:%M %Z")),' \u00b7 ',esc(s$upload_name %||% s$source %||% "dataset"),'</div>',
    '<div class="fig">',svg_txt,'</div><p class="legend"><b>Figure.</b> ',esc(flow_legend(s,steps,when)),'</p><h2>Steps</h2>',html_table(tab,200),'</body></html>')
  writeLines(html,file,useBytes=TRUE); invisible(file)
}
