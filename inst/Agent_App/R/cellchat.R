# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Cell-cell communication with CellChat (Jin et al. 2021, Nat Commun; CellChat v2, Jin et al. 2025, Nat Protoc).
# Cells are grouped by the annotated cell types (harmonized_label by default, or any categorical column), so senders
# and receivers are cell types, not raw graph clusters. Ligand and receptor expression are taken from the log-normalized
# RNA assay. CellChat infers communication probabilities from the law of mass action with permutation p-values and
# includes multi-subunit receptors, co-stimulatory and co-inhibitory receptors and soluble agonists/antagonists.
# Optional: run separately per condition (e.g. KO vs WT) with the same cell-type groups and compare.
# Only aggregate tables (counts, strengths, pathway and L-R summaries) are returned to the agent; the CellChat objects
# stay in the session.

cc_available <- function() requireNamespace("CellChat",quietly=TRUE)
cc_install_hint <- paste0("CellChat is not installed. In R: install.packages(c('NMF','circlize','ggalluvial','sna','ggnetwork','svglite')); ",
  "BiocManager::install(c('ComplexHeatmap','BiocNeighbors')); remotes::install_github('jinworks/CellChat'). ",
  "Or run install_reference_optional.R, which includes it.")
cc_categories <- c("Secreted Signaling","ECM-Receptor","Cell-Cell Contact","Non-protein Signaling")

# Grouping columns, annotated cell types first.
cc_group_choices <- function(s) {
  if(is.null(s$object)) return(character())
  m <- s$object[[]]
  pref <- c("harmonized_label","final_cell_type","harmonized_identity","final_identity_program","functional_program")
  pref <- pref[pref %in% names(m)]
  other <- tryCatch(expr_group_fields(s),error=function(e) character())
  lev <- grep("^cluster_res_",names(m),value=TRUE)
  c(pref,"Clusters (active resolution)"="seurat_clusters",setdiff(c(lev,other),pref))
}
cc_default_group <- function(s) {
  if(is.null(s$object)) return("seurat_clusters")
  m <- s$object[[]]
  for(k in c("harmonized_label","final_cell_type","harmonized_identity")) if(k %in% names(m) && length(unique(stats::na.omit(m[[k]])))>=2) return(k)
  "seurat_clusters"
}

# One label per cell. short=TRUE keeps "identity · first program" of a harmonized label so figures stay readable.
cc_cell_labels <- function(s,group_by,min_cells=10,short=TRUE) {
  m <- s$object[[]]
  if(!group_by %in% names(m)) stop("Unknown grouping column: ",group_by)
  v <- as.character(m[[group_by]])
  if(identical(group_by,"seurat_clusters") || grepl("^cluster_res_",group_by)) v <- ifelse(is.na(v),NA,paste0("C",v))
  if(short) v <- trimws(sub("\\s*\\+.*$","",v))
  v[!nzchar(v) | v %in% c("Unassigned","not annotated","NA")] <- NA
  n <- table(v); small <- names(n)[n<min_cells]; v[v %in% small] <- NA
  if(length(unique(stats::na.omit(v)))<2) stop("Fewer than two cell groups with at least ",min_cells," cells in '",group_by,"'.")
  lev <- names(sort(table(v),decreasing=TRUE))
  structure(factor(v,levels=lev),dropped=small)
}

cc_db <- function(species,categories=cc_categories[1:3]) {
  db <- switch(species,mouse=CellChat::CellChatDB.mouse,human=CellChat::CellChatDB.human,
    stop("CellChat has databases for human and mouse; this dataset's species is ",species,"."))
  categories <- intersect(categories,unique(db$interaction$annotation))
  if(!length(categories)) stop("Choose at least one signaling category.")
  CellChat::subsetDB(db,search=categories,key="annotation",non_protein="Non-protein Signaling" %in% categories)
}

# The standard CellChat workflow on one set of cells.
cc_build <- function(data,labels,samples,db,type="triMean",trim=0.1,min_cells=10,nboot=100,seed=1L,quiet=TRUE) {
  meta <- data.frame(labels=labels,samples=factor(samples),row.names=colnames(data))
  run <- function() {
    x <- CellChat::createCellChat(object=data,meta=meta,group.by="labels")
    x@DB <- db
    x <- CellChat::subsetData(x)
    x <- CellChat::identifyOverExpressedGenes(x)
    x <- CellChat::identifyOverExpressedInteractions(x)
    x <- CellChat::computeCommunProb(x,type=type,trim=trim,population.size=FALSE,nboot=nboot,seed.use=seed)
    x <- CellChat::filterCommunication(x,min.cells=min_cells)
    x <- CellChat::computeCommunProbPathway(x)
    x <- CellChat::aggregateNet(x)
    CellChat::netAnalysis_computeCentrality(x,slot.name="netP")
  }
  if(quiet) {o <- utils::capture.output(x <- suppressMessages(suppressWarnings(run())),type="output"); x} else run()
}

run_cellchat <- function(s,group_by=NULL,min_cells=10,categories=cc_categories[1:3],split_by="none",method="triMean",
                         short_labels=TRUE,nboot=100,progress=NULL) {
  need(s,"clustered")
  if(!cc_available()) stop(cc_install_hint)
  group_by <- group_by %||% cc_default_group(s); if(identical(group_by,"auto")) group_by <- cc_default_group(s)
  t0 <- Sys.time(); pr <- function(v,m) if(is.function(progress)) progress(v,m)
  species <- lineage_species(s)
  lab <- cc_cell_labels(s,group_by,min_cells,short_labels)
  keep <- !is.na(lab); obj <- s$object
  data <- SeuratObject::LayerData(obj,assay="RNA",layer="data")[,keep,drop=FALSE]
  lab <- droplevels(lab[keep]); m <- obj[[]][keep,,drop=FALSE]
  samp <- if("sample" %in% names(m)) m$sample else if("orig.ident" %in% names(m)) m$orig.ident else rep("sample1",sum(keep))
  db <- cc_db(species,categories)
  type <- if(identical(method,"truncatedMean")) "truncatedMean" else "triMean"
  pr(.1,"CellChat: all cells")
  all <- cc_build(data,lab,samp,db,type=type,min_cells=min_cells,nboot=nboot)
  out <- list(all=all,group_by=group_by,levels=levels(lab),group_size=as.integer(table(lab)),dropped=attr(lab,"dropped"),
    species=species,categories=categories,method=type,min_cells=min_cells,nboot=nboot,short_labels=short_labels,
    n_cells=sum(keep),split_by="none",by=NULL,merged=NULL,version=as.character(utils::packageVersion("CellChat")))
  names(out$group_size) <- levels(lab)
  if(!identical(split_by,"none") && !is.null(split_by) && split_by %in% names(m)) {
    cond <- as.character(m[[split_by]]); d <- s$condition$design
    cl <- unique(stats::na.omit(cond))
    if(!is.null(d) && identical(d$condition_field,split_by) && all(c(d$reference,d$test) %in% cl)) cl <- c(d$reference,d$test)
    if(length(cl)<2) stop("'",split_by,"' has fewer than two groups.")
    if(length(cl)>4) stop("Compare at most 4 conditions at a time ('",split_by,"' has ",length(cl),").")
    by <- list()
    for(i in seq_along(cl)) {
      j <- which(cond==cl[i]); pr(.1+.7*i/length(cl),paste("CellChat:",cl[i]))
      lj <- lab[j]; nj <- table(lj); okg <- names(nj)[nj>=min_cells]
      jj <- j[as.character(lj) %in% okg]
      x <- cc_build(data[,jj,drop=FALSE],droplevels(lab[jj]),samp[jj],db,type=type,min_cells=min_cells,nboot=nboot)
      by[[cl[i]]] <- x
    }
    # Same cell-type groups in every condition (a group absent in one condition gets empty rows), then merge.
    by <- lapply(by,function(x) {if(!setequal(levels(x@idents),levels(lab))) x <- suppressMessages(CellChat::liftCellChat(x,group.new=levels(lab))); x})
    merged <- suppressMessages(suppressWarnings(CellChat::mergeCellChat(by,add.names=names(by))))
    out$by <- by; out$merged <- merged; out$split_by <- split_by; out$conditions <- names(by)
    out$condition_sizes <- vapply(by,function(x) length(x@idents),1L)
  }
  out$time_s <- round(as.numeric(difftime(Sys.time(),t0,units="secs")),1)
  s$cellchat <- out
  s
}

# ---- aggregate tables (safe to return to the agent) ----
cc_lr_table <- function(x,thresh=0.05) {
  d <- tryCatch(CellChat::subsetCommunication(x,thresh=thresh),error=function(e) NULL)
  if(is.null(d) || !nrow(d)) return(data.frame(source=character(),target=character(),ligand=character(),receptor=character(),prob=numeric(),pval=numeric(),pathway=character(),category=character()))
  d <- data.frame(source=as.character(d$source),target=as.character(d$target),ligand=d$ligand,receptor=d$receptor,
    interaction=d$interaction_name_2 %||% d$interaction_name,prob=d$prob,pval=d$pval,pathway=d$pathway_name,
    category=d$annotation %||% NA_character_,stringsAsFactors=FALSE)
  d[order(-d$prob),,drop=FALSE]
}
cc_pathway_table <- function(x) {
  p <- x@netP$prob; if(is.null(p) || !length(p)) return(data.frame(pathway=character(),strength=numeric()))
  w <- apply(p,3,sum); d <- data.frame(pathway=dimnames(p)[[3]],strength=as.numeric(w),stringsAsFactors=FALSE)
  d$n_links <- vapply(d$pathway,function(k) sum(p[,,k]>0),1L)
  d[order(-d$strength),,drop=FALSE]
}
cc_pair_table <- function(x) {
  cnt <- x@net$count; w <- x@net$weight
  g <- expand.grid(source=rownames(cnt),target=colnames(cnt),stringsAsFactors=FALSE)
  g$n_interactions <- as.integer(cnt[cbind(g$source,g$target)]); g$strength <- as.numeric(w[cbind(g$source,g$target)])
  g[order(-g$strength),,drop=FALSE]
}
cc_role_table <- function(x) {
  ce <- x@netP$centr; if(!length(ce)) return(NULL)
  out <- do.call(rbind,lapply(names(ce),function(p) {c<-ce[[p]]; data.frame(pathway=p,group=names(c$outdeg),outgoing=c$outdeg,incoming=c$indeg,stringsAsFactors=FALSE)}))
  agg <- stats::aggregate(cbind(outgoing,incoming)~group,out,sum); agg[order(-(agg$outgoing+agg$incoming)),,drop=FALSE]
}
# Information flow per pathway and condition, with the Wilcoxon test CellChat's rankNet uses.
cc_flow_table <- function(cc) {
  if(is.null(cc$merged)) return(NULL)
  d <- tryCatch(suppressMessages(CellChat::rankNet(cc$merged,mode="comparison",comparison=seq_along(cc$by),stacked=FALSE,do.stat=length(cc$by)==2,return.data=TRUE)),error=function(e) NULL)
  if(is.null(d)) return(NULL)
  sig <- d$signaling.contribution; if(is.null(sig)) return(NULL)
  out <- stats::reshape(sig[,c("name","contribution","group")],idvar="name",timevar="group",direction="wide")
  names(out) <- sub("^contribution\\.","flow_",names(out)); names(out)[1] <- "pathway"
  if(!is.null(sig$pvalues)) out$pvalue <- sig$pvalues[match(out$pathway,sig$name)]
  out
}
cc_compare_table <- function(cc) {
  if(is.null(cc$by)) return(NULL)
  data.frame(condition=names(cc$by),cells=cc$condition_sizes,
    n_interactions=vapply(cc$by,function(x) sum(x@net$count),1),strength=vapply(cc$by,function(x) sum(x@net$weight),1),
    n_pathways=vapply(cc$by,function(x) length(x@netP$pathways),1L),row.names=NULL)
}
cc_summary <- function(s,n=15) {
  cc <- s$cellchat; if(is.null(cc)) stop("Run CellChat first.")
  x <- cc$all; lr <- cc_lr_table(x)
  list(method=paste0("CellChat ",cc$version," (",cc$method,", ",cc$nboot," permutations), ",cc$species," CellChatDB: ",paste(cc$categories,collapse=", ")),
    grouped_by=cc$group_by,groups=data.frame(group=cc$levels,cells=unname(cc$group_size[cc$levels])),
    groups_left_out=cc$dropped,n_significant_links=nrow(lr),n_pathways=length(x@netP$pathways),
    top_pathways=utils::head(cc_pathway_table(x),n),top_pairs=utils::head(cc_pair_table(x),n),
    top_links=utils::head(lr[,c("source","target","interaction","prob","pval","pathway")],n),
    roles=cc_role_table(x),comparison=cc_compare_table(cc),information_flow=utils::head(cc_flow_table(cc),n),
    summary_paragraphs=tryCatch(cc_summary_text(s),error=function(e) NULL),
    lr_expression=tryCatch(utils::head(cc_lr_expr_table(s,"all",n_pairs=n)[,c("source","target","interaction","pathway","prob","ligand_pct_in_source","receptor_pct_in_target","low_detection")],2*n),error=function(e) NULL),
    caveat="Communication probabilities are inferred from expression of ligands, receptors and cofactors (mass action, permutation p < 0.05); they are not measured protein, spatial or binding evidence.")
}

# ---- figures ----
cc_obj <- function(s,which="all") {cc <- s$cellchat; if(is.null(cc)) stop("Run CellChat first."); if(identical(which,"all")) cc$all else cc$by[[which]]}
cc_colors <- function(s) {lev <- s$cellchat$levels; setNames(scales::hue_pal()(length(lev)),lev)}
cc_fig_circle <- function(s,which="all",measure=c("both","count","weight")) {
  measure <- match.arg(measure); x <- cc_obj(s,which); gs <- as.numeric(table(x@idents)); col <- cc_colors(s)[rownames(x@net$count)]
  ms <- if(measure=="both") c("count","weight") else measure
  op <- graphics::par(mfrow=c(1,length(ms)),xpd=TRUE,mar=c(2,6,3,6)); on.exit(graphics::par(op))
  for(k in ms) CellChat::netVisual_circle(x@net[[k]],vertex.weight=gs,weight.scale=TRUE,label.edge=FALSE,color.use=col,vertex.label.cex=.8,
    title.name=paste(if(k=="count") "Number of interactions" else "Interaction strength",if(!identical(which,"all")) paste0("(",which,")") else ""))
  invisible(NULL)
}
cc_fig_heatmap <- function(s,which="all",measure="weight") {
  x <- cc_obj(s,which)
  h <- CellChat::netVisual_heatmap(x,measure=measure,color.use=cc_colors(s)[rownames(x@net$count)],
    title.name=if(measure=="weight") "Interaction strength" else "Number of interactions")
  ComplexHeatmap::draw(h); invisible(NULL)
}
cc_sel <- function(x,v) {lev <- levels(x@idents); if(is.null(v) || !length(v)) NULL else which(lev %in% v)}
cc_fig_bubble <- function(s,sources=NULL,targets=NULL,pathways=NULL,which="all") {
  x <- cc_obj(s,which)
  CellChat::netVisual_bubble(x,sources.use=cc_sel(x,sources),targets.use=cc_sel(x,targets),signaling=if(length(pathways)) pathways else NULL,
    remove.isolate=FALSE,angle.x=45)
}
cc_fig_pathway <- function(s,pathway,layout=c("circle","chord","heatmap"),which="all") {
  layout <- match.arg(layout); x <- cc_obj(s,which)
  if(!pathway %in% x@netP$pathways) stop(pathway," is not significant in this run.")
  if(layout=="heatmap") {ComplexHeatmap::draw(CellChat::netVisual_heatmap(x,signaling=pathway,color.heatmap="Reds",color.use=cc_colors(s)[levels(x@idents)])); return(invisible(NULL))}
  graphics::par(mfrow=c(1,1),xpd=TRUE)
  col <- cc_colors(s)[levels(x@idents)]
  if(layout=="chord") {
    # Long cell-type names do not fit around a chord diagram: label sectors with short tags and keep the full names in a legend.
    lev <- levels(x@idents); tag <- paste0("G",seq_along(lev)); names(col) <- tag
    p <- x@netP$prob[,,pathway]; p[x@netP$pval[,,pathway]>0.05] <- 0; dimnames(p) <- list(tag,tag)
    circlize::circos.clear(); on.exit(circlize::circos.clear(),add=TRUE)
    graphics::layout(matrix(1:2,1),widths=c(3,2)); graphics::par(mar=c(1,1,2,1),xpd=TRUE)
    CellChat::netVisual_chord_cell_internal(p,color.use=col,lab.cex=.9,title.name=paste(pathway,"signaling pathway network"),show.legend=FALSE)
    graphics::plot.new(); graphics::legend("left",legend=paste(tag,lev),fill=col,bty="n",cex=.85,title="Cell groups",title.adj=0)
    return(invisible(NULL))
  }
  CellChat::netVisual_aggregate(x,signaling=pathway,layout=layout,color.use=col)
  invisible(NULL)
}
cc_fig_contribution <- function(s,pathway,which="all") CellChat::netAnalysis_contribution(cc_obj(s,which),signaling=pathway)
cc_fig_genes <- function(s,pathway,which="all") {
  x <- cc_obj(s,which)
  CellChat::plotGeneExpression(x,signaling=pathway,enriched.only=TRUE,type="violin",color.use=cc_colors(s)[levels(x@idents)])
}
cc_fig_role_network <- function(s,pathway,which="all") {
  x <- cc_obj(s,which)
  CellChat::netAnalysis_signalingRole_network(x,signaling=pathway,width=8,height=2.5,font.size=10,color.use=cc_colors(s)[levels(x@idents)])
  invisible(NULL)
}
cc_fig_role_scatter <- function(s,which="all") {
  x <- cc_obj(s,which)
  CellChat::netAnalysis_signalingRole_scatter(x,color.use=cc_colors(s)[levels(x@idents)])
}
cc_fig_role_heatmap <- function(s,which="all") {
  x <- cc_obj(s,which); col <- cc_colors(s)[levels(x@idents)]; np <- length(x@netP$pathways); h <- max(6,.32*np)
  h <- max(8,.5*np)
  a <- CellChat::netAnalysis_signalingRole_heatmap(x,pattern="outgoing",color.use=col,width=9,height=h,font.size=9)
  b <- CellChat::netAnalysis_signalingRole_heatmap(x,pattern="incoming",color.use=col,width=9,height=h,font.size=9)
  ComplexHeatmap::draw(a+b,ht_gap=grid::unit(.8,"cm")); invisible(NULL)
}
# Comparison figures (need a per-condition run).
cc_need_merged <- function(s) if(is.null(s$cellchat$merged)) stop("Run CellChat with 'Compare conditions by' set.")
cc_fig_compare_bars <- function(s) {
  cc_need_merged(s); m <- s$cellchat$merged; n <- length(s$cellchat$by)
  patchwork::wrap_plots(CellChat::compareInteractions(m,show.legend=FALSE,group=seq_len(n)),
    CellChat::compareInteractions(m,show.legend=FALSE,group=seq_len(n),measure="weight"),nrow=1)
}
cc_fig_diff_circle <- function(s,comparison=c(1,2)) {
  cc_need_merged(s); m <- s$cellchat$merged; nm <- names(s$cellchat$by)
  op <- graphics::par(mfrow=c(1,2),xpd=TRUE,mar=c(2,6,3,6)); on.exit(graphics::par(op))
  for(k in c("count","weight")) CellChat::netVisual_diffInteraction(m,comparison=comparison,measure=k,weight.scale=TRUE,vertex.label.cex=.8,
    color.use=cc_colors(s)[levels(s$cellchat$by[[1]]@idents)],
    title.name=paste0(if(k=="count") "Change in number of interactions" else "Change in interaction strength","\n(red: higher in ",nm[comparison[2]],", blue: lower)"))
  invisible(NULL)
}
cc_fig_diff_heatmap <- function(s,comparison=c(1,2)) {
  cc_need_merged(s); m <- s$cellchat$merged; col <- cc_colors(s)[levels(s$cellchat$by[[1]]@idents)]
  a <- CellChat::netVisual_heatmap(m,comparison=comparison,measure="count",color.use=col)
  b <- CellChat::netVisual_heatmap(m,comparison=comparison,measure="weight",color.use=col)
  ComplexHeatmap::draw(a+b,ht_gap=grid::unit(.8,"cm")); invisible(NULL)
}
cc_fig_flow <- function(s,comparison=c(1,2)) {
  cc_need_merged(s); m <- s$cellchat$merged
  patchwork::wrap_plots(CellChat::rankNet(m,mode="comparison",comparison=comparison,stacked=TRUE,do.stat=TRUE),
    CellChat::rankNet(m,mode="comparison",comparison=comparison,stacked=FALSE,do.stat=TRUE),nrow=1)
}
cc_fig_compare_bubble <- function(s,sources=NULL,targets=NULL,comparison=c(1,2)) {
  cc_need_merged(s); m <- s$cellchat$merged; x <- s$cellchat$by[[1]]; nm <- names(s$cellchat$by)
  src <- cc_sel(x,sources); tgt <- cc_sel(x,targets)
  a <- CellChat::netVisual_bubble(m,sources.use=src,targets.use=tgt,comparison=comparison,max.dataset=comparison[2],angle.x=45,remove.isolate=TRUE,
    title.name=paste("Higher in",nm[comparison[2]]))
  b <- CellChat::netVisual_bubble(m,sources.use=src,targets.use=tgt,comparison=comparison,max.dataset=comparison[1],angle.x=45,remove.isolate=TRUE,
    title.name=paste("Higher in",nm[comparison[1]]))
  patchwork::wrap_plots(a,b,nrow=1)
}
cc_fig_size <- function(s,kind) {
  cc <- s$cellchat; n <- length(cc$levels %||% 1); np <- length(cc$all@netP$pathways %||% 1)
  switch(kind,circle=c(width=11,height=5.5),heatmap=c(width=max(6,2.5+.45*n),height=max(5,2+.45*n)),
    bubble=c(width=8,height=8),role=c(width=12,height=max(7,4+.2*np)),
    scatter=c(width=7,height=6),flow=c(width=12,height=max(5,1+.25*np)),diff=c(width=11,height=5.5),c(width=8,height=6))
}

# Bubble plot size from its content: one column per sender->receiver pair, one row per L-R pair shown.
cc_bubble_size <- function(s,sources=NULL,targets=NULL,pathways=NULL,which="all",compare=FALSE) {
  x <- cc_obj(s,if(compare) names(s$cellchat$by)[1] else which); lev <- levels(x@idents)
  src <- if(length(sources)) intersect(sources,lev) else lev; tgt <- if(length(targets)) intersect(targets,lev) else lev
  d <- cc_lr_table(if(compare) x else x); d <- d[d$source %in% src & d$target %in% tgt,,drop=FALSE]
  if(length(pathways)) d <- d[d$pathway %in% pathways,,drop=FALSE]
  nc <- length(src)*length(tgt)*(if(compare) 2 else 1); nr <- max(5,length(unique(d$interaction))*(if(compare) 1.3 else 1))
  lab <- max(nchar(c(src,tgt)))
  c(width=min(40,max(7,3+.28*nc*(if(compare) 1 else 1)+.05*lab)),height=min(40,max(5,2+.19*nr+.09*lab)))
}

# ---- Key findings: expression behind the significant links, and a written summary ----
# Genes of a ligand or receptor (complexes such as ITGAL_ITGB2 -> Itgal, Itgb2), restricted to measured genes.
cc_genes_of <- function(x,name) {cx <- x@DB$complex
  g <- if(name %in% rownames(cx)) {v <- unlist(cx[name,],use.names=FALSE); v[!is.na(v) & nzchar(v)]} else name
  intersect(g,rownames(x@data))}
# Mean log expression and % detected per gene and cell type, from the cells CellChat used.
cc_gene_stats <- function(x,genes,split=NULL,split_levels=NULL) {
  genes <- unique(intersect(genes,rownames(x@data))); g <- x@idents; names(g) <- colnames(x@data)
  grp <- if(is.null(split)) as.character(g) else paste(as.character(g),split,sep=" | ")
  lev <- if(is.null(split)) levels(g) else as.vector(t(outer(levels(g),split_levels %||% unique(split),paste,sep=" | ")))
  m <- x@data[genes,,drop=FALSE]
  out <- do.call(rbind,lapply(lev,function(k) {j <- which(grp==k); if(!length(j)) return(NULL)
    data.frame(group=k,gene=genes,mean=as.numeric(Matrix::rowMeans(m[,j,drop=FALSE])),pct=100*as.numeric(Matrix::rowMeans(m[,j,drop=FALSE]>0)),n=length(j),stringsAsFactors=FALSE)}))
  out
}
# The L-R pairs shown: the n_pairs strongest distinct interactions (by their best link), optionally within chosen pathways.
cc_top_pairs <- function(x,n_pairs=25,pathways=NULL) {
  d <- cc_lr_table(x); if(length(pathways)) d <- d[d$pathway %in% pathways,,drop=FALSE]
  if(!nrow(d)) return(d[0,])
  best <- stats::aggregate(prob~interaction,d,max); best <- best[order(-best$prob),,drop=FALSE]
  keep <- utils::head(best$interaction,n_pairs); d[d$interaction %in% keep,,drop=FALSE]
}
# One row per significant link: who expresses the ligand (in the sender) and the receptor (in the receiver, limiting subunit).
cc_lr_expr_table <- function(s,which="all",n_pairs=25,pathways=NULL) {
  x <- cc_obj(s,which); d <- cc_top_pairs(x,n_pairs,pathways); if(!nrow(d)) return(data.frame())
  lg <- lapply(unique(d$ligand),function(k) cc_genes_of(x,k)); names(lg) <- unique(d$ligand)
  rg <- lapply(unique(d$receptor),function(k) cc_genes_of(x,k)); names(rg) <- unique(d$receptor)
  st <- cc_gene_stats(x,unique(c(unlist(lg),unlist(rg)))); key <- paste(st$group,st$gene)
  f <- function(genes,grp,col,agg) {v <- st[[col]][match(paste(grp,genes),key)]; if(!length(v) || all(is.na(v))) NA_real_ else agg(v,na.rm=TRUE)}
  out <- data.frame(source=d$source,target=d$target,interaction=d$interaction,pathway=d$pathway,prob=d$prob,pval=d$pval,
    ligand_genes=vapply(d$ligand,function(k) paste(lg[[k]],collapse="+"),""),
    ligand_pct_in_source=mapply(function(k,g) f(lg[[k]],g,"pct",min),d$ligand,d$source),
    ligand_mean_in_source=mapply(function(k,g) f(lg[[k]],g,"mean",min),d$ligand,d$source),
    receptor_genes=vapply(d$receptor,function(k) paste(rg[[k]],collapse="+"),""),
    receptor_pct_in_target=mapply(function(k,g) f(rg[[k]],g,"pct",min),d$receptor,d$target),
    receptor_mean_in_target=mapply(function(k,g) f(rg[[k]],g,"mean",min),d$receptor,d$target),stringsAsFactors=FALSE,row.names=NULL)
  out$low_detection <- out$ligand_pct_in_source<10 | out$receptor_pct_in_target<10
  cc <- s$cellchat
  if(identical(which,"all") && !is.null(cc$by)) {
    for(k in names(cc$by)) {e <- tryCatch(CellChat::subsetCommunication(cc$by[[k]],thresh=1),error=function(e) NULL)
      p <- if(is.null(e)) rep(NA_real_,nrow(out)) else e$prob[match(paste(out$source,out$target,out$interaction),paste(e$source,e$target,e$interaction_name_2))]
      pv <- if(is.null(e)) rep(NA_real_,nrow(out)) else e$pval[match(paste(out$source,out$target,out$interaction),paste(e$source,e$target,e$interaction_name_2))]
      out[[paste0("prob_",k)]] <- ifelse(is.na(p),0,p); out[[paste0("significant_",k)]] <- !is.na(pv) & pv<0.05}
    a <- out[[paste0("prob_",names(cc$by)[1])]]; b <- out[[paste0("prob_",names(cc$by)[2])]]
    out[[paste0("log2_",names(cc$by)[2],"_vs_",names(cc$by)[1])]] <- log2((b+1e-4)/(a+1e-4))
  }
  out[order(-out$prob),,drop=FALSE]
}
# Dot heatmap: the ligands and receptors of the shown pairs across cell types (split by condition if asked).
# Dot size = % detected, colour = mean expression z-scored per gene across columns; a black ring marks where the gene
# takes part in a significant link (ligand in a sender, receptor in a receiver).
cc_fig_lr_dot <- function(s,which="all",n_pairs=25,pathways=NULL,split=FALSE) {
  x <- cc_obj(s,which); d <- cc_top_pairs(x,n_pairs,pathways); if(!nrow(d)) stop("No significant links to show.")
  cc <- s$cellchat; spl <- NULL
  if(isTRUE(split) && identical(which,"all") && !is.null(cc$by)) {
    cond <- unlist(lapply(names(cc$by),function(k) setNames(rep(k,ncol(cc$by[[k]]@data)),colnames(cc$by[[k]]@data))))
    spl <- unname(cond[colnames(x@data)]); spl[is.na(spl)] <- "other"; spl <- factor(spl,levels=c(names(cc$by),"other"))
    spl <- as.character(spl)}
  pw_order <- unique(d$pathway[order(-d$prob)])
  role <- rbind(data.frame(role="Ligand",gene=unlist(lapply(d$ligand,function(k) cc_genes_of(x,k))),stringsAsFactors=FALSE),
                data.frame(role="Receptor",gene=unlist(lapply(d$receptor,function(k) cc_genes_of(x,k))),stringsAsFactors=FALSE))
  gp <- c(setNames(rep(d$pathway,vapply(d$ligand,function(k) length(cc_genes_of(x,k)),1L)),unlist(lapply(d$ligand,function(k) cc_genes_of(x,k)))),
          setNames(rep(d$pathway,vapply(d$receptor,function(k) length(cc_genes_of(x,k)),1L)),unlist(lapply(d$receptor,function(k) cc_genes_of(x,k)))))
  role <- unique(role); role$pathway <- unname(gp[role$gene]); role$pathway <- factor(role$pathway,levels=pw_order)
  role <- role[order(role$role,role$pathway,role$gene),,drop=FALSE]
  st <- cc_gene_stats(x,unique(role$gene),spl,if(!is.null(spl)) names(cc$by)); st <- st[st$n>=5,,drop=FALSE]
  z <- merge(role,st,by="gene")
  z$value <- stats::ave(z$mean,z$role,z$gene,FUN=function(v) {sd <- stats::sd(v); if(!is.finite(sd)||sd==0) v*0 else (v-mean(v))/sd})
  z$value <- pmax(pmin(z$value,2.5),-2.5)
  ct <- sub(" \\| .*$","",z$group)
  # Ring = the gene takes part in a significant link of a shown pair: ligand in a sender, receptor in a receiver.
  # Split by condition: significance in that condition's own CellChat run.
  pairs_of <- function(dd,tag) {if(!nrow(dd)) return(NULL); rbind(
    do.call(rbind,lapply(seq_len(nrow(dd)),function(i) {g <- cc_genes_of(x,dd$ligand[i]); if(length(g)) data.frame(key=paste("Ligand",dd$source[i],tag,g))})),
    do.call(rbind,lapply(seq_len(nrow(dd)),function(i) {g <- cc_genes_of(x,dd$receptor[i]); if(length(g)) data.frame(key=paste("Receptor",dd$target[i],tag,g))})))}
  if(is.null(spl)) {u <- pairs_of(d,""); z$used <- paste(z$role,ct,"",z$gene) %in% u$key} else {
    u <- do.call(rbind,lapply(names(cc$by),function(k) {dk <- cc_lr_table(cc$by[[k]]); pairs_of(dk[dk$interaction %in% d$interaction,,drop=FALSE],k)}))
    z$used <- paste(z$role,ct,sub("^.* \\| ","",z$group),z$gene) %in% u$key}
  z$gene <- paste0(z$gene,"  (",z$pathway,")"); role$gene <- paste0(role$gene,"  (",role$pathway,")")
  glev <- unique(role$gene[order(role$role,role$pathway)])
  z$gene <- factor(z$gene,levels=rev(glev)); z$group <- factor(z$group,levels=unique(st$group))
  z$role <- factor(z$role,levels=c("Ligand","Receptor"),labels=c("Ligands (in senders)","Receptors (in receivers)"))
  ggplot2::ggplot(z,ggplot2::aes(group,gene))+
    ggplot2::geom_point(ggplot2::aes(size=pct,fill=value,colour=used,stroke=ifelse(used,.9,.2)),shape=21)+
    ggplot2::scale_fill_gradient2(low="#3B6FB6",mid="#F2F2F2",high="#C0392B",midpoint=0,limits=c(-2.5,2.5),name="Expression\n(z-score)")+
    ggplot2::scale_colour_manual(values=c(`FALSE`="#BBBBBB",`TRUE`="black"),labels=c(`FALSE`="no",`TRUE`="yes"),name=if(is.null(spl)) "In a significant\nlink" else "In a significant\nlink (this\ncondition)")+
    ggplot2::guides(colour=ggplot2::guide_legend(override.aes=list(size=4,stroke=1,fill="white")))+
    ggplot2::scale_size_area(max_size=6.5,limits=c(0,100),breaks=c(10,25,50,75),name="% detected")+
    ggplot2::facet_grid(role~.,scales="free_y",space="free_y")+
    ggplot2::labs(x=NULL,y=NULL,title=paste0("Ligands and receptors of the ",length(unique(d$interaction))," strongest L\u2013R pairs"),
      subtitle=paste0("CellChat, ",if(identical(which,"all")) "all cells" else which,"; pathways: ",paste(utils::head(pw_order,8),collapse=", "),if(length(pw_order)>8) ", \u2026" else ""))+
    ggplot2::theme_minimal(base_size=11)+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=50,hjust=1),axis.text.y=ggplot2::element_text(face="italic"),
      panel.border=ggplot2::element_rect(fill=NA,colour="#DDDDDD"),strip.text.y=ggplot2::element_text(angle=0,face="bold",hjust=0),panel.grid.major=ggplot2::element_line(colour="#F0F0F0"))
}
cc_lr_dot_size <- function(s,which="all",n_pairs=25,pathways=NULL,split=FALSE) {
  x <- cc_obj(s,which); d <- cc_top_pairs(x,n_pairs,pathways)
  ng <- length(unique(c(unlist(lapply(unique(d$ligand),function(k) cc_genes_of(x,k))),unlist(lapply(unique(d$receptor),function(k) cc_genes_of(x,k))))))
  nc <- length(levels(x@idents))*(if(isTRUE(split) && !is.null(s$cellchat$by) && identical(which,"all")) length(s$cellchat$by) else 1)
  lab <- max(nchar(levels(x@idents)))
  c(width=min(30,max(7,4+.42*nc)),height=min(40,max(5,2.5+.24*ng+.07*lab)))
}

# Written summary of the key findings, computed from the CellChat result (no model involved).
cc_fmt_pct <- function(a,b) {if(!is.finite(a) || a==0) return("n/a"); v <- 100*(b-a)/a; paste0(if(v>=0) "+" else "\u2212",round(abs(v)),"%")}
cc_summary_text <- function(s,n=3) {
  cc <- s$cellchat; if(is.null(cc)) stop("Run CellChat first.")
  x <- cc$all; lr <- cc_lr_table(x); pw <- cc_pathway_table(x); rl <- cc_role_table(x)
  tot <- sum(pw$strength); shr <- if(tot>0) round(100*pw$strength/tot) else 0*pw$strength
  between <- sum(lr$source!=lr$target)
  p1 <- sprintf("CellChat found %d significant ligand\u2013receptor links (permutation p < 0.05) in %d signaling pathways among %d cell types from '%s' (%s cells); %d of the links are between different cell types and %d within a cell type.",
    nrow(lr),nrow(pw),length(cc$levels),cc$group_by,format(cc$n_cells,big.mark=","),between,nrow(lr)-between)
  if(nrow(pw)) p1 <- paste0(p1," By share of total communication probability, the leading pathways were ",paste(sprintf("%s (%d%%)",utils::head(pw$pathway,n),utils::head(shr,n)),collapse=", "),".")
  if(!is.null(rl) && nrow(rl)) {so <- rl[order(-rl$outgoing),]; si <- rl[order(-rl$incoming),]
    p1 <- paste0(p1," The strongest senders were ",paste(utils::head(so$group,2),collapse=" and ")," and the strongest receivers ",paste(utils::head(si$group,2),collapse=" and "),".")}
  et <- cc_lr_expr_table(s,"all",n_pairs=50)
  if(nrow(et)) {
    bt <- et[et$source!=et$target,,drop=FALSE]; bt <- bt[!duplicated(bt$pathway),,drop=FALSE]
    if(nrow(bt)) p1 <- paste0(p1," Strongest link between different cell types in each leading pathway: ",paste(sprintf("%s from %s to %s (probability %.3g; ligand in %.0f%% of senders, receptor in %.0f%% of receivers)",
      gsub("\\s+"," ",utils::head(bt$interaction,n)),utils::head(bt$source,n),utils::head(bt$target,n),utils::head(bt$prob,n),utils::head(bt$ligand_pct_in_source,n),utils::head(bt$receptor_pct_in_target,n)),collapse="; "),".")
    lowp <- unique(et$interaction[et$low_detection %in% TRUE])
    if(length(lowp)) p1 <- paste0(p1," ",length(lowp)," of the strongest pairs rest on a ligand or receptor subunit detected in fewer than 10% of the sending or receiving cells (",
      paste(utils::head(gsub("\\s+"," ",lowp),4),collapse=", "),if(length(lowp)>4) ", \u2026" else "","); treat these as weak evidence.")
  }
  out <- c(p1)
  if(!is.null(cc$by) && length(cc$by)>=2) {
    nm <- names(cc$by); ct <- cc_compare_table(cc); a <- ct[1,]; b <- ct[2,]
    p2 <- sprintf("Comparing %s with %s (reference; %s vs %s cells): the number of significant interactions went from %d to %d (%s) and the total interaction strength from %.3g to %.3g (%s); %d vs %d pathways were significant.",
      nm[2],nm[1],format(b$cells,big.mark=","),format(a$cells,big.mark=","),a$n_interactions,b$n_interactions,cc_fmt_pct(a$n_interactions,b$n_interactions),a$strength,b$strength,cc_fmt_pct(a$strength,b$strength),a$n_pathways,b$n_pathways)
    pa <- cc$by[[1]]@netP$pathways; pb <- cc$by[[2]]@netP$pathways
    only_b <- setdiff(pb,pa); only_a <- setdiff(pa,pb)
    if(length(only_b)) p2 <- paste0(p2," Pathways significant only in ",nm[2],": ",paste(only_b,collapse=", "),".")
    if(length(only_a)) p2 <- paste0(p2," Only in ",nm[1],": ",paste(only_a,collapse=", "),".")
    fl <- cc_flow_table(cc)
    if(!is.null(fl) && "pvalue" %in% names(fl)) {fa <- fl[[paste0("flow_",nm[1])]]; fb <- fl[[paste0("flow_",nm[2])]]
      sig <- fl[!is.na(fl$pvalue) & fl$pvalue<0.05 & fa>0 & fb>0,,drop=FALSE]
      if(nrow(sig)) {up <- sig$pathway[sig[[paste0("flow_",nm[2])]]>sig[[paste0("flow_",nm[1])]]]; dn <- setdiff(sig$pathway,up)
        p2 <- paste0(p2," Among pathways present in both, information flow was significantly higher in ",nm[2]," for ",if(length(up)) paste(up,collapse=", ") else "none",
          " and lower for ",if(length(dn)) paste(dn,collapse=", ") else "none"," (paired Wilcoxon p < 0.05).")}}
    wa <- cc$by[[1]]@net$weight; wb <- cc$by[[2]]@net$weight; com <- intersect(rownames(wa),rownames(wb))
    if(length(com)) {dw <- wb[com,com]-wa[com,com]; o <- order(-abs(dw))[1:min(2,length(dw))]; ij <- arrayInd(o,dim(dw))
      p2 <- paste0(p2," The largest changes in sender\u2192receiver strength were ",paste(sprintf("%s\u2192%s (%s%.3g)",com[ij[,1]],com[ij[,2]],ifelse(dw[o]>=0,"+","\u2212"),abs(dw[o])),collapse=" and "),".")}
    if(nrow(et) && any(grepl("^log2_",names(et)))) {lc <- grep("^log2_",names(et),value=TRUE); e2 <- et[!duplicated(et$interaction),,drop=FALSE]
      up <- e2[e2[[lc]]>=1,,drop=FALSE]; dn <- e2[e2[[lc]]<=-1,,drop=FALSE]
      if(nrow(up)||nrow(dn)) p2 <- paste0(p2," Among the strongest L\u2013R pairs, ",if(nrow(up)) paste0(paste(utils::head(gsub("\\s+"," ",up$interaction),4),collapse=", ")," rose at least two-fold in ",nm[2]) else "",
        if(nrow(up)&&nrow(dn)) ", and " else "",if(nrow(dn)) paste0(paste(utils::head(gsub("\\s+"," ",dn$interaction),4),collapse=", ")," fell at least two-fold") else "",".")}
    if(min(ct$cells)<0.5*max(ct$cells)) p2 <- paste0(p2," Note the unequal cell numbers between conditions, which affect how many links reach significance.")
    out <- c(out,p2)
  }
  c(out,paste0("These are inferences from RNA expression of ligands, receptors and cofactors; they do not show protein expression, binding or spatial proximity",
    if(length(cc$levels) && all(grepl("T cell",cc$levels))) ", and in a sorted T-cell population many links (for example MHC-I\u2013CD8) reflect molecules shared by all T cells rather than signals between distinct cell types" else "",
    ". Validate key links experimentally."))
}
