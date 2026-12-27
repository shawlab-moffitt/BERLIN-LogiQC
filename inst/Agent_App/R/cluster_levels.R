# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Clustering at several resolutions (default 0.2, 0.5, 1.0, 2.0), all kept. One level is active: it sets
# seurat_clusters, which markers, annotation, expression plots and the condition comparison use. The others stay as
# metadata columns (RNA_snn_res.<r>) and as groupings. For each level: cluster count, silhouette width on the
# clustering space (subsampled), how cleanly clusters nest in the level below (cluster tree), and top markers on request.

cl_default_levels <- c(0.2,0.5,1.0,2.0)
cl_parse_levels <- function(x) {
  v <- if(is.character(x)) suppressWarnings(as.numeric(trimws(strsplit(x,",",fixed=TRUE)[[1]]))) else as.numeric(x)
  v <- sort(unique(round(v[!is.na(v)],3)))
  if(!length(v) || length(v)>6 || any(v<0.01 | v>5)) stop("Choose 1-6 resolutions between 0.01 and 5, comma separated (e.g. 0.2, 0.5, 1.0, 2.0).")
  v
}
cl_col <- function(r) paste0("RNA_snn_res.",r)
cl_fmt <- function(r) format(r,nsmall=1,trim=TRUE)
# Informative marker ranking: detected in >= 25% of the cluster, ranked by log2FC x (pct in - pct out), so genes seen in
# a handful of cells don't top the list; unnamed predicted genes (Gm123, ENSMUSG..., ...Rik, LOC...) are left out.
marker_uninformative <- function(g) grepl("^(Gm[0-9]+|ENSMUSG|ENSG[0-9]|LOC[0-9]+|AC[0-9]{6}|AL[0-9]{6})|Rik$",g)
rank_markers <- function(x,fc=intersect(c("avg_log2FC","avg_logFC"),names(x))[1]) {
  x <- x[x$p_val_adj<0.05 & x[[fc]]>0 & x$pct.1>=0.25 & !marker_uninformative(as.character(x$gene)),,drop=FALSE]
  x$specificity <- x[[fc]]*(x$pct.1-x$pct.2); x[order(as.character(x$cluster),-x$specificity),,drop=FALSE]
}

# Called from cluster_cells() on the object that already has the RNA_snn graph.
cl_build_levels <- function(obj,levels,active,red,dims) {
  for(r in levels) if(!cl_col(r) %in% names(obj[[]])) obj <- Seurat::FindClusters(obj,graph.name="RNA_snn",resolution=r,random.seed=seed,verbose=FALSE)
  obj$seurat_clusters <- obj[[cl_col(active)]][,1]; Seurat::Idents(obj) <- "seurat_clusters"
  # Same clusters under a name that matches the annotation columns: cluster_res_0.2, cluster_res_0.5, cluster_res_1.0, ...
  for(k in grep("^cluster_res_",names(obj[[]]),value=TRUE)) obj[[k]] <- NULL
  for(r in levels) obj[[paste0("cluster_",level_suffix(r))]] <- obj[[cl_col(r)]][,1]
  list(obj=obj,info=list(levels=levels,active=active,reduction=red,dims=dims,summary=cl_summary(obj,levels,red,dims),markers=list()))
}

cl_summary <- function(obj,levels,red,dims) {
  emb <- Seurat::Embeddings(obj,red)[,seq_len(min(dims,ncol(Seurat::Embeddings(obj,red)))),drop=FALSE]
  set.seed(seed); idx <- if(nrow(emb)>2000) sort(sample.int(nrow(emb),2000)) else seq_len(nrow(emb)); dd <- stats::dist(emb[idx,,drop=FALSE])
  prev <- NULL
  do.call(rbind,lapply(levels,function(r) {
    cl <- as.character(obj[[cl_col(r)]][,1]); k <- length(unique(cl))
    sil <- if(k>1 && requireNamespace("cluster",quietly=TRUE)) round(mean(cluster::silhouette(as.integer(factor(cl[idx])),dd)[,3]),3) else NA_real_
    nest <- if(is.null(prev)) NA_real_ else {tb<-table(cl,prev); round(sum(apply(tb,1,max))/length(cl),3)}
    small <- sum(table(cl)<20)
    out <- data.frame(resolution=r,clusters=k,smallest_cluster=min(table(cl)),clusters_under_20_cells=small,mean_silhouette=sil,
      nesting_in_level_below=nest,ari_with_level_below=if(is.null(prev)) NA_real_ else round(be_ari(cl,prev),3),stringsAsFactors=FALSE)
    prev <<- cl; out
  }))
}

cl_levels_available <- function(s) !is.null(s$clustering) && all(cl_col(s$clustering$levels) %in% names(s$object[[]]))

# Switch the active level without rebuilding the graph; downstream results are cleared as after reclustering.
set_cluster_level <- function(s,resolution) {
  need(s,"clustered"); if(!cl_levels_available(s)) stop("Cluster the data first (step 5) to build the resolution levels.")
  r <- round(as.numeric(resolution),3); if(!r %in% s$clustering$levels) stop(paste0("Choose one of the kept resolutions: ",paste(s$clustering$levels,collapse=", "),"."))
  obj <- s$object; obj$seurat_clusters <- obj[[cl_col(r)]][,1]; Seurat::Idents(obj) <- "seurat_clusters"
  for(nm in intersect(c("cluster_label","annotation_state","annotation_status"),names(obj[[]]))) obj[[nm]] <- NULL
  obj <- strip_program_cols(obj,all_levels=FALSE)
  keep <- s$clustering; integ <- s$integration; lv <- s$cell_annotation$harmonized_levels
  s <- clear_downstream(s,keep_cycle=TRUE,keep_df=TRUE,keep_tsne=TRUE); s$object <- obj; s$stage <- "clustered"
  s$cell_annotation$harmonized_levels <- lv
  keep$active <- r; s$clustering <- keep
  if(!is.null(integ)) {integ$after_cluster <- as.character(obj$seurat_clusters)
    integ$comparison$clusters_after <- length(unique(integ$after_cluster)); integ$comparison$mixing_after <- integration_mixing(integ$after_cluster,integ$batch)
    integ$comparison$ari_before_vs_after <- round(be_ari(integ$before_cluster,integ$after_cluster),3)
    integ$comparison$cluster_crosstab <- crosstab_df(integ$before_cluster,integ$after_cluster,"Unintegrated cluster"); s$integration <- integ}
  if(!is.null(s$berlin$cycle)) s$berlin$cycle$table<-as.data.frame(table(cluster=as.character(obj$seurat_clusters),phase=obj$Phase))
  s
}

# Top upregulated markers per cluster at one level (fast settings; for comparing levels, not the full marker table).
cl_level_markers <- function(s,resolution,top_n=5) {
  need(s,"clustered"); if(!cl_levels_available(s)) stop("Cluster the data first (step 5) to build the resolution levels.")
  r <- round(as.numeric(resolution),3); if(is.na(r) || !r %in% s$clustering$levels) stop(paste0("Choose one of the kept resolutions: ",paste(s$clustering$levels,collapse=", "),"."))
  a <- expr_assay(s); q <- s$object; Seurat::DefaultAssay(q) <- a; Seurat::Idents(q) <- cl_col(r)
  if(length(unique(Seurat::Idents(q)))<2) stop("This level has a single cluster.")
  set.seed(seed)
  x <- Seurat::FindAllMarkers(q,assay=a,recorrect_umi=FALSE,only.pos=TRUE,min.pct=0.1,logfc.threshold=0.25,max.cells.per.ident=300,random.seed=seed,return.thresh=0.05,verbose=FALSE)
  x <- rank_markers(x)
  tops <- lapply(split(x,as.character(x$cluster)),function(z) head(z$gene,top_n))
  cl <- as.character(q[[cl_col(r)]][,1]); ids <- unique(cl); ids <- ids[order(as.numeric(ids))]
  s$clustering$markers[[cl_fmt(r)]] <- data.frame(resolution=r,cluster=ids,cells=as.integer(table(cl)[ids]),
    top_markers=vapply(ids,function(k) paste(tops[[k]] %||% character(),collapse=", "),""),stringsAsFactors=FALSE)
  s
}

cl_agent_summary <- function(s) {
  z <- s$clustering; if(is.null(z)) return(NULL)
  list(levels=z$levels,active=z$active,summary=z$summary,markers_by_level=if(length(z$markers)) do.call(rbind,z$markers) else NULL,
    note="Higher silhouette = better separated; nesting near 1 = clusters split cleanly from the level below. Clusters that only appear at high resolution and share markers with their parent may be over-split.")
}

# Cluster tree: one row of nodes per level; edges show where cells of each cluster come from in the level below.
cl_tree_plot <- function(s) {
  z <- s$clustering; if(is.null(z)) return(NULL); m <- s$object[[]]; lv <- z$levels
  # Each level is ordered by where its cells come from in the level above (barycentre), to limit crossing edges.
  nodes <- NULL; px <- NULL
  for(i in seq_along(lv)) {cl<-as.character(m[[cl_col(lv[i])]]);t<-table(cl);ids<-names(t)
    ord <- if(is.null(px)) order(-as.numeric(t[ids])) else order(vapply(ids,function(k) mean(px[cl==k]),0))
    ids<-ids[ord]; x<-seq(0,1,length.out=length(ids)+2)[-c(1,length(ids)+2)]
    nodes<-rbind(nodes,data.frame(level=i,resolution=lv[i],cluster=ids,cells=as.integer(t[ids]),x=x,stringsAsFactors=FALSE)); px<-x[match(cl,ids)]}
  edges <- do.call(rbind,lapply(seq_along(lv)[-1],function(i) {a<-as.character(m[[cl_col(lv[i-1])]]);b<-as.character(m[[cl_col(lv[i])]])
    tb<-as.data.frame(table(from=a,to=b),stringsAsFactors=FALSE);tb<-tb[tb$Freq>0,];tb$in_prop<-tb$Freq/as.numeric(table(b)[tb$to]);tb<-tb[tb$in_prop>=0.1,]
    if(!nrow(tb)) return(NULL); f<-nodes[nodes$level==i-1,];t<-nodes[nodes$level==i,]
    data.frame(x=f$x[match(tb$from,f$cluster)],y=i-1,xend=t$x[match(tb$to,t$cluster)],yend=i,in_prop=tb$in_prop,stringsAsFactors=FALSE)}))
  nodes$active <- nodes$resolution==z$active
  ggplot2::ggplot()+
    (if(!is.null(edges)) ggplot2::geom_segment(data=edges,ggplot2::aes(x=x,y=y,xend=xend,yend=yend,alpha=in_prop,linewidth=in_prop),colour="#5B6C7A"))+
    ggplot2::geom_point(data=nodes,ggplot2::aes(x=x,y=level,size=cells,fill=active),shape=21,colour="#1D3B4F")+
    ggplot2::geom_text(data=nodes,ggplot2::aes(x=x,y=level,label=cluster),size=2.8,colour="white",fontface="bold")+
    ggplot2::scale_fill_manual(values=c(`TRUE`="#C0392B",`FALSE`="#2E6F8E"),labels=c(`TRUE`="Active level",`FALSE`="Kept level"),name=NULL)+
    ggplot2::scale_size(range=c(4.5,11),name="Cells")+ggplot2::scale_linewidth(range=c(.3,2.2),guide="none")+ggplot2::scale_alpha(range=c(.25,.9),name="Share of cells\nfrom parent")+
    ggplot2::scale_y_reverse(breaks=seq_along(lv),labels=paste("res",cl_fmt(lv)))+
    ggplot2::labs(x=NULL,y=NULL,title="Cluster tree across resolutions")+ggplot2::theme_minimal(base_size=11)+
    ggplot2::theme(axis.text.x=ggplot2::element_blank(),panel.grid=ggplot2::element_blank())
}

cl_umap_grid <- function(s) {
  z <- s$clustering; if(is.null(z)) return(NULL); u <- Seurat::Embeddings(s$object,"umap"); m <- s$object[[]]
  df <- do.call(rbind,lapply(z$levels,function(r) data.frame(x=u[,1],y=u[,2],cluster=as.character(m[[cl_col(r)]]),
    panel=paste0("res ",cl_fmt(r)," (",length(unique(m[[cl_col(r)]]))," clusters)",if(r==z$active) " - active" else ""))))
  df$panel <- factor(df$panel,levels=unique(df$panel))
  cen <- stats::aggregate(cbind(x,y)~cluster+panel,df,stats::median)
  ggplot2::ggplot(df,ggplot2::aes(x,y,colour=cluster))+ggplot2::geom_point(size=.25,alpha=.6,show.legend=FALSE)+
    ggplot2::geom_text(data=cen,ggplot2::aes(label=cluster),colour="black",size=3,fontface="bold")+
    ggplot2::facet_wrap(~panel,ncol=2)+ggplot2::labs(x="UMAP 1",y="UMAP 2")+ggplot2::theme_minimal(base_size=10)
}

cl_levels_panel <- function() panel("Clustering levels",
  uiOutput("cl_status"),DTOutput("cl_summary"),
  div(class="inline-inputs",radioButtons("cl_view","Show",c("Cluster tree"="tree","UMAP at each level"="umap"),inline=TRUE)),
  fig_output("cl_plot",height=520),
  div(class="inline-inputs",uiOutput("cl_marker_level_ui"),action("cl_markers_run","Top markers at this level")),DTOutput("cl_markers"),
  div(class="inline-inputs",uiOutput("cl_active_ui"),action("cl_set_active","Make this level active")),
  tags$p(class="muted","Making another level active clears markers, annotation proposals and comparison results, as reclustering does; then find markers again."),
  div(class="inline-inputs",textInput("be_res_values","Extra resolutions to test (not kept)","0.3,0.8,1.5"),action("be_res_run","Test")),DTOutput("be_res_table"),
  subtitle="Silhouette: higher = better separated. Nesting: how cleanly clusters split from the level below (1 = perfect tree). Clusters that appear only at a high level and share their parent's markers may be over-split.")
