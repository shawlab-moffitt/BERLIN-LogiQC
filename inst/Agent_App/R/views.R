# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
palette <- c("#377B85","#E19A46","#7763B1","#74A95A","#D86E83","#6685B6","#A18A63","#5AAEAA")
plot_style <- function() ggplot2::theme_minimal(base_size=12)+ggplot2::theme(
 plot.title=ggplot2::element_text(face="bold",size=14,color="#1D3442"),
 panel.grid.minor=ggplot2::element_blank(),legend.position="right")
qc_plot <- function(s) {
  need(s,"loaded")
  pre <- s$raw[[]]
  pre$phase <- "Before filter"
  d <- pre[,c("nCount_RNA","nFeature_RNA","percent.mt","phase")]
  if(at_least(s,"filtered")) {
    post <- s$object[[]]; post$phase <- "After filter"
    d <- rbind(d,post[,names(d)])
  }
  z <- do.call(rbind,lapply(c("nFeature_RNA","nCount_RNA","percent.mt"),function(f)
    data.frame(phase=d$phase,metric=f,value=d[[f]])))
  z$metric <- factor(z$metric,levels=c("nFeature_RNA","nCount_RNA","percent.mt"),
      labels=c("Detected genes","UMI counts","Mitochondrial %"))
  z$phase <- factor(z$phase,levels=c("Before filter","After filter"))
  ggplot2::ggplot(z,ggplot2::aes(phase,value,fill=phase))+ggplot2::geom_boxplot(outlier.alpha=.2,width=.55)+
    ggplot2::facet_wrap(~metric,scales="free_y")+ggplot2::scale_fill_manual(values=c("#93B9BB","#1D777B"))+
    ggplot2::labs(x=NULL,y=NULL)+plot_style()+ggplot2::theme(legend.position="none",axis.text.x=ggplot2::element_text(angle=20,hjust=1))
}
pca_plot <- function(s) {
  need(s,"embedded")
  red <- s$object[["pca"]]; sd <- red@stdev
  if(!length(sd)) {e <- SeuratObject::Embeddings(red); sd <- apply(e,2,stats::sd)}  # imported PCA without stored variance
  d <- data.frame(PC=seq_along(sd),sd=sd)
  fp_plot(ggplot2::ggplot(d,ggplot2::aes(PC,sd))+ggplot2::geom_point()+ggplot2::labs(x="PC",y="Standard deviation")+plot_style(),s,reduction="pca")
}
umap_plot <- function(s,labels=TRUE) {
  need(s,"clustered")
  g <- if(labels && "cluster_label" %in% names(s$object[[]])) "cluster_label" else "seurat_clusters"
  p <- tryCatch(us_plot(s,"clean",group=g),error=function(e) NULL)  # numbered clusters with a legend; DimPlot if that fails
  if(!is.null(p)) return(p)
  fp_plot(Seurat::DimPlot(s$object,reduction="umap",group.by=g,label=TRUE,repel=TRUE,pt.size=.65)+
    ggplot2::labs(title=NULL)+plot_style(),s,group=g,reduction="umap")
}
# Square UMAP panel per gene; expressing cells drawn on top; optional split by a metadata column (shared colour scale per gene).
feature_plot <- function(s,split="none",ncol=NULL) {
  need(s,"normalized")
  if(is.null(s$feature)) stop("Select a gene first.")
  genes <- s$feature$genes %||% s$feature$gene
  if(at_least(s,"clustered")) {
    u <- Seurat::Embeddings(s$object,"umap"); a <- s$feature$assay %||% "RNA"; x <- SeuratObject::LayerData(s$object,assay=a,layer="data")
    sp <- if(!identical(split,"none") && split %in% names(s$object[[]])) as.character(s$object[[split]][,1]) else NULL
    one <- function(g) {d <- data.frame(x=u[,1],y=u[,2],v=as.numeric(x[g,]),grp=if(is.null(sp)) "" else sp); d <- d[order(d$v),]
      p <- ggplot2::ggplot(d,ggplot2::aes(x,y,colour=v))+ggplot2::geom_point(size=if(nrow(d)>20000) .25 else if(nrow(d)>5000) .5 else .8,stroke=0)+
        ggplot2::scale_colour_gradientn(colours=c("#E4E7EA","#9CC9CF","#2A8A94","#0B3C49"),limits=c(0,max(d$v,1e-6)),name=NULL)+
        ggplot2::labs(title=g,x=NULL,y=NULL)+ggplot2::theme_void(base_size=11)+
        ggplot2::theme(aspect.ratio=1,plot.title=ggplot2::element_text(face="bold.italic",hjust=.5,size=12),legend.key.width=grid::unit(5,"pt"),
          legend.key.height=grid::unit(14,"pt"),panel.border=ggplot2::element_rect(colour="#D5DCE0",fill=NA,linewidth=.4),strip.text=ggplot2::element_text(face="bold"))
      if(!is.null(sp)) p <- p+ggplot2::facet_wrap(~grp,nrow=1)
      p}
    ps <- lapply(genes,one)
    nc <- ncol %||% if(is.null(sp)) min(3,length(genes)) else 1
    return(fp_plot(patchwork::wrap_plots(ps,ncol=nc),s,reduction="umap",split=split,extra=paste0("Values: ",a," data layer")))
  }
  d <- data.frame(value=as.numeric(SeuratObject::LayerData(s$object,assay="RNA",layer="data")[s$feature$gene,]))
  ggplot2::ggplot(d,ggplot2::aes(value))+ggplot2::geom_histogram(bins=30,fill="#187E85")+
    ggplot2::labs(title=s$feature$gene,x="Log-normalized expression",y="Cells")+plot_style()
}
cluster_table <- function(s) {
  need(s,"clustered")
  z <- as.data.frame(table(as.character(s$object$seurat_clusters)),stringsAsFactors=FALSE)
  names(z) <- c("cluster","cells")
  z$percent <- round(z$cells/sum(z$cells)*100,1)
  z$label <- vapply(z$cluster,function(x) if(is.null(s$annotation[[x]])) "" else s$annotation[[x]],character(1))
  z
}
composition_table <- function(s,field) {
  need(s,"clustered")
  if(!field %in% names(s$object[[]])) stop("Select metadata field.")
  z <- as.data.frame(table(group=s$object[[]][[field]],cluster=s$object$seurat_clusters,useNA="no"),stringsAsFactors=FALSE)
  z$percent <- ave(z$Freq,z$group,FUN=function(x) 100*x/sum(x))
  z
}
composition_plot <- function(s,field) {
  z <- composition_table(s,field)
  ggplot2::ggplot(z,ggplot2::aes(group,percent,fill=cluster))+ggplot2::geom_col()+
    ggplot2::labs(x=field,y="% within group",fill="Cluster")+plot_style()+
    ggplot2::theme(axis.text.x=ggplot2::element_text(angle=35,hjust=1))
}
connectivity_plot <- function(s) {
  if(is.null(s$connectivity) || !nrow(s$connectivity$table)) stop("No candidate links yet.")
  d <- s$connectivity$table
  # Only strongest returned candidate per ordered pair; not a sum across arbitrary panel.
  z <- aggregate(score~sender+receiver,d,max)
  ggplot2::ggplot(z,ggplot2::aes(receiver,sender,fill=score))+ggplot2::geom_tile(color="white")+
    ggplot2::scale_fill_gradient(low="#E5F1EF",high="#136E75")+
    ggplot2::labs(x="Receiver (cell type)",y="Sender (cell type)",fill="Max score")+plot_style()+
    ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45,hjust=1))+ggplot2::coord_equal()
}
audit_table <- function(s) {
  if(!length(s$audit)) return(data.frame())
  do.call(rbind,lapply(s$audit,function(e) data.frame(time=e$time,tool=e$tool,origin=e$origin,status=e$status,
        revision=e$revision,arguments=as.character(json(e$args)),message=if(is.null(e$message)) "" else e$message)))
}
