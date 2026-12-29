# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
qc_require <- function(s) { if(is.null(s$qc_diagnostics)) stop("Run QC diagnostics first.");s$qc_diagnostics }
qc_sample <- function(m,n=20000L) {
  if(nrow(m)>n) m[unique(round(seq(1,nrow(m),length.out=n))),,drop=FALSE] else m
}
qc_depth_plot <- function(s) {
  d<-qc_require(s);m<-qc_sample(d$cells)
  m$review <- ifelse(d$flags[m$cell,"low_umi"]|d$flags[m$cell,"low_features"],"Low-depth flag","Other")
  if(!is.null(s$qc_preview)) m$review<-ifelse(s$qc_preview$keep[m$cell],"Would retain","Would remove")
  ggplot2::ggplot(m,ggplot2::aes(log10(umis+1),log10(features+1),color=review))+
    ggplot2::geom_point(alpha=.52,size=1)+ggplot2::scale_color_manual(values=c("Low-depth flag"="#c66b39","Other"="#187c82","Would retain"="#187c82","Would remove"="#c66b39"))+
    ggplot2::labs(x="log10(UMIs + 1)",y="log10(detected genes + 1)",color=NULL,
      subtitle="Each point is one column; plot capped at 20,000 evenly spaced rows.")+plot_style()
}
qc_mito_depth_plot <- function(s) {
  d<-qc_require(s);m<-qc_sample(d$cells)
  if(all(is.na(m$mt_pct))) stop("No usable mitochondrial values.")
  ggplot2::ggplot(m,ggplot2::aes(log10(umis+1),mt_pct,color=group))+
    ggplot2::geom_point(alpha=.5,size=1)+ggplot2::labs(x="log10(UMIs + 1)",y="Mitochondrial UMI %",
      color="Capture",subtitle="Depth and mitochondrial expression can be related to biology and technical quality.")+plot_style()+
    ggplot2::theme(legend.position=if(length(unique(m$group))<=12) "right" else "none")
}
qc_capture_plot <- function(s) {
  d<-qc_require(s);m<-qc_sample(d$cells)
  top<-head(d$groups$group[order(-d$groups$cells)],20)
  m<-m[m$group %in% top,,drop=FALSE]
  fields<-c("umis","features","mt_pct","ribo_pct","hb_pct","stress_pct","features_per_umi","top20_pct")
  lab<-c("log10 UMI + 1","log10 Genes + 1","Mitochondrial %","Ribosomal %","Hemoglobin %","Stress panel %","Features / UMI","Top 20 UMI %")
  z<-do.call(rbind,lapply(seq_along(fields),function(i) {
    v<-m[[fields[i]]];if(i<=2) v<-log10(v+1)
    data.frame(group=m$group,metric=lab[i],value=v)
  }))
  z<-z[is.finite(z$value),,drop=FALSE]
  z$metric <- factor(z$metric,levels=lab)
  pp_box(data.frame(x=factor(z$group,levels=top),y=z$value,metric=z$metric),max_pts=250,box_width=.55,facet="metric")+
    ggplot2::facet_wrap(~metric,scales="free_y",ncol=2)+ggplot2::labs(x="Anonymized capture (up to 20 largest)",y=NULL,
      subtitle="Box: median and interquartile range; dots: up to 250 cells per capture.")+pp_theme(12)+
    ggplot2::theme(axis.text.x=ggplot2::element_text(angle=if(length(top)>4) 40 else 0,hjust=if(length(top)>4) 1 else .5))
}
qc_flag_plot <- function(s) {
  d<-qc_require(s);z<-d$flag_counts
  z<-z[z$evaluable_columns>0,,drop=FALSE]
  if(!nrow(z)) stop("No evaluable adaptive flags.")
  ggplot2::ggplot(z,ggplot2::aes(reorder(flag,percent_original_columns),percent_original_columns))+ggplot2::geom_col(fill="#c7884b")+
    ggplot2::coord_flip()+ggplot2::labs(x=NULL,y="% of original columns flagged",subtitle="Flags overlap; they are not automatic exclusion criteria.")+plot_style()
}
qc_retention_plot <- function(s) {
  q<-if(!is.null(s$qc_preview)) s$qc_preview$summary else if(!is.null(s$qc_applied)) s$qc_applied$summary else NULL
  if(is.null(q)) stop("Preview filters first.")
  d<-q$groups;d<-head(d[order(d$retained_pct),],25)
  z<-rbind(data.frame(group=d$group,status="Retained",n=d$retained),data.frame(group=d$group,status="Removed",n=d$removed))
  ggplot2::ggplot(z,ggplot2::aes(group,n,fill=status))+ggplot2::geom_col(position="fill")+
    ggplot2::scale_fill_manual(values=c(Retained="#187c82",Removed="#d49b72"))+
    ggplot2::scale_y_continuous(labels=function(x) paste0(round(x*100),"%"))+
    ggplot2::labs(x="Capture (up to 25 groups with lowest retention)",y="Fraction of columns",fill=NULL)+plot_style()+
    ggplot2::theme(axis.text.x=ggplot2::element_text(angle=40,hjust=1))
}
qc_sensitivity_plot <- function(s) {
  d<-qc_require(s)
  ggplot2::ggplot(d$sensitivity,ggplot2::aes(mad,retained_pct,color=method,group=method))+
    ggplot2::geom_line(linewidth=1)+ggplot2::geom_point(size=3)+ggplot2::scale_color_manual(values=c("#187c82","#c7884b"))+
    ggplot2::labs(x="MAD multiplier",y="% retained",color=NULL,
      subtitle="Lower UMI / gene thresholds; high MT only in confirmed whole-cell mode. No doublet removal.")+plot_style()
}
qc_doublet_plot <- function(s) {
  if(is.null(s$qc_doublets)) stop("No scDblFinder scores.")
  d<-s$qc_doublets$calls
  ggplot2::ggplot(d,ggplot2::aes(score,fill=class))+ggplot2::geom_histogram(bins=30,position="identity",alpha=.72)+
    ggplot2::labs(x="scDblFinder score",y="Scored cells",fill="Prediction")+plot_style()
}
qc_pc_plot <- function(s) {
  if(is.null(s$qc_post)) stop("Run post-cluster QC review.")
  d<-s$qc_post$correlations
  ggplot2::ggplot(d,ggplot2::aes(pc,metric,fill=rho))+ggplot2::geom_tile(color="white")+
    ggplot2::scale_fill_gradient2(low="#4668a0",mid="white",high="#c06b33",midpoint=0,limits=c(-1,1),na.value="grey90")+
    ggplot2::labs(x="Principal component",y=NULL,fill="Spearman rho")+plot_style()
}
qc_umap_plot <- function(s,metric="mt_pct") {
  need(s,"clustered"); d<-qc_require(s)
  m<-d$cells[colnames(s$object),,drop=FALSE]; emb<-Seurat::Embeddings(s$object,"umap")
  if(!metric %in% names(m) || all(is.na(m[[metric]]))) stop("Metric unavailable.")
  z<-data.frame(x=emb[rownames(m),1],y=emb[rownames(m),2],value=m[[metric]])
  ggplot2::ggplot(qc_sample(z),ggplot2::aes(x,y,color=value))+ggplot2::geom_point(size=.8,alpha=.8)+
    ggplot2::scale_color_viridis_c(na.value="grey80")+ggplot2::labs(x="UMAP 1",y="UMAP 2",color=metric)+plot_style()
}
