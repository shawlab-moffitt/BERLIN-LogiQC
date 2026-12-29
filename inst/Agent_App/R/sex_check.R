# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Sex-gene check: Xist / Tsix (female) and Y-chromosome genes (male) per cell, summarised per cluster and per sample.
# A tumour line or graft of the other sex than the host shows up as a sex-mismatched cluster; a cluster that mixes
# female and male calls suggests doublets or host and tumour cells together. Calls use raw counts, so they work before
# or after normalization. Nothing is removed or relabelled: the result is evidence for the scientist and the harmonizer.

sex_gene_panel <- list(
  female=c("XIST","TSIX"),
  male=c("RPS4Y1","DDX3Y","KDM5D","UTY","EIF1AY","USP9Y","ZFY","NLGN4Y","EIF2S3Y"))
sex_call_levels <- c("female-like","male-like","both","undetermined")
sex_call_colours <- c("female-like"="#C2405A","male-like"="#2E7DAF","both"="#8B6BB1","undetermined"="#C9CED3")

# Genes of each panel present in the data, matched case-insensitively (Xist, XIST); human and mouse symbols both count.
sex_genes_found <- function(features) {
  up <- toupper(features)
  lapply(sex_gene_panel,function(g) features[up %in% g])
}
sex_counts_matrix <- function(obj) {
  a <- if("RNA" %in% names(obj@assays)) "RNA" else SeuratObject::DefaultAssay(obj)
  ly <- tryCatch(SeuratObject::Layers(obj[[a]],search="counts"),error=function(e) "counts")
  if(length(ly)<=1) return(SeuratObject::LayerData(obj,assay=a,layer=ly[1] %||% "counts"))
  m <- lapply(ly,function(l) SeuratObject::LayerData(obj,assay=a,layer=l))
  feats <- Reduce(union,lapply(m,rownames))
  m <- lapply(m,function(x) {miss <- setdiff(feats,rownames(x)); if(length(miss)) x <- rbind(x,Matrix::Matrix(0,length(miss),ncol(x),sparse=TRUE,dimnames=list(miss,colnames(x)))); x[feats,,drop=FALSE]})
  x <- do.call(cbind,m); x[,colnames(obj),drop=FALSE]
}

# Per-cell call from UMI totals of each panel: female-like (Xist+ Y-), male-like (Y+ Xist-), both, or undetermined (neither).
# A cell with reads from both panels is called by the side that dominates (>= `dominance` times the other and >= 3 UMI), since a few
# stray reads (ambient RNA, an X homolog) are common; only cells where neither side dominates stay "both".
sex_cell_calls <- function(xist,y,min_umi=1,dominance=4) {
  f <- xist>=min_umi; m <- y>=min_umi; both <- f & m
  df <- both & xist>=dominance*y & xist>=3; dm <- both & y>=dominance*xist & y>=3
  factor(ifelse(df,"female-like",ifelse(dm,"male-like",ifelse(both,"both",ifelse(f,"female-like",ifelse(m,"male-like","undetermined"))))),levels=sex_call_levels)
}
# Reads and detecting cells per sex gene, and a caution when one Y gene carries most of the male signal.
sex_gene_stats <- function(x,g) {
  gs <- c(g$female,g$male); if(!length(gs)) return(list(table=NULL,caution=character()))
  t <- data.frame(gene=gs,panel=rep(c("female","male"),c(length(g$female),length(g$male))),
    cells_detected=as.integer(Matrix::rowSums(x[gs,,drop=FALSE]>0)),umi=as.numeric(Matrix::rowSums(x[gs,,drop=FALSE])),stringsAsFactors=FALSE)
  ym <- t[t$panel=="male",,drop=FALSE]; caution <- character()
  if(nrow(ym)>1 && sum(ym$umi)>=20) {top <- ym[which.max(ym$umi),]; sh <- top$umi/sum(ym$umi)
    if(sh>.8) caution <- paste0(round(100*sh),"% of Y-gene reads come from ",top$gene," alone; true male cells usually express several Y genes (",
      paste(setdiff(ym$gene,top$gene),collapse=", "),"). Check for reads from its X homolog",if(toupper(top$gene)=="DDX3Y") " (Ddx3x)" else ""," or ambient RNA before trusting male calls.")}
  list(table=t,caution=caution)
}
# Summarise calls in each group. Call = the sex of >= `purity` of the determined cells; mixed otherwise; undetermined when fewer
# than `min_determined` of the cells (or fewer than 10 cells) carry a call.
sex_group_table <- function(group,call,purity=.8,min_determined=.2) {
  group <- as.character(group); out <- lapply(split(seq_along(call),group),function(i) {
    tb <- table(factor(call[i],levels=sex_call_levels)); n <- length(i); det <- tb[["female-like"]]+tb[["male-like"]]
    fem <- if(det) tb[["female-like"]]/det else NA; both_pct <- 100*tb[["both"]]/n
    cl <- if(det<10 || det/n<min_determined) "undetermined" else if(fem>=purity) "female" else if(fem<=1-purity) "male" else "mixed"
    data.frame(n_cells=n,pct_female_like=round(100*tb[["female-like"]]/n,1),pct_male_like=round(100*tb[["male-like"]]/n,1),
      pct_both=round(both_pct,1),pct_undetermined=round(100*tb[["undetermined"]]/n,1),
      female_share_of_called=if(is.na(fem)) NA else round(100*fem,1),call=cl,stringsAsFactors=FALSE)})
  d <- cbind(group=names(out),do.call(rbind,out),stringsAsFactors=FALSE); rownames(d) <- NULL
  k <- suppressWarnings(as.numeric(d$group)); d[order(is.na(k),k,d$group),,drop=FALSE]
}

run_sex_check <- function(s,host_sex=c("unknown","female","male"),min_umi=1) {
  host_sex <- match.arg(host_sex); obj <- s$object
  g <- sex_genes_found(rownames(obj))
  if(!length(g$female) && !length(g$male)) stop("No sex-linked genes (Xist, Tsix or Y-chromosome genes) were found in this dataset.")
  x <- sex_counts_matrix(obj)
  xist <- if(length(g$female)) Matrix::colSums(x[g$female,,drop=FALSE]) else rep(0,ncol(x))
  y <- if(length(g$male)) Matrix::colSums(x[g$male,,drop=FALSE]) else rep(0,ncol(x))
  call <- sex_cell_calls(xist,y,min_umi); gst <- sex_gene_stats(x,g)
  obj$sex_call <- as.character(call); obj$sex_xist_umi <- as.numeric(xist); obj$sex_y_umi <- as.numeric(y)
  md <- obj@meta.data
  cl <- if("seurat_clusters" %in% names(md)) md$seurat_clusters else rep("all",ncol(obj))
  by_cluster <- sex_group_table(cl,call); names(by_cluster)[1] <- "cluster"
  sf <- intersect(c("sample","orig.ident"),names(md)); sf <- sf[vapply(sf,function(f) length(unique(md[[f]]))>1,TRUE)][1]
  by_sample <- if(!is.na(sf)) {z <- sex_group_table(md[[sf]],call); names(z)[1] <- "sample"; z} else NULL
  overall <- sex_group_table(rep("all",length(call)),call)
  # Reference sex: the host if declared, otherwise the call of the whole dataset (when it is clear).
  ref <- if(host_sex!="unknown") host_sex else if(overall$call %in% c("female","male")) overall$call else NA_character_
  flag <- function(callv) ifelse(callv=="mixed","mixed sex: possible doublets, or host and tumour/graft cells together",
    ifelse(!is.na(ref) & callv %in% c("female","male") & callv!=ref,paste0(callv," cells in a ",ref," host: candidate tumour, graft or donor cells"),""))
  by_cluster$flag <- flag(by_cluster$call); if(!is.null(by_sample)) by_sample$flag <- flag(by_sample$call)
  if(length(gst$caution)) {soft <- function(f) ifelse(nzchar(f),paste0(f," (male signal mostly from one Y gene: see caution)"),f)
    by_cluster$flag <- soft(by_cluster$flag); if(!is.null(by_sample)) by_sample$flag <- soft(by_sample$flag)}
  if(!length(g$female)) by_cluster$flag <- paste0(by_cluster$flag,ifelse(nzchar(by_cluster$flag),"; ",""),"no Xist/Tsix measured: female cells read as undetermined")
  if(!length(g$male)) by_cluster$flag <- paste0(by_cluster$flag,ifelse(nzchar(by_cluster$flag),"; ",""),"no Y genes measured: male cells read as undetermined")
  s$object <- obj
  s$sex_check <- list(run_id=paste0("sex_",format(Sys.time(),"%Y%m%d%H%M%S")),time=format(Sys.time(),tz="UTC",usetz=TRUE),
    genes=g,gene_stats=gst$table,caution=gst$caution,host_sex=host_sex,reference_sex=ref,min_umi=min_umi,sample_field=if(is.na(sf)) NULL else sf,
    overall=overall,by_cluster=by_cluster,by_sample=by_sample,cluster_field="seurat_clusters",n_cells=ncol(obj))
  s
}

# Aggregate-only summary for the agent and reports (no per-cell values).
sex_check_summary <- function(s) {
  z <- s$sex_check; if(is.null(z)) return(list(run=FALSE))
  list(run=TRUE,genes_female=z$genes$female,genes_male=z$genes$male,host_sex=z$host_sex,reference_sex=z$reference_sex,
    overall=z$overall[,setdiff(names(z$overall),"group")],by_cluster=z$by_cluster,by_sample=z$by_sample,gene_stats=z$gene_stats,caution=z$caution,
    note=paste("Per-cell call: female-like = Xist/Tsix UMI >= ",z$min_umi," and no Y-gene UMI; male-like = the reverse; a cell with both is called by the side with >= 4x the reads (and >= 3 UMI), else both; undetermined = neither.",
      "Cluster call = sex of >= 80% of the called cells; mixed otherwise. Low-depth cells and some cell types read as undetermined. Evidence only: nothing is removed or relabelled."))
}
# Flag for one cluster, used by the harmonizer; empty when the check has not run or the clusters have changed since.
sex_cluster_flag <- function(s,k) {
  z <- s$sex_check; if(is.null(z) || !identical(as.integer(z$n_cells),as.integer(ncol(s$object)))) return("")
  r <- z$by_cluster[z$by_cluster$cluster==as.character(k),,drop=FALSE]
  if(!nrow(r) || !nzchar(r$flag[1]) || startsWith(r$flag[1],"no ")) return("")
  sub(";.*$","",r$flag[1])
}

# Figure: share of each call per cluster (bars, with the cluster call above) and the calls on the UMAP.
sex_check_plot <- function(s) {
  z <- s$sex_check; if(is.null(z)) stop("Run the sex-gene check first.")
  b <- z$by_cluster; long <- do.call(rbind,lapply(seq_len(nrow(b)),function(i) data.frame(cluster=b$cluster[i],call=sex_call_levels,
    pct=c(b$pct_female_like[i],b$pct_male_like[i],b$pct_both[i],b$pct_undetermined[i]))))
  long$cluster <- factor(long$cluster,levels=b$cluster); long$call <- factor(long$call,levels=rev(sex_call_levels))
  lab <- data.frame(cluster=factor(b$cluster,levels=b$cluster),txt=ifelse(nzchar(b$flag) & !startsWith(b$flag,"no "),paste0(b$call," \u26A0"),b$call))
  p1 <- ggplot2::ggplot(long,ggplot2::aes(cluster,pct,fill=call))+ggplot2::geom_col(width=.75,colour="white",linewidth=.3)+
    ggplot2::geom_text(data=lab,ggplot2::aes(cluster,104,label=txt),inherit.aes=FALSE,size=3.3,fontface="bold",colour="#1F2A33")+
    ggplot2::scale_fill_manual(values=sex_call_colours,breaks=sex_call_levels,name="Cell call")+ggplot2::scale_y_continuous(limits=c(0,110),breaks=c(0,25,50,75,100))+
    ggplot2::labs(x="Cluster",y="% of cells",title="Sex-linked genes per cluster",
      subtitle=paste0("Female: ",if(length(z$genes$female)) paste(z$genes$female,collapse=", ") else "none","; male: ",if(length(z$genes$male)) paste(z$genes$male,collapse=", ") else "none",
        if(!is.na(z$reference_sex)) paste0(". Reference sex: ",z$reference_sex,if(z$host_sex=="unknown") " (from the whole dataset)" else " (declared host)") else ""))+
    pp_theme(12)+ggplot2::theme(legend.position="bottom")
  um <- tryCatch(SeuratObject::Embeddings(s$object,"umap")[,1:2],error=function(e) NULL)
  if(is.null(um)) return(p1)
  d <- data.frame(x=um[,1],y=um[,2],call=factor(s$object$sex_call,levels=sex_call_levels)); d <- d[order(d$call=="undetermined",decreasing=TRUE),]
  ps <- min(1.4,max(.15,9000/nrow(d)))
  p2 <- ggplot2::ggplot(d,ggplot2::aes(x,y,colour=call))+ggplot2::geom_point(size=ps,stroke=0,alpha=.85)+
    ggplot2::scale_colour_manual(values=sex_call_colours,breaks=sex_call_levels,name="Cell call",drop=FALSE)+
    ggplot2::coord_equal()+ggplot2::labs(x="UMAP_1",y="UMAP_2",title="Calls on the UMAP")+ggplot2::theme_void(base_size=12)+
    ggplot2::theme(plot.title=ggplot2::element_text(face="bold"),legend.position="none")
  patchwork::wrap_plots(p1,p2,widths=c(1.25,1))
}
