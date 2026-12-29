# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Figure provenance captions: every figure that shows clusters or groups names the metadata column it plots, and every
# UMAP / tSNE / PCA names the embedding (reduction) and what it was computed from. The caption is drawn inside the figure,
# so it also travels with downloads, reports and slides.

fp_command <- function(obj,fun,red) {
  cm <- tryCatch(obj@commands,error=function(e) list()); if(!length(cm)) return(NULL)
  hit <- Filter(function(x) {p <- tryCatch(x@params,error=function(e) list()); identical(p$reduction.name %||% NULL,red)},cm[grepl(paste0("^",fun),names(cm))])
  if(length(hit)) hit[[length(hit)]] else NULL
}
fp_dims <- function(d) {d <- d %||% integer(); if(!length(d)) "" else if(identical(as.integer(d),seq_len(max(d)))) paste0("dims 1\u2013",max(d)) else paste0(length(d)," dims")}

# "umap (RunUMAP on integrated, dims 1-20)"
fp_emb_desc <- function(s,red) {
  if(is.null(red) || !nzchar(red)) return("")
  obj <- s$object; if(!red %in% names(obj@reductions)) return(red)
  src <- switch(tolower(red),
    umap={c <- fp_command(obj,"RunUMAP",red); if(is.null(c)) "" else paste0("RunUMAP on ",c@params$reduction %||% "pca",if(nzchar(fp_dims(c@params$dims))) paste0(", ",fp_dims(c@params$dims)) else "")},
    tsne={c <- fp_command(obj,"RunTSNE",red); if(is.null(c)) "tSNE" else paste0("RunTSNE on ",c@params$reduction %||% "pca",if(nzchar(fp_dims(c@params$dims))) paste0(", ",fp_dims(c@params$dims)) else "")},
    pca={a <- tryCatch(obj[["pca"]]@assay.used,error=function(e) ""); paste0("principal components",if(nzchar(a)) paste0(" of ",a) else "",", ",ncol(SeuratObject::Embeddings(obj,red))," PCs")},
    integrated={m <- s$integration$method_label %||% s$integration$method %||% s$norm$integration %||% ""; paste0("batch-corrected PCA",if(nzchar(m)) paste0(" (",m,")") else "")},
    {c <- fp_command(obj,"RunUMAP",red); if(!is.null(c)) paste0("RunUMAP on ",c@params$reduction %||% "pca") else paste0(ncol(SeuratObject::Embeddings(obj,red))," dimensions")})
  if(nzchar(src)) paste0(red," (",src,")") else red
}

# "seurat_clusters (resolution 0.5 on integrated, 20 dims)" / "cluster_label (label per seurat_clusters)" / "sample"
fp_col_desc <- function(s,col) {
  if(is.null(col) || !nzchar(col) || identical(col,"none")) return("")
  if(col %in% c("cluster","seurat_clusters")) {
    z <- s$clustering; bits <- c(if(!is.null(z$active) && is.numeric(z$active)) paste("resolution",z$active),
      if(!is.null(z$reduction)) paste0("graph from ",z$reduction,if(!is.null(z$dims)) paste0(", ",z$dims," dims") else ""))
    if(identical(z$active,"imported")) bits <- "imported clustering"
    return(paste0("seurat_clusters",if(length(bits)) paste0(" (",paste(bits,collapse=", "),")") else ""))
  }
  if(col %in% unlist(s$cell_annotation$label_columns)) return(paste0(col," (researcher labels per seurat_clusters)"))
  switch(col,cluster_label="cluster_label (saved label per seurat_clusters)",
    harmonized_label="harmonized_label (harmonized call per seurat_clusters, not reviewed)",
    annotation_state="annotation_state (reviewed functional state per seurat_clusters)",col)
}

fp_caption <- function(s,group=NULL,reduction=NULL,split=NULL,gene=NULL,extra=NULL,group_label="Colour") {
  parts <- c(if(!is.null(reduction) && nzchar(reduction)) paste0("Embedding: ",fp_emb_desc(s,reduction)),
    if(!is.null(gene) && length(gene) && nzchar(gene[1])) paste0("Gene: ",paste(gene,collapse=", ")),
    if(nzchar(fp_col_desc(s,group))) paste0(group_label,": ",fp_col_desc(s,group)),
    if(nzchar(fp_col_desc(s,split))) paste0("Split by: ",fp_col_desc(s,split)),extra)
  parts <- parts[nzchar(parts)]; if(!length(parts)) return(NULL)
  paste(strwrap(paste(parts,collapse="  \u00b7  "),130),collapse="\n")
}

# Add the caption under a ggplot or patchwork; keeps any caption already there.
fp_add <- function(p,caption,size=11) {
  if(is.null(p) || is.null(caption) || !nzchar(caption)) return(p)
  th <- ggplot2::theme(plot.caption=ggplot2::element_text(size=size,colour="#5B6770",hjust=0,margin=ggplot2::margin(t=6)),plot.caption.position="plot")
  if(inherits(p,"patchwork")) {
    old <- tryCatch(p$patches$annotation$caption,error=function(e) NULL)
    return(p+patchwork::plot_annotation(caption=paste(c(if(length(old) && !inherits(old,"waiver")) old,caption),collapse="\n"),theme=th))
  }
  if(inherits(p,"ggplot")) {
    old <- p$labels$caption
    return(p+ggplot2::labs(caption=paste(c(if(is.character(old) && nzchar(old)) old,caption),collapse="\n"))+th)
  }
  p
}
fp_plot <- function(p,s,...) fp_add(p,fp_caption(s,...))
