# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Adds the provenance caption (metadata column, embedding) to figure functions defined elsewhere. Sourced after every figure
# file. Each entry: function name -> function(args of that figure) returning the caption fields. Wrapped once; failures in
# a caption never stop the figure.
fp_grp <- function(g) if(is.null(g) || identical(g,"cluster")) "seurat_clusters" else g
fp_captioners <- list(
  harm_gene_dotplot=function(s,...) list(group="seurat_clusters",extra="Dot size: % of cells detecting the gene; colour: z-scored mean expression; cluster names are the harmonized labels",group_label="Groups"),
  harm_gene_dotplot_split=function(s,...) list(group="seurat_clusters",split=s$cell_annotation$harmonized$gene_evidence$split %||% NULL,group_label="Groups"),
  be_dot_fig=function(s,color="scaled",labels=TRUE,style="scpubr",group_by="cluster",split_by="none",...) list(group=fp_grp(group_by),split=split_by,group_label="Groups"),
  sex_check_plot=function(s,...) list(group="seurat_clusters",reduction=if("umap" %in% names(s$object@reductions)) "umap" else NULL,
    extra=paste0("Colour: sex_call (from ",paste(c(s$sex_check$genes$female,s$sex_check$genes$male),collapse=", "),"); bars also by ",s$sex_check$sample_field %||% "sample"),group_label="Bars"),
  fx_plot=function(s,feature,source="auto",type="violin",group_by="cluster",cond_field=NULL,...) list(group=fp_grp(group_by),split=cond_field,
    reduction=if(identical(type[1],"umap")) "umap" else NULL,group_label=if(identical(type[1],"umap")) "Groups" else "Groups (x axis)"),
  traj_plot_umap=function(s,color_by="pseudotime",lineage="average",cond_field=NULL) list(reduction=if("umap" %in% names(s$object@reductions)) "umap" else s$trajectory$reduction,
    group=if(identical(color_by,"pseudotime")) NULL else fp_grp(s$trajectory$group_by),split=cond_field,
    extra=paste0("Trajectory fit on ",s$trajectory$reduction,", groups from ",fp_grp(s$trajectory$group_by))),
  traj_plot_density=function(s,cond_field,...) list(split=cond_field,extra=paste0("Pseudotime from ",s$trajectory$reduction)),
  integration_umaps=function(s,color="batch") list(reduction="umap",group=if(identical(color[1],"batch")) s$integration$batch_field else "seurat_clusters",
    extra="Left: UMAP of the unintegrated PCA; right: UMAP of the integrated reduction (active)"),
  cl_umap_grid=function(s) list(reduction="umap",extra=paste0("Panels: columns ",paste(vapply(s$clustering$levels,cl_col,""),collapse=", "))),
  level_umap_grid=function(s) list(reduction="umap",extra=paste0("Panels: harmonized_label_<resolution> columns")),
  qc_umap_plot=function(s,metric="mt_pct") list(reduction="umap",extra=paste0("Colour: QC metric ",metric)),
  qc_group_umap=function(s,res) list(reduction="umap",group=res$group_col),
  qc_group_plot=function(s,res) list(group=res$group_col,group_label="Groups"),
  qc_pc_plot=function(s) list(reduction="pca",extra="Spearman correlation of each PC with the QC metrics"),
  composition_plot=function(s,field) list(group="seurat_clusters",extra=paste0("Bars: ",field),group_label="Fill"),
  cmp_composition_plot=function(s,...) {z <- s$condition$composition; list(group=fp_grp(z$group_by),split=z$bars_by,group_label="Groups",
    extra=if(!is.null(z$condition_field)) paste0("Condition column: ",z$condition_field) else NULL)},
  us_gene_plot=function(s,features,style="plain",reduction="umap",split="none",...) list(reduction=reduction,split=split,gene=features),
  tam_plot=function(s) list(group="seurat_clusters",group_label="Groups"),
  prog_heatmap=function(s) list(group="seurat_clusters",group_label="Groups")
)
fp_wrap_all <- function(env=globalenv()) {
  for(nm in names(fp_captioners)) {
    if(!exists(nm,envir=env,mode="function",inherits=FALSE)) next
    f <- get(nm,envir=env); if(isTRUE(attr(f,"fp_wrapped"))) next
    g <- fp_make_wrapper(f,fp_captioners[[nm]]); attr(g,"fp_wrapped") <- TRUE; assign(nm,g,envir=env)
  }
  invisible(TRUE)
}
# Wrapper with the original signature so named and positional calls behave exactly as before.
fp_make_wrapper <- function(f0,cap) {
  fm <- formals(f0); nms <- names(fm)
  call_args <- lapply(nms,function(n) if(n=="...") quote(...) else as.name(n)); names(call_args) <- ifelse(nms=="...","",nms)
  w <- function() NULL; formals(w) <- fm
  body(w) <- bquote({
    p <- .(as.call(c(list(f0),call_args)))
    tryCatch(fp_add(p,do.call(fp_caption,c(list(s),.(as.call(c(list(cap),call_args)))))),error=function(e) p)
  })
  environment(w) <- globalenv(); w
}
fp_wrap_all()
