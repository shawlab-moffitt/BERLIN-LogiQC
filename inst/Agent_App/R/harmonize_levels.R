# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Annotation per clustering resolution.
# 1. Every cluster-level annotation column is also written with the resolution it describes, e.g.
#    harmonized_label_res_0.5, final_cell_type_res_0.5, functional_program_res_0.5. The unsuffixed columns
#    (harmonized_label, final_cell_type, ...) always describe the active resolution.
# 2. harmonize_all_levels() annotates every kept resolution (0.2, 0.5, 1.0, 2.0) automatically with the same rules
#    as the harmonized annotation (identity = consensus of methods + declared sort; state = enriched program), each
#    on its own clusters: markers, marker-panel ranking, cell-level reference calls (re-summarized per cluster),
#    program enrichment and the rules are recomputed per level. Optional: an AI review per level. Nothing is staged
#    or approved for the non-active levels; they are proposals for comparison.

level_suffix <- function(r) paste0("res_",cl_fmt(r))
level_tag_cols <- c("harmonized_label","harmonized_identity","harmonized_state","harmonized_confidence",
  "functional_program","functional_program_2nd","final_cell_type","final_cell_type_status","final_identity_program")

level_tag_columns <- function(s) {
  r <- s$clustering$active; if(is.null(r) || is.null(s$object)) return(s)
  for(k in intersect(level_tag_cols,names(s$object[[]]))) s$object[[paste0(k,"_",level_suffix(r))]] <- s$object[[k]][,1]
  s
}

# A copy of the state seen at another resolution: clusters switched, cluster-level results removed,
# cell-level reference calls re-summarized for the new clusters, program enrichment re-aggregated from cell scores.
level_view <- function(s,r) {
  t <- s; obj <- t$object; obj$seurat_clusters <- factor(obj[[cl_col(r)]][,1]); Seurat::Idents(obj) <- "seurat_clusters"; t$object <- obj
  t$clustering$active <- r; t$markers <- NULL; t$berlin$dotplot <- NULL; t$feature <- NULL; t$tam <- NULL
  ctx <- t$cell_annotation$context; t <- ann_invalidate(t,"Level view"); t$cell_annotation$context <- ctx
  runs <- Filter(function(x) !identical(x$scope,"cluster") && !is.null(x$predictions) && "unit" %in% names(x$predictions),s$reference$runs %||% list())
  cl <- setNames(as.character(obj$seurat_clusters),colnames(obj))
  t$reference$runs <- lapply(runs,function(x) {p <- x$predictions; p$cluster <- unname(cl[as.character(p$unit)]); p <- p[!is.na(p$cluster),,drop=FALSE]
    x$predictions <- p; x$summary <- ref_summarize(p,x$scope,x$provenance$gate_label %||% NULL,table(cl)); x})
  if(!is.null(s$programs)) t <- prog_reaggregate(t)
  t
}
prog_reaggregate <- function(s) {
  z <- s$programs; cols <- intersect(names(z$labels),names(s$object[[]])); if(!length(cols)) {s$programs <- NULL; return(s)}
  m <- as.matrix(s$object[[cols]]); lab <- z$labels[cols]; cl <- as.character(s$object$seurat_clusters)
  ks <- unique(cl); ks <- ks[order(suppressWarnings(as.numeric(ks)),ks)]
  mu <- t(vapply(ks,function(k) colMeans(m[cl==k,,drop=FALSE]),numeric(ncol(m)))); rownames(mu) <- ks; zz <- scale(mu); zz[is.na(zz)] <- 0
  pick <- function(i,rank) {o<-order(-zz[i,]); if(zz[i,o[rank]]<0.5) "No dominant program" else unname(lab[colnames(zz)[o[rank]]])}
  tab <- data.frame(cluster=ks,identity="not annotated",cells=as.integer(table(cl)[ks]),prioritized_program=vapply(seq_along(ks),pick,"",rank=1),
    z_top=round(apply(zz,1,max),2),second_program=vapply(seq_along(ks),pick,"",rank=2),z_second=round(apply(zz,1,function(x) sort(x,decreasing=TRUE)[2]),2),stringsAsFactors=FALSE)
  s$object$functional_program <- tab$prioritized_program[match(cl,tab$cluster)]; s$object$functional_program_2nd <- tab$second_program[match(cl,tab$cluster)]
  z$table <- tab; z$cluster_means <- round(mu,4); z$z <- round(zz,2); s$programs <- z; s
}

# Write the per-level columns of a stored level result into the object (using that level's cluster column).
level_write <- function(s,res) {
  x <- s$cell_annotation$harmonized_levels[[res]]; if(is.null(x)) return(s)
  h <- x$table; cl <- as.character(s$object[[cl_col(x$resolution)]][,1]); j <- match(cl,h$cluster); sfx <- paste0("_",res)
  s$object[[paste0("harmonized_label",sfx)]] <- h$harmonized_label[j]; s$object[[paste0("harmonized_identity",sfx)]] <- h$identity[j]
  s$object[[paste0("harmonized_state",sfx)]] <- h$state[j]; s$object[[paste0("harmonized_confidence",sfx)]] <- h$confidence[j]
  if(!is.null(x$programs)) {p <- x$programs; jp <- match(cl,p$cluster)
    s$object[[paste0("functional_program",sfx)]] <- p$prioritized_program[jp]; s$object[[paste0("functional_program_2nd",sfx)]] <- p$second_program[jp]}
  if(!identical(x$resolution,s$clustering$active)) {s$object[[paste0("final_cell_type",sfx)]] <- h$harmonized_label[j]
    s$object[[paste0("final_cell_type_status",sfx)]] <- rep(paste0("Harmonized, ",x$source," (not reviewed)"),length(j))}
  s
}

# mode "full": markers + marker-panel ranking + reference calls + programs per level (~30 s per level for 3,000 cells).
# mode "fast": no markers or ranking; identity from the cell-level reference calls (scFlowGate, SingleR cell mode, scGate,
#   Azimuth) re-summarized per cluster, state from program enrichment re-aggregated from the cell scores (about 1 s per level),
#   with the stricter finer-label rule (see harmonize_annotation).
# levels: "all", "others" (every kept level except the active one) or numeric resolutions.
harmonize_all_levels <- function(s,levels=NULL,ai=FALSE,config=NULL,send=NULL,progress=function(m) NULL,marker_args=NULL,mode="full") {
  if(!mode %in% c("full","fast")) stop("mode must be full or fast.")
  need(s,"clustered"); if(!cl_levels_available(s)) stop("Cluster the data first (step 5) to build the resolution levels.")
  if(!isTRUE(s$cell_annotation$context$confirmed)) stop("Confirm the annotation context (species, specimen, sorted population) first.")
  lv <- if(is.null(levels) || identical(levels,"all")) s$clustering$levels else if(identical(levels,"others")) setdiff(s$clustering$levels,s$clustering$active) else as.numeric(levels)
  if(identical(mode,"fast") && !length(Filter(function(x) !identical(x$scope,"cluster"),s$reference$runs %||% list())) && is.null(s$programs))
    stop("Fast mode needs cell-level reference calls (e.g. scFlowGate or SingleR) or functional programs; use mode full.")
  bad <- setdiff(lv,s$clustering$levels); if(length(bad)) stop(paste0("Choose kept resolutions: ",paste(s$clustering$levels,collapse=", "),"."))
  ma <- marker_args %||% {a <- Filter(function(e) identical(e$tool,"find_markers") && identical(e$status,"OK"),s$audit %||% list()); if(length(a)) a[[length(a)]]$args else list(min_pct=0.1,logfc=0.25,max_cells=500)}
  ma <- ma[intersect(names(ma),c("min_pct","logfc","max_cells"))]; if(is.null(ma$max_cells)) ma$max_cells <- 500
  out <- s$cell_annotation$harmonized_levels %||% list()
  for(r in lv) {res <- level_suffix(r); progress(paste0("Resolution ",cl_fmt(r),": markers, ranking and rules"))
    if(identical(r,s$clustering$active) && !is.null(s$cell_annotation$harmonized)) {h <- harm_current(s); src <- s$cell_annotation$harmonized$source; pr <- s$programs$table
    } else {
      t <- level_view(s,r)
      if(identical(mode,"full")) {
        d <- dispatch(t,"find_markers",ma,"manual"); if(!isTRUE(d$result$ok)) stop(paste0("Markers at resolution ",cl_fmt(r)," failed: ",d$result$error)); t <- d$state
        d <- dispatch(t,"rank_cell_identities",list(),"manual"); if(isTRUE(d$result$ok)) t <- d$state}
      t <- harmonize_annotation(t,strict=identical(mode,"fast"))
      if(isTRUE(ai)) {progress(paste0("Resolution ",cl_fmt(r),": AI review")); t <- ann_ai_harmonize(t,config=config,send=send)}
      h <- harm_current(t); src <- t$cell_annotation$harmonized$source; pr <- t$programs$table
    }
    if(!identical(r,s$clustering$active) || is.null(s$cell_annotation$harmonized)) src <- paste0(src,", ",mode," mode")
    out[[res]] <- list(resolution=r,n_clusters=length(unique(h$cluster)),table=h,programs=pr,source=src,active=identical(r,s$clustering$active),mode=mode,
      time=format(Sys.time(),tz="UTC",usetz=TRUE))
    s$cell_annotation$harmonized_levels <- out; s <- level_write(s,res)
  }
  s
}

level_summary <- function(s) {
  L <- s$cell_annotation$harmonized_levels; if(!length(L)) return(NULL)
  do.call(rbind,lapply(names(L),function(n) {x <- L[[n]]; h <- x$table
    data.frame(resolution=cl_fmt(x$resolution),column_suffix=n,cluster=h$cluster,n_cells=h$n_cells,harmonized_label=h$harmonized_label,
      confidence=h$confidence,source=x$source,active=x$active,stringsAsFactors=FALSE)}))
}

# UMAP per resolution coloured by that level's harmonized label, one panel and legend per level.
level_umap_grid <- function(s) {
  L <- s$cell_annotation$harmonized_levels; if(!length(L)) stop("Annotate the resolutions first.")
  u <- Seurat::Embeddings(s$object,"umap")
  ps <- lapply(names(L),function(n) {x <- L[[n]]; v <- s$object[[paste0("harmonized_label_",n)]][,1]
    d <- data.frame(x=u[,1],y=u[,2],label=paste0(s$object[[cl_col(x$resolution)]][,1]," \u00b7 ",v))
    d$label <- factor(d$label,levels=unique(d$label[order(suppressWarnings(as.numeric(sub(" .*","",d$label))))]))
    ggplot2::ggplot(d,ggplot2::aes(x,y,colour=label))+ggplot2::geom_point(size=.25,alpha=.7)+
      ggplot2::guides(colour=ggplot2::guide_legend(override.aes=list(size=2.5),ncol=1))+
      ggplot2::labs(title=paste0(n," (",x$n_clusters," clusters)",if(isTRUE(x$active)) " \u2014 active" else ""),x="UMAP 1",y="UMAP 2",colour=NULL)+
      ggplot2::theme_minimal(base_size=10)+ggplot2::theme(aspect.ratio=1,legend.text=ggplot2::element_text(size=7),legend.key.height=grid::unit(9,"pt"),
        plot.title=ggplot2::element_text(face="bold"))})
  patchwork::wrap_plots(ps,ncol=2)
}
