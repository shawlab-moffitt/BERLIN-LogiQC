# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Trajectory analysis with slingshot (Street et al. 2018): lineages through the clusters, pseudotime per lineage,
# gene / score trends along pseudotime, a pseudotime heatmap of scores (UCell / programs) or genes, and a
# replicate-aware comparison of where cells of each condition sit along each lineage.

traj_available <- function() requireNamespace("slingshot",quietly=TRUE)
traj_install_hint <- function() "Install slingshot: BiocManager::install('slingshot') (or Rscript install_reference_optional.R trajectory)."

# Suggested start: the group with the highest naive / stem-like (TCF1) program score, when programs were scored.
traj_suggest_start <- function(s,labels) {m <- s$object[[]]; k <- grep("^prog_(Naive|Stemness)",names(m),value=TRUE); if(!length(k)) return(NULL)
  sc <- rowMeans(as.matrix(m[,k,drop=FALSE])); ok <- !is.na(labels); mu <- tapply(sc[ok],labels[ok],mean); n <- table(labels[ok])
  mu <- mu[names(n)[n>=20]]; if(!length(mu)) NULL else names(which.max(mu))}

traj_reductions <- function(s) {r <- names(s$object@reductions)
  c(if("umap" %in% r) c("UMAP (2-D; curves drawn exactly)"="umap"),if(!is.null(s$clustering$reduction) && s$clustering$reduction %in% r)
    stats::setNames(s$clustering$reduction,paste0(toupper(s$clustering$reduction)," (",length(s$clustering$dims %||% 1:20)," dims used for clustering)")),
    if("pca" %in% r && !identical(s$clustering$reduction,"pca")) c("PCA (first 20 dims)"="pca"))}

# group_by: grouping used as slingshot's clusters; groups: limit to these groups (e.g. one lineage, such as CD8 T cells only).
run_trajectory <- function(s,group_by="cluster",reduction="umap",start="auto",ends=character(),groups=character(),min_cells=20) {
  need(s,"clustered"); if(!traj_available()) stop(traj_install_hint())
  lab <- fx_groups(s,group_by); keep <- !is.na(lab); if(length(groups)) keep <- keep & lab %in% groups
  tab <- table(lab[keep]); small <- names(tab)[tab<min_cells]; keep <- keep & !lab %in% small
  if(length(unique(lab[keep]))<2) stop("A trajectory needs at least 2 groups with ",min_cells,"+ cells.")
  if(!reduction %in% names(s$object@reductions)) stop("Unknown reduction: ",reduction)
  emb <- Seurat::Embeddings(s$object,reduction)
  dims <- if(identical(reduction,"umap")) 1:2 else if(identical(reduction,s$clustering$reduction)) intersect(s$clustering$dims %||% 1:20,seq_len(ncol(emb))) else seq_len(min(20,ncol(emb)))
  X <- emb[keep,dims,drop=FALSE]; cl <- lab[keep]
  start_note <- NULL
  if(identical(start,"auto")) {st <- traj_suggest_start(s,ifelse(keep,lab,NA)); start_note <- if(!is.null(st)) paste0("Start group chosen automatically: ",st," (highest naive / stem-like TCF1 program score).") else "No start group given: slingshot chose the root from the cluster tree; set one if the direction matters."
    start <- st}
  if(!is.null(start) && !start %in% cl) stop("Start group not in the analysed cells: ",start)
  ends <- intersect(ends,unique(cl))
  sds <- slingshot::slingshot(X,clusterLabels=cl,start.clus=start,end.clus=if(length(ends)) ends else NULL)
  pt <- slingshot::slingPseudotime(sds); w <- slingshot::slingCurveWeights(sds); lin <- slingshot::slingLineages(sds)
  colnames(pt) <- colnames(w) <- names(lin) <- paste0("Lineage",seq_along(lin))
  avg <- rowSums(pt*w,na.rm=TRUE)/pmax(rowSums(w*!is.na(pt)),1e-9); avg[rowSums(!is.na(pt))==0] <- NA
  # Curves on the UMAP: exact for a UMAP fit, otherwise the mean UMAP position of cells along each lineage's pseudotime.
  um <- if("umap" %in% names(s$object@reductions)) Seurat::Embeddings(s$object,"umap")[keep,1:2,drop=FALSE] else X[,1:2,drop=FALSE]
  crv <- lapply(seq_along(lin),function(i) {if(identical(reduction,"umap")) {c0 <- slingshot::slingCurves(sds)[[i]]; d <- c0$s[c0$ord,1:2,drop=FALSE]}
    else {# lineage drawn through the UMAP centroids of its groups, in lineage order, smoothed
      cen <- t(vapply(lin[[i]],function(g) apply(um[cl==g,,drop=FALSE],2,stats::median),numeric(2)))
      d <- if(nrow(cen)>=3) {k <- seq_len(nrow(cen)); tt <- seq(1,nrow(cen),length.out=20*nrow(cen)); cbind(stats::spline(k,cen[,1],xout=tt,method="natural")$y,stats::spline(k,cen[,2],xout=tt,method="natural")$y)} else cen}
    data.frame(lineage=names(lin)[i],x=d[,1],y=d[,2],step=seq_len(nrow(d)))})
  obj <- s$object; old <- grep("^slingshot_",names(obj[[]]),value=TRUE); for(k in old) obj[[k]] <- NULL
  full <- function(v) {o <- rep(NA_real_,ncol(obj)); o[keep] <- v; o}
  for(i in seq_along(lin)) obj[[paste0("slingshot_pt_",names(lin)[i])]] <- full(pt[,i])
  obj$slingshot_pt <- full(avg)
  s$object <- obj
  s$trajectory <- list(lineages=lin,curves=do.call(rbind,crv),group_by=group_by,reduction=reduction,dims=dims,start=start,ends=ends,groups=groups,
    excluded_small=small,n_cells=sum(keep),start_note=start_note,weights=w,cells=colnames(obj)[keep],time=format(Sys.time(),"%Y-%m-%d %H:%M"))
  s
}
traj_lineage_table <- function(s) {t <- s$trajectory; if(is.null(t)) return(data.frame())
  m <- s$object[[]]; data.frame(lineage=names(t$lineages),path=vapply(t$lineages,paste,"",collapse=" \u2192 "),
    cells=vapply(names(t$lineages),function(l) sum(t$weights[,l]>0.5,na.rm=TRUE),0),
    max_pseudotime=vapply(names(t$lineages),function(l) round(max(m[[paste0("slingshot_pt_",l)]],na.rm=TRUE),2),0),stringsAsFactors=FALSE)}
traj_pt <- function(s,lineage="average") {m <- s$object[[]]; col <- if(identical(lineage,"average")) "slingshot_pt" else paste0("slingshot_pt_",lineage)
  if(!col %in% names(m)) stop("Run the trajectory first."); v <- m[[col]]
  if(!identical(lineage,"average")) {w <- rep(0,nrow(m)); names(w) <- rownames(m); w[s$trajectory$cells] <- s$trajectory$weights[,lineage]; v[w<=0.5] <- NA}
  v}

# ---- Plots ----
traj_plot_umap <- function(s,color_by="pseudotime",lineage="average",cond_field=NULL) {
  t <- s$trajectory; if(is.null(t)) stop("Run the trajectory first.")
  xy <- Seurat::Embeddings(s$object,if("umap" %in% names(s$object@reductions)) "umap" else t$reduction)[,1:2]
  df <- data.frame(x=xy[,1],y=xy[,2],pt=traj_pt(s,lineage),g=fx_groups(s,t$group_by))
  if(!is.null(cond_field)) df$cond <- factor(as.character(s$object[[cond_field]][,1]),levels=fx_cond_levels(s,cond_field,unique(as.character(s$object[[cond_field]][,1]))))
  cv <- t$curves; if(!identical(lineage,"average")) cv <- cv[cv$lineage==lineage,,drop=FALSE]
  ps <- max(0.15,min(1.2,8000/nrow(df)))
  if(identical(color_by,"pseudotime")) df <- df[order(!is.na(df$pt),df$pt),]
  p <- ggplot2::ggplot(df,ggplot2::aes(x,y))
  if(identical(color_by,"pseudotime")) {p <- p+ggplot2::geom_point(ggplot2::aes(colour=pt),size=ps,stroke=0)+
      ggplot2::scale_colour_viridis_c(option="plasma",na.value="#E3E6E8",name="Pseudotime")}
  else p <- p+ggplot2::geom_point(ggplot2::aes(colour=g),size=ps,stroke=0)+ggplot2::guides(colour=ggplot2::guide_legend(title=NULL,override.aes=list(size=3)))
  ends <- do.call(rbind,lapply(split(cv,cv$lineage),function(d) d[nrow(d),]))
  p <- p+ggplot2::geom_path(data=cv,ggplot2::aes(x,y,group=lineage),linewidth=1.1,colour="black",
      arrow=grid::arrow(length=grid::unit(.12,"inches"),type="closed"),inherit.aes=FALSE)+
    (if(requireNamespace("ggrepel",quietly=TRUE)) ggrepel::geom_label_repel(data=ends,ggplot2::aes(x,y,label=sub("Lineage","L",lineage)),size=3,label.padding=grid::unit(.12,"lines"),
        min.segment.length=0,max.overlaps=Inf,seed=1,inherit.aes=FALSE) else ggplot2::geom_label(data=ends,ggplot2::aes(x,y,label=sub("Lineage","L",lineage)),size=3,inherit.aes=FALSE))+
    ggplot2::coord_equal()+ggplot2::labs(x="UMAP_1",y="UMAP_2",title=paste0("Slingshot trajectory",if(!identical(lineage,"average")) paste0(" \u00b7 ",lineage) else ""),
      subtitle=paste0("Fitted on ",toupper(t$reduction)," with ",t$group_by," as clusters; start: ",t$start %||% "chosen by slingshot",
        if(!identical(t$reduction,"umap")) "; lines join the lineage's group centroids on the UMAP" else ""))+
    ggplot2::theme_classic(base_size=11)+ggplot2::theme(axis.text=ggplot2::element_blank(),axis.ticks=ggplot2::element_blank(),plot.title=ggplot2::element_text(face="bold"))
  if(!is.null(cond_field)) p <- p+ggplot2::facet_wrap(~cond)
  p
}

# Feature values (genes or metadata scores) along one lineage's pseudotime.
traj_feature_matrix <- function(s,features) {
  vals <- lapply(features,function(f) tryCatch(fx_values(s,f),error=function(e) NULL)); ok <- !vapply(vals,is.null,TRUE) & vapply(vals,function(v) identical(v$type,"numeric"),TRUE)
  if(!any(ok)) stop("None of these is a gene or numeric metadata column.")
  m <- do.call(cbind,lapply(vals[ok],`[[`,"values")); colnames(m) <- vapply(vals[ok],`[[`,"","label"); m}
traj_plot_trends <- function(s,features,lineage="Lineage1",cond_field=NULL,scale=FALSE,points=TRUE,max_points=4000) {
  pt <- traj_pt(s,lineage); m <- traj_feature_matrix(s,features); ok <- !is.na(pt)
  if(sum(ok)<30) stop("Too few cells on ",lineage,".")
  cond <- if(!is.null(cond_field)) as.character(s$object[[cond_field]][,1]) else rep("All cells",length(pt))
  d <- do.call(rbind,lapply(colnames(m),function(g) {v <- m[ok,g]; if(scale) v <- (v-mean(v))/max(stats::sd(v),1e-9); data.frame(feature=g,pt=pt[ok],v=v,cond=cond[ok])}))
  d$feature <- factor(d$feature,levels=colnames(m))
  if(!is.null(cond_field)) d$cond <- factor(d$cond,levels=fx_cond_levels(s,cond_field,unique(d$cond)))
  set.seed(1); dp <- if(nrow(d)>max_points*ncol(m)) d[sample(nrow(d),max_points*ncol(m)),] else d
  pal <- c("#2E6DA4","#C0392B","#3C8D5A","#8E5EA2","#D98E04","#5B6770")
  p <- ggplot2::ggplot(d,ggplot2::aes(pt,v,colour=cond))+
    (if(points) ggplot2::geom_point(data=dp,size=.35,alpha=.25,stroke=0) else NULL)+
    ggplot2::geom_smooth(method="gam",formula=y~s(x,k=6,bs="cs"),se=TRUE,linewidth=1)+
    ggplot2::facet_wrap(~feature,scales="free_y")+ggplot2::scale_colour_manual(values=pal,name=cond_field %||% NULL)+
    ggplot2::labs(x=paste0("Pseudotime (",lineage,")"),y=if(scale) "Scaled value" else "Expression / score",title=paste0("Trends along ",lineage),
      subtitle=paste0("GAM smooth (mgcv, k = 6) with 95% band",if(nrow(dp)<nrow(d)) paste0("; points subsampled to ",max_points," per feature") else ""))+
    ggplot2::theme_bw(base_size=11)+ggplot2::theme(legend.position=if(is.null(cond_field)) "none" else "top",plot.title=ggplot2::element_text(face="bold"))
  p
}
traj_trend_size <- function(n) {nc <- min(4,n); c(width=2.2+3.1*nc,height=1.6+2.6*ceiling(n/nc))}

# Heatmap: features smoothed in pseudotime bins and z-scored per row; one panel per condition when given.
`%|na|%` <- function(a,b) ifelse(is.na(a),b,a)
traj_heatmap_data <- function(s,features,lineage="Lineage1",cond_field=NULL,bins=40,smooth=TRUE) {
  pt <- traj_pt(s,lineage); m <- traj_feature_matrix(s,features); ok <- !is.na(pt)
  br <- unique(stats::quantile(pt[ok],seq(0,1,length.out=bins+1))); b <- cut(pt,br,include.lowest=TRUE,labels=FALSE)
  cond <- if(!is.null(cond_field)) as.character(s$object[[cond_field]][,1]) else rep("All cells",length(pt))
  out <- do.call(rbind,lapply(unique(cond[ok]),function(cn) {ix <- ok & cond==cn
    do.call(rbind,lapply(colnames(m),function(g) {mu <- tapply(m[ix,g],factor(b[ix],levels=seq_len(length(br)-1)),mean)
      mu <- as.numeric(mu); if(smooth && length(mu)>=5) mu <- as.numeric(stats::filter(mu,rep(1/3,3),sides=2)) %|na|% mu
      data.frame(feature=g,cond=cn,bin=seq_along(mu),pt=as.numeric(tapply(pt[ix],factor(b[ix],levels=seq_len(length(br)-1)),mean)),value=mu)}))}))
  out$z <- stats::ave(out$value,out$feature,FUN=function(v) {mu <- mean(v,na.rm=TRUE); sdv <- stats::sd(v,na.rm=TRUE); if(!is.finite(sdv) || sdv==0) 0*v else (v-mu)/sdv})
  # order rows by where they peak (all conditions pooled)
  pk <- tapply(seq_len(nrow(out)),out$feature,function(ix) {z <- tapply(out$z[ix],out$bin[ix],mean,na.rm=TRUE); as.numeric(names(z)[which.max(z)])})
  out$feature <- factor(out$feature,levels=rev(names(sort(pk))))
  if(!is.null(cond_field)) out$cond <- factor(out$cond,levels=fx_cond_levels(s,cond_field,unique(out$cond)))
  out
}
traj_plot_heatmap <- function(s,features,lineage="Lineage1",cond_field=NULL,bins=40) {
  d <- traj_heatmap_data(s,features,lineage,cond_field,bins); d$z <- pmax(pmin(d$z,2.5),-2.5)
  lab <- function(x) sub("^UCell_","",sub("^prog_","",x))
  ggplot2::ggplot(d,ggplot2::aes(bin,feature,fill=z))+ggplot2::geom_tile()+
    ggplot2::scale_fill_gradient2(low="#2E6DA4",mid="#F7F7F7",high="#C0392B",na.value="#DDDDDD",name="z-score")+
    ggplot2::scale_y_discrete(labels=lab)+ggplot2::scale_x_continuous(expand=c(0,0),breaks=c(1,max(d$bin)),labels=c("start","end"))+
    (if(!is.null(cond_field)) ggplot2::facet_wrap(~cond,nrow=1) else NULL)+
    ggplot2::labs(x=paste0("Pseudotime (",lineage,", ",max(d$bin)," bins of equal cell number)"),y=NULL,title=paste0("Scores along ",lineage),
      subtitle="Mean per pseudotime bin (3-bin running mean), z-scored per row across all panels;\nrows ordered by where they peak")+
    ggplot2::theme_minimal(base_size=11)+ggplot2::theme(panel.grid=ggplot2::element_blank(),panel.spacing=grid::unit(14,"pt"),axis.text.x=ggplot2::element_text(hjust=c(0,1)),plot.title=ggplot2::element_text(face="bold"))
}
traj_heatmap_size <- function(n,ncond=1) c(width=min(20,4+3.4*ncond),height=min(18,1.8+.28*n))

# Where do cells of each condition sit along a lineage? Density plot plus a replicate-level test.
traj_condition_test <- function(s,cond_field,rep_field="auto") {
  t <- s$trajectory; if(is.null(t)) stop("Run the trajectory first."); m <- s$object[[]]
  cond <- as.character(m[[cond_field]]); d <- s$condition$design; same <- !is.null(d) && identical(d$condition_field,cond_field)
  lv <- fx_cond_levels(s,cond_field,unique(stats::na.omit(cond))); ref <- lv[1]; tst <- lv[2]
  rf <- fx_replicate_field(s,cond_field,rep_field); rep <- if(!is.null(rf)) as.character(m[[rf]]) else NULL
  rows <- lapply(c("average",names(t$lineages)),function(l) {pt <- traj_pt(s,l); a <- !is.na(pt) & cond==tst; b <- !is.na(pt) & cond==ref
    if(sum(a)<10 || sum(b)<10) return(NULL)
    r <- data.frame(lineage=l,n_test=sum(a),n_reference=sum(b),pct_cells_test=100*sum(a)/sum(cond==tst,na.rm=TRUE),pct_cells_reference=100*sum(b)/sum(cond==ref,na.rm=TRUE),
      median_test=stats::median(pt[a]),median_reference=stats::median(pt[b]),p_cell_ks=suppressWarnings(stats::ks.test(pt[a],pt[b])$p.value),
      reps_test=NA_integer_,reps_reference=NA_integer_,p_replicate_t=NA_real_)
    if(!is.null(rep)) {ra <- tapply(pt[a],rep[a],stats::median); rb <- tapply(pt[b],rep[b],stats::median); r$reps_test <- length(ra); r$reps_reference <- length(rb)
      if(length(ra)>=2 && length(rb)>=2) r$p_replicate_t <- tryCatch(stats::t.test(ra,rb)$p.value,error=function(e) NA_real_)}
    r})
  w <- do.call(rbind,rows); if(is.null(w)) return(NULL)
  w$p_primary <- if(!is.null(rf)) w$p_replicate_t else w$p_cell_ks; w$fdr_primary <- fx_bh(w$p_primary)
  list(table=w,test=tst,reference=ref,cond_field=cond_field,rep_field=rf,
    note=paste0(tst," vs ",ref,": median pseudotime per ",if(!is.null(rf)) paste0(rf," compared by Welch t-test (primary, BH-adjusted)") else "cell (no replicate column)",
      "; the cell-level Kolmogorov-Smirnov p is shown for reference only. A lineage's % of cells shows how many cells of each condition the lineage holds (weight > 0.5)."))
}
traj_plot_density <- function(s,cond_field,lineage="average") {
  pt <- traj_pt(s,lineage); cond <- as.character(s$object[[cond_field]][,1]); d <- data.frame(pt=pt,cond=cond)[!is.na(pt) & !is.na(cond),]
  d$cond <- factor(d$cond,levels=fx_cond_levels(s,cond_field,unique(d$cond)))
  ggplot2::ggplot(d,ggplot2::aes(pt,fill=cond,colour=cond))+ggplot2::geom_density(alpha=.35,adjust=.8)+
    ggplot2::scale_fill_manual(values=c("#2E6DA4","#C0392B","#3C8D5A","#8E5EA2"),name=cond_field)+ggplot2::scale_colour_manual(values=c("#2E6DA4","#C0392B","#3C8D5A","#8E5EA2"),name=cond_field)+
    ggplot2::labs(x=paste0("Pseudotime (",lineage,")"),y="Density",title=paste0("Cells along ",lineage," by ",cond_field))+ggplot2::theme_bw(base_size=11)+
    ggplot2::theme(legend.position="top",plot.title=ggplot2::element_text(face="bold"))
}

# Association of each plotted feature with pseudotime (GAM on cells; reference, cells treated as independent).
traj_feature_assoc <- function(s,features,lineage="Lineage1") {pt <- traj_pt(s,lineage); m <- traj_feature_matrix(s,features); ok <- !is.na(pt)
  do.call(rbind,lapply(colnames(m),function(g) {v <- m[ok,g]; x <- pt[ok]
    fit <- tryCatch(mgcv::gam(v~s(x,k=6,bs="cs")),error=function(e) NULL)
    sm <- if(!is.null(fit)) summary(fit) else NULL
    data.frame(feature=g,lineage=lineage,dev_explained=if(!is.null(sm)) round(sm$dev.expl,3) else NA,p_gam=if(!is.null(sm)) sm$s.table[1,"p-value"] else NA,
      peak_pseudotime=round(x[which.max(if(!is.null(fit)) stats::fitted(fit) else v)],2),stringsAsFactors=FALSE)}))}

traj_summary <- function(s) {t <- s$trajectory; if(is.null(t)) return(NULL)
  cf <- s$condition$design$condition_field
  list(lineages=traj_lineage_table(s),reduction=t$reduction,group_by=t$group_by,start=t$start,start_note=t$start_note,excluded_small_groups=t$excluded_small,
    condition=if(!is.null(cf)) tryCatch({z <- traj_condition_test(s,cf); z$table[,c("lineage","pct_cells_test","pct_cells_reference","median_test","median_reference","p_primary","fdr_primary")]},error=function(e) NULL))}

# ---- UI ----
trajectory_ui <- function() tabPanel("Trajectory",value="trajectory",
  panel("1 · Fit lineages (slingshot)",
    uiOutput("traj_avail"),
    div(class="inline-inputs",uiOutput("traj_group_ui"),uiOutput("traj_red_ui"),uiOutput("traj_start_ui")),
    div(class="inline-inputs",uiOutput("traj_end_ui"),uiOutput("traj_subset_ui"),numericInput("traj_min","Min. cells per group",20,5,500,step=5)),
    action("traj_run","Run slingshot"),uiOutput("traj_status"),DTOutput("traj_lineages"),
    div(class="inline-inputs",radioButtons("traj_color","Colour cells by",c("Pseudotime"="pseudotime","Group"="group"),inline=TRUE),
      uiOutput("traj_lin_ui"),uiOutput("traj_split_ui")),
    fig_output("traj_umap",height=520),
    subtitle=paste("Slingshot builds a minimum spanning tree through the groups and fits a principal curve for each lineage (start group to each end group); each cell gets a pseudotime per lineage.",
      "Fitting on the UMAP draws the curves exactly; fitting on the PCA / integrated space uses more information and the lineages are drawn through their groups' UMAP centroids.",
      "Restrict to the groups of one cell type (e.g. CD8 T cells) to avoid lineages between unrelated cell types. Pseudotime is stored in the metadata as slingshot_pt (weighted average) and slingshot_pt_Lineage1, ...")),
  panel("2 · Genes and scores along pseudotime",
    div(class="inline-inputs",uiOutput("traj_lin2_ui"),uiOutput("traj_split2_ui"),
      checkboxInput("traj_scale","Scale each feature (z-score)",FALSE),checkboxInput("traj_points","Show cells",TRUE)),
    selectizeInput("traj_genes","Genes (up to 12)",choices=NULL,multiple=TRUE,width="100%",options=list(maxItems=12,plugins=list("remove_button"),placeholder="e.g. Tcf7, Gzmb, Havcr2")),
    uiOutput("traj_scores_ui"),
    action("traj_trend_run","Plot trends"),fig_output("traj_trend",height=560),
    div(class="download-row",downloadButton("traj_assoc_csv","Association table CSV")),DTOutput("traj_assoc"),
    subtitle=paste("Each panel shows cells on the chosen lineage (curve weight > 0.5) and a GAM smooth (mgcv, k = 6) with its 95% band, one per condition when split.",
      "The table tests each feature's association with pseudotime (GAM, cells as observations): deviance explained, p-value and the pseudotime of the peak. Treat the p-values as descriptive: cells are not independent.")),
  panel("3 · Pseudotime heatmap of scores",
    div(class="inline-inputs",uiOutput("traj_lin3_ui"),uiOutput("traj_split3_ui"),numericInput("traj_bins","Bins",40,10,100,step=5)),
    uiOutput("traj_heat_feat_ui"),
    action("traj_heat_run","Draw heatmap"),fig_output("traj_heat",height=620),
    div(class="download-row",downloadButton("traj_heat_csv","Binned values CSV")),
    subtitle=paste("Cells on the lineage are split into bins of equal cell number along pseudotime; each tile is the mean score in the bin (3-bin running mean), z-scored per row across all panels,",
      "so panels for KO and WT share one scale. Rows are ordered by where they peak. Defaults to the UCell and functional-program scores in the metadata; genes can be typed in too.")),
  panel("4 · Conditions along the lineages",
    div(class="inline-inputs",uiOutput("traj_cond_ui"),uiOutput("traj_lin4_ui")),
    action("traj_cond_run","Compare conditions"),fig_output("traj_density",height=380),uiOutput("traj_cond_note"),DTOutput("traj_cond_table"),
    subtitle="Where cells of each condition sit along each lineage, and what share of each condition's cells the lineage holds. Primary test: median pseudotime per replicate (t-test, BH); the cell-level Kolmogorov-Smirnov p is for reference only."))

# ---- Server ----
trajectory_server <- function(input,output,session,s,manual,dt) {
  has <- reactive(!is.null(s()$trajectory) && "slingshot_pt" %in% names(s()$object[[]]))
  need_tr <- function() validate(shiny::need(has(),"Run slingshot first (step 1)."))
  lins <- reactive({req(has()); names(s()$trajectory$lineages)})
  cond_choices <- reactive({req(at_least(s(),"clustered")); ch <- fx_condition_choices(s()); stats::setNames(ch,ch)})
  num_meta <- reactive({req(at_least(s(),"clustered")); m <- s()$object[[]]; names(m)[vapply(m,is.numeric,TRUE) & !grepl("^slingshot_",names(m))]})
  output$traj_avail <- renderUI(if(!traj_available()) div(class="empty-note",icon("info-circle"),span(traj_install_hint())))
  output$traj_group_ui <- renderUI({req(at_least(s(),"clustered")); selectInput("traj_group","Groups (clusters for slingshot)",cmp_group_choices(s()),selected=isolate(input$traj_group) %||% "cluster")})
  output$traj_red_ui <- renderUI({req(at_least(s(),"clustered")); ch <- traj_reductions(s()); selectInput("traj_red","Fit on",ch,selected=isolate(input$traj_red) %||% ch[1])})
  grp_levels <- reactive({req(at_least(s(),"clustered"),input$traj_group); fx_order(fx_groups(s(),input$traj_group))})
  output$traj_start_ui <- renderUI(selectInput("traj_start","Start group",c("Auto (naive / stem-like if scored)"="auto",stats::setNames(grp_levels(),grp_levels()))))
  output$traj_end_ui <- renderUI(selectizeInput("traj_end","End groups (optional)",grp_levels(),multiple=TRUE,options=list(placeholder="Let slingshot decide",plugins=list("remove_button"))))
  output$traj_subset_ui <- renderUI(selectizeInput("traj_subset","Use only these groups (optional)",grp_levels(),multiple=TRUE,width="360px",options=list(placeholder="All groups",plugins=list("remove_button"))))
  observeEvent(input$traj_run,{if(!traj_available()) {showNotification(traj_install_hint(),type="error"); return()}
    j <- function(x) if(length(x)) paste(x,collapse=";;") else "none"
    withProgress(message="Fitting slingshot lineages",value=.3,manual("run_trajectory",list(group_by=input$traj_group %||% "cluster",reduction=input$traj_red %||% "umap",
      start=input$traj_start %||% "auto",ends=j(input$traj_end),groups=j(input$traj_subset),min_cells=as.integer(input$traj_min %||% 20)),"trajectory"))})
  output$traj_status <- renderUI({t <- s()$trajectory; if(is.null(t)) return(empty_note("No trajectory yet."))
    tags$p(class="muted",paste0(length(t$lineages)," lineage(s) through ",format(t$n_cells,big.mark=",")," cells; fitted on ",toupper(t$reduction)," with ",t$group_by," groups (",t$time,"). ",
      t$start_note %||% paste0("Start: ",t$start,"."),if(length(t$excluded_small)) paste0(" Groups left out (too few cells): ",paste(t$excluded_small,collapse=", "),".") else ""))})
  output$traj_lineages <- renderDT({need_tr(); dt(traj_lineage_table(s()))})
  lin_sel <- function(id,label,avg=FALSE) renderUI({l <- lins(); selectInput(id,label,c(if(avg) c("Weighted average"="average"),stats::setNames(l,l)),selected=isolate(input[[id]]) %||% (if(avg) "average" else l[1]))})
  split_sel <- function(id) renderUI({ch <- cond_choices(); selectInput(id,"Split by condition",c("None"="none",ch),selected=isolate(input[[id]]) %||% (s()$condition$design$condition_field %||% "none"))})
  output$traj_lin_ui <- lin_sel("traj_lin","Lineage",TRUE); output$traj_split_ui <- split_sel("traj_split")
  output$traj_lin2_ui <- lin_sel("traj_lin2","Lineage"); output$traj_split2_ui <- split_sel("traj_split2")
  output$traj_lin3_ui <- lin_sel("traj_lin3","Lineage"); output$traj_split3_ui <- split_sel("traj_split3")
  output$traj_lin4_ui <- lin_sel("traj_lin4","Lineage in the plot",TRUE)
  output$traj_cond_ui <- renderUI({ch <- cond_choices(); selectInput("traj_cond","Condition",ch,selected=isolate(input$traj_cond) %||% (s()$condition$design$condition_field %||% ch[1]))})
  nn <- function(x) if(is.null(x) || identical(x,"none")) NULL else x
  output$traj_umap <- fig_render("traj_umap",{need_tr(); traj_plot_umap(s(),input$traj_color %||% "pseudotime",input$traj_lin %||% "average",nn(input$traj_split))},bg="white",
    size=function() c(width=if(is.null(nn(input$traj_split))) 7 else 12,height=6))
  traj_gkey <- reactive({req(at_least(s(),"clustered")); paste(nrow(s()$object[[expr_assay(s())]]),ncol(s()$object))})
  observeEvent(traj_gkey(),updateSelectizeInput(session,"traj_genes",choices=rownames(s()$object[[expr_assay(s())]]),selected=isolate(input$traj_genes),server=TRUE))
  output$traj_scores_ui <- renderUI({f <- num_meta(); selectizeInput("traj_scores","Scores from the metadata (optional, e.g. UCell_ or prog_)",f,selected=isolate(input$traj_scores),multiple=TRUE,width="100%",
    options=list(maxItems=12,plugins=list("remove_button"),placeholder="e.g. UCell_HALLMARK_E2F_TARGETS"))})
  trend_args <- eventReactive(input$traj_trend_run,{need_tr(); f <- c(input$traj_genes,input$traj_scores); validate(shiny::need(length(f),"Choose at least one gene or score."))
    list(f=utils::head(f,12),lin=input$traj_lin2 %||% lins()[1],split=nn(input$traj_split2),scale=isTRUE(input$traj_scale),points=isTRUE(input$traj_points))})
  output$traj_trend <- fig_render("traj_trend",{a <- trend_args(); traj_plot_trends(s(),a$f,a$lin,a$split,a$scale,a$points)},bg="white",size=function() traj_trend_size(length(trend_args()$f)))
  assoc <- reactive({a <- trend_args(); traj_feature_assoc(s(),a$f,a$lin)})
  output$traj_assoc <- renderDT({d <- assoc(); d$p_gam <- signif(d$p_gam,3); dt(d)})
  output$traj_assoc_csv <- downloadHandler(function() dl_name("pseudotime_association",trend_args()$lin,ext="csv"),function(file) utils::write.csv(assoc(),file,row.names=FALSE))
  output$traj_heat_feat_ui <- renderUI({f <- num_meta(); def <- grep("^(UCell_|prog_)",f,value=TRUE)
    selectizeInput("traj_heat_feat","Scores (or genes: type a symbol)",unique(c(f,isolate(input$traj_heat_feat))),selected=isolate(input$traj_heat_feat) %||% utils::head(def,40),multiple=TRUE,width="100%",
      options=list(create=TRUE,plugins=list("remove_button"),placeholder="UCell_ / prog_ scores"))})
  heat_args <- eventReactive(input$traj_heat_run,{need_tr(); validate(shiny::need(length(input$traj_heat_feat)>=2,"Choose at least two scores or genes."))
    list(f=input$traj_heat_feat,lin=input$traj_lin3 %||% lins()[1],split=nn(input$traj_split3),bins=max(10,min(100,input$traj_bins %||% 40)))})
  output$traj_heat <- fig_render("traj_heat",{a <- heat_args(); traj_plot_heatmap(s(),a$f,a$lin,a$split,a$bins)},bg="white",
    size=function() {a <- heat_args(); traj_heatmap_size(length(a$f),if(is.null(a$split)) 1 else length(unique(stats::na.omit(s()$object[[a$split]][,1]))))})
  output$traj_heat_csv <- downloadHandler(function() dl_name("pseudotime_heatmap_values",heat_args()$lin,ext="csv"),function(file) {a <- heat_args()
    utils::write.csv(traj_heatmap_data(s(),a$f,a$lin,a$split,a$bins),file,row.names=FALSE)})
  cond_res <- eventReactive(input$traj_cond_run,{need_tr(); req(input$traj_cond); traj_condition_test(s(),input$traj_cond)})
  output$traj_density <- fig_render("traj_density",{z <- cond_res(); req(z); traj_plot_density(s(),z$cond_field,input$traj_lin4 %||% "average")},bg="white",size=function() c(width=7,height=4.2))
  output$traj_cond_note <- renderUI({z <- cond_res(); req(z); tags$div(class="note",tags$p(z$note),
    if(!is.null(z$rep_field) && min(c(z$table$reps_test,z$table$reps_reference),na.rm=TRUE)<3) tags$p("With 2 replicates per condition these tests have little power; a non-significant result is inconclusive."))})
  output$traj_cond_table <- renderDT({z <- cond_res(); req(z); d <- z$table; n <- vapply(d,is.numeric,TRUE); d[n] <- lapply(d[n],signif,3); dt(d)})
}
