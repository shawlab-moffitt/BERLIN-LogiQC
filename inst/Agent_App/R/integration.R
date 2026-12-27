# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Normalization and batch integration, applied to the whole analysis.
# Step 3 chooses LogNormalize or SCTransform (v2). With SCTransform, a batch column can be integrated
# (CCA, RPCA or Harmony): PCA runs on the SCT assay, integration builds the "integrated" reduction, and
# clustering and UMAP use it. Markers, annotation, dot heatmaps and violins always use log-normalized RNA
# expression (the RNA assay is normalized either way), as Seurat recommends for differential expression.
# After clustering, an integration check compares the integrated clustering with an unintegrated one
# built from the same SCT PCA, so batch mixing can be judged. Only aggregate tables go to the agent.

norm_methods <- c(sct="SCTransform (v2)",lognorm="LogNormalize")

integration_methods <- function() {
  c(cca="CCA (Seurat)",rpca="RPCA (Seurat, faster, more conservative)",
    harmony=if(requireNamespace("harmony",quietly=TRUE)) "Harmony" else "Harmony (install the harmony package first)")
}

integration_batch_fields <- function(s) {
  if(is.null(s$object)) return(character())
  md <- s$object[[]]; n <- ncol(s$object)
  computed <- grepl("^seurat_clusters$|_snn_res\\.|^cluster_label$|^annotation_|^integrated_clusters$|^unintegrated_clusters$|^Phase$|^BERLIN_|^nCount_|^nFeature_|^percent\\.mt$",names(md))
  md <- md[,!computed,drop=FALSE]
  ok <- vapply(names(md),function(k) {v<-md[[k]]; if(is.numeric(v) && (length(unique(v))>20 || any(abs(v-round(v))>1e-8,na.rm=TRUE))) return(FALSE)
    u<-length(unique(v)); u>=2 && u<=60 && u<n/10},TRUE)
  names(md)[ok]
}

# Columns that describe cells' identity or are computed (cell-type labels, clusters, doublet calls) are not technical
# factors to correct for; they are left out of the batch and correction lists.
norm_identity_like <- function(f) grepl("cluster|annot|label|cell.?type|immgen|mouserna|hpca|monaco|blueprint|dice|singler|azimuth|scgate|scflowgate|doublet|predict|renamed|pruned|[._]main$|[._]fine$|phase$|^ident$",f,ignore.case=TRUE)
norm_correction_fields <- function(s) {f <- integration_batch_fields(s); f[!norm_identity_like(f)]}
# Labelled choices: the compared condition stays selectable but says what it does.
norm_correction_choices <- function(s,exclude=character()) {
  f <- setdiff(norm_correction_fields(s),exclude); p <- norm_protected(s)
  ok <- setdiff(f,p); bad <- intersect(f,p)
  c(setNames(ok,ok),if(length(bad)) setNames(bad,paste0(bad," (compared condition: removes the difference you test)")) else character())
}

# Suggested batch column: the study-context batch field, else the QC capture column, when usable.
integration_default_batch <- function(s) {
  f <- norm_correction_fields(s)
  for(k in c(s$playbook$context$batch_field,s$qc_config$group_field)) if(length(k)==1 && nzchar(k) && k %in% f) return(k)
  # Otherwise a column named like a sample / capture / batch identifier.
  for(p in c("sample","sample_id","sampleid","samples","capture","capture_id","library","library_id","batch","orig.ident","input_orig_ident")) {
    hit <- f[tolower(f)==p]; if(length(hit)) return(hit[1])}
  "none"
}

# Covariates that can be regressed out at normalization: cell-cycle scores (computed during normalization),
# QC metrics, and any numeric or categorical metadata column. Harmony can also correct extra categorical factors.
norm_cc_terms <- c("CC.Difference","S.Score","G2M.Score")
norm_regress_choices <- function(s) {
  if(is.null(s$object)) return(character())
  m <- s$object[[]]; ok <- vapply(names(m),function(k) {v<-m[[k]]; u<-length(unique(v[!is.na(v)])); !anyNA(v) && u>=2 && (is.numeric(v) || u<=60)},TRUE)
  f <- names(m)[ok & !grepl("^seurat_clusters$|_snn_res\\.|^cluster_label$|^annotation_|^integrated_clusters$|^Phase$|^S\\.Score$|^G2M\\.Score$|^BERLIN_|pANN|^berlin_",names(m))]
  f <- f[!(norm_identity_like(f) & !vapply(f,function(k) is.numeric(m[[k]]),TRUE))]
  unique(c(norm_cc_terms,intersect(c("percent.mt","nCount_RNA","nFeature_RNA"),f),f))
}
norm_parse_vars <- function(x) {if(is.null(x)||!length(x)) return(character()); v<-trimws(unlist(strsplit(paste(x,collapse=","),",",fixed=TRUE))); unique(v[nzchar(v) & v!="none"])}
# Factors that are part of the question (the comparison's condition, the study-context condition) must not be removed.
norm_protected <- function(s) {
  p <- unique(c(s$condition$design$condition_field,s$playbook$context$condition_field)); p <- p[nzchar(p %||% "")]
  if(!length(p) || is.null(s$object)) return(p); m <- s$object[[]]; p <- intersect(p,names(m)); if(!length(p)) return(p)
  # Columns that split cells exactly like the condition (renamed copies) are protected too.
  same <- function(a,b) {t<-table(as.character(a),as.character(b))>0; all(rowSums(t)==1) && all(colSums(t)==1)}
  cand <- names(m)[vapply(m,function(v) {u<-length(unique(v)); u>=2 && u<=60},TRUE)]
  unique(c(p,Filter(function(k) any(vapply(p,function(q) same(m[[k]],m[[q]]),TRUE)),cand)))
}
norm_covariate_warnings <- function(s,regress,harmony_vars) {
  w <- character(); p <- norm_protected(s)
  hit <- intersect(c(regress,harmony_vars),p)
  if(length(hit)) w <- c(w,paste0("'",paste(hit,collapse="', '"),"' is the condition you compare: regressing or integrating it out removes the very differences you want to test."))
  if(any(norm_cc_terms[2:3] %in% regress)) w <- c(w,"Regressing S and G2M scores removes the difference between cycling and non-cycling cells; regress CC.Difference instead to keep proliferating cells distinct but remove phase within them.")
  m <- s$object[[]]; cat <- regress[regress %in% names(m) & !vapply(regress,function(k) k %in% names(m) && is.numeric(m[[k]]),TRUE)]
  if(length(cat)) w <- c(w,paste0("Regressing a categorical factor (",paste(cat,collapse=", "),") removes all expression differences between its groups; prefer integration (Harmony) for sample or batch factors."))
  w
}

norm_validate <- function(s,method,batch_field,integration) {
  if(!method %in% names(norm_methods)) stop("Normalization method must be sct (SCTransform) or lognorm (LogNormalize).")
  if(identical(batch_field,"none")) return(invisible(TRUE))
  if(method!="sct") stop("Batch integration runs on SCTransform-normalized data; choose SCTransform (method = sct) or set batch_field to none.")
  if(!batch_field %in% integration_batch_fields(s)) stop("Choose a categorical metadata column with 2-60 groups as the batch (e.g. sample or capture), or none.")
  if(!integration %in% names(integration_methods())) stop("Unknown or unavailable integration method (cca, rpca or harmony).")
  if(identical(integration,"harmony") && !requireNamespace("harmony",quietly=TRUE)) stop("Harmony requires the harmony package installed: install.packages('harmony'), then restart the app.")
  sizes <- table(as.character(s$object[[batch_field]][,1]))
  if(min(sizes)<30) stop(paste0("Every batch needs at least 30 cells; smallest has ",min(sizes),". Merge small batches or choose another column."))
  invisible(TRUE)
}

norm_label <- function(n) {
  if(is.null(n)) return("LogNormalize")
  paste0(norm_methods[[n$method]],if(length(n$regress)) paste0(", regressing out ",paste(n$regress,collapse=", ")) else "",
    if(!identical(n$batch_field,"none")) paste0(", integrated across '",paste(c(n$batch_field,n$harmony_vars),collapse="' + '"),"' with ",sub(" \\(install.*$","",integration_methods()[[n$integration]])) else "")
}

# Integrated low-dimensional space from the SCT PCA. Returns the object with an "integrated" reduction.
integrate_reduction <- function(obj,batch,method,extra=character()) {
  kw <- as.integer(min(100,min(table(batch))-1))
  if(method=="harmony") {
    # Called directly: Seurat 5.1's HarmonyIntegration wrapper uses a function removed in harmony >= 1.2.
    obj$integration_batch <- batch
    obj <- harmony::RunHarmony(obj,group.by.vars=c("integration_batch",extra),reduction.use="pca",reduction.save="integrated",verbose=FALSE)
    obj$integration_batch <- NULL
  } else {
    fun <- switch(method,cca=Seurat::CCAIntegration,rpca=Seurat::RPCAIntegration)
    obj <- Seurat::IntegrateLayers(obj,method=fun,normalization.method="SCT",assay="SCT",orig.reduction="pca",new.reduction="integrated",
             k.weight=kw,verbose=FALSE)
  }
  obj
}

# Weighted mean over clusters of the normalized batch entropy (0 = every cluster from one batch,
# 1 = every cluster mixes batches in their overall proportions), and the share of clusters >90% one batch.
integration_mixing <- function(cluster,batch) {
  nb <- length(unique(batch)); if(nb<2) return(list(entropy=NA_real_,single_batch_clusters=NA_real_))
  tb <- table(cluster,batch); w <- rowSums(tb)/sum(tb)
  ent <- apply(tb,1,function(r) {p<-r[r>0]/sum(r); -sum(p*log(p))/log(nb)})
  dom <- apply(tb,1,function(r) max(r)/sum(r))
  list(entropy=round(sum(w*ent),3),single_batch_clusters=round(mean(dom>0.9),3))
}

crosstab_df <- function(a,b,row_name) {
  tb <- table(a,b); d <- as.data.frame.matrix(tb)
  data.frame(setNames(list(rownames(d)),row_name),d,check.names=FALSE)
}

# Built by cluster_cells() when the analysis is integrated.
integration_check <- function(s,obj,before_cl,umap_before) {
  n <- s$norm; batch <- as.character(obj[[n$batch_field]][,1])
  after_cl <- as.character(obj$seurat_clusters)
  md <- obj[[]]; nested <- Filter(function(k) {v<-as.character(md[[k]]); u<-length(unique(v))
    k!=n$batch_field && u>=2 && u<=length(unique(batch)) && all(tapply(v,batch,function(z) length(unique(z)))==1)},integration_batch_fields(s))
  list(method=n$integration,method_label=sub(" \\(install.*$","",unname(integration_methods()[n$integration])),batch_field=n$batch_field,
    time=format(Sys.time(),tz="UTC",usetz=TRUE),cells=colnames(obj),batch=batch,before_cluster=before_cl,after_cluster=after_cl,
    umap_before=umap_before,umap_after=Seurat::Embeddings(obj,"umap"),
    comparison=list(clusters_before=length(unique(before_cl)),clusters_after=length(unique(after_cl)),
      ari_before_vs_after=round(be_ari(before_cl,after_cl),3),
      mixing_before=integration_mixing(before_cl,batch),mixing_after=integration_mixing(after_cl,batch),
      cluster_crosstab=crosstab_df(before_cl,after_cl,"Unintegrated cluster"),batch_nested_in=head(nested,5)))
}

# Aggregate-only summary for the agent and the interface (no per-cell data).
integration_summary <- function(s) {
  z <- s$integration; if(is.null(z)) return(NULL); c <- z$comparison
  list(method=z$method_label,batch_field=z$batch_field,clusters_unintegrated=c$clusters_before,clusters_integrated=c$clusters_after,
    ari_unintegrated_vs_integrated=c$ari_before_vs_after,batch_mixing_entropy=list(unintegrated=c$mixing_before$entropy,integrated=c$mixing_after$entropy),
    single_batch_clusters_fraction=list(unintegrated=c$mixing_before$single_batch_clusters,integrated=c$mixing_after$single_batch_clusters),
    note=paste("The active analysis (clusters, UMAP, markers, annotation) uses the integrated space; the unintegrated clustering is kept only for this check.",
      if(length(c$batch_nested_in)) paste0("Batch column is nested in (or identical to): ",paste(c$batch_nested_in,collapse=", "),
        ". Clusters are therefore shared lineage / differentiation states across those groups, which is what lets you compare them cluster by cluster:",
        " test the groups in Condition comparison (per-cluster DE and composition use uncorrected RNA, not the integrated space). Integration can also hide a state that",
        " exists in only one group; check the unintegrated UMAP for one.") else ""))
}

integration_umaps <- function(s,color=c("batch","cluster")) {
  color <- match.arg(color); z <- s$integration; if(is.null(z)) return(NULL)
  pick <- function(which) switch(color,batch=z$batch,cluster=if(which=="before") z$before_cluster else z$after_cluster)
  df <- rbind(data.frame(x=z$umap_before[,1],y=z$umap_before[,2],group=pick("before"),panel="Unintegrated (SCTransform PCA)"),
              data.frame(x=z$umap_after[,1],y=z$umap_after[,2],group=pick("after"),panel=paste("Integrated:",z$method_label,"(active)")))
  df$panel <- factor(df$panel,levels=unique(df$panel))
  ggplot2::ggplot(df,ggplot2::aes(x,y,colour=group))+ggplot2::geom_point(size=.45,alpha=.8)+
    ggplot2::facet_wrap(~panel,scales="free")+ggplot2::labs(x="UMAP 1",y="UMAP 2",colour=switch(color,batch=z$batch_field,cluster="Cluster"))+
    ggplot2::guides(colour=ggplot2::guide_legend(override.aes=list(size=3)))+plot_style()
}

write_integration_xlsx <- function(s,file) {
  if(!requireNamespace("openxlsx",quietly=TRUE)) stop("The Excel export needs the openxlsx package: install.packages('openxlsx')")
  z <- s$integration; if(is.null(z)) stop("The analysis is not integrated."); c <- z$comparison
  wb <- openxlsx::createWorkbook(); hdr <- openxlsx::createStyle(textDecoration="bold",fgFill="#E7F0F2")
  put <- function(nm,d) {openxlsx::addWorksheet(wb,nm); openxlsx::writeData(wb,nm,d,headerStyle=hdr); openxlsx::freezePane(wb,nm,firstRow=TRUE)}
  sm <- integration_summary(s)
  put("Summary",data.frame(metric=c("Method","Batch column","Clusters, unintegrated","Clusters, integrated (active)","Cluster agreement (ARI)",
      "Batch mixing entropy, unintegrated (0-1)","Batch mixing entropy, integrated (0-1)","Clusters >90% one batch, unintegrated","Clusters >90% one batch, integrated","Note"),
    value=c(z$method_label,z$batch_field,c$clusters_before,c$clusters_after,c$ari_before_vs_after,c$mixing_before$entropy,c$mixing_after$entropy,
      c$mixing_before$single_batch_clusters,c$mixing_after$single_batch_clusters,sm$note)))
  put("Clusters unint x int",c$cluster_crosstab)
  put("Batch by cluster",rbind(cbind(analysis="unintegrated",crosstab_df(z$before_cluster,z$batch,"cluster")),
                               cbind(analysis="integrated",crosstab_df(z$after_cluster,z$batch,"cluster"))))
  put("Per cell",data.frame(cell=z$cells,batch=z$batch,cluster_unintegrated=z$before_cluster,cluster_integrated=z$after_cluster))
  openxlsx::saveWorkbook(wb,file,overwrite=TRUE)
}
