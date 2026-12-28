# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Use an existing analysis stored in an uploaded Seurat object: its embeddings (PCA, Harmony, UMAP, t-SNE),
# cluster column and cell-type annotations, so the downstream tabs work without rerunning QC, normalization and
# clustering. A quick QC then checks each existing cluster / cell type for low-quality, doublet-like or
# sample-specific groups (flags for review, nothing is removed).

imp_is_seurat_file <- function(path,name) grepl("\\.rds$",tolower(name %||% "")) && file.exists(path %||% "")
imp_read <- function(path) {x <- readRDS(path); if(!inherits(x,"Seurat")) stop("This .rds is not a Seurat object."); x}

# What the object holds, to fill the import dialog.
imp_scan <- function(x) {
  md <- x[[]]; red <- names(x@reductions)
  dims <- vapply(red,function(r) ncol(SeuratObject::Embeddings(x,r)),0)
  two_d <- red[dims==2]; umap <- c(grep("umap",two_d,ignore.case=TRUE,value=TRUE),grep("tsne",two_d,ignore.case=TRUE,value=TRUE),two_d)[1]
  space <- c(grep("harmony|integrated|mnn|scvi|cca",red[dims>2],ignore.case=TRUE,value=TRUE),grep("^pca$",red,ignore.case=TRUE,value=TRUE),red[dims>2])[1]
  cat_cols <- names(md)[vapply(md,function(v) !is.numeric(v) || (is.integer(v) && length(unique(v))<=200),TRUE)]
  cat_cols <- cat_cols[vapply(cat_cols,function(k) {u <- length(unique(stats::na.omit(md[[k]]))); u>=2 && u<=500},TRUE)]
  cl <- c(intersect(c("seurat_clusters"),cat_cols),grep("_snn_res\\.|^cluster|clusters?$",cat_cols,value=TRUE,ignore.case=TRUE))[1]
  ann <- grep("cell.?type|celltype|annotation|label|identity|ident$|subtype|lineage|predicted|singler|azimuth|harmonized|final",cat_cols,value=TRUE,ignore.case=TRUE)
  ann <- setdiff(ann,c(cl,"orig.ident"))
  layers <- tryCatch(SeuratObject::Layers(x[["RNA"]]),error=function(e) character())
  list(reductions=stats::setNames(dims,red),umap=umap,space=space,cluster_col=cl %||% NA_character_,annotation_cols=ann,categorical=cat_cols,
    has_data=any(grepl("^data",layers)),has_sct="SCT" %in% SeuratObject::Assays(x),n_cells=ncol(x),n_genes=nrow(x))
}

# Build a clustered-stage session from the object. umap: 2-D reduction to show as "umap"; space: reduction used for
# neighbours / trajectories ("pca" or an integrated one); levels: also compute resolution levels on that space.
import_existing <- function(s,x,cluster_col,annotation_cols=character(),umap=NULL,space=NULL,levels="0.2,0.5,1.0,2.0",source="uploaded Seurat object (existing analysis)") {
  sc <- imp_scan(x); umap <- umap %||% sc$umap; space <- space %||% sc$space
  if(!"RNA" %in% SeuratObject::Assays(x)) stop("The object needs an RNA assay with raw counts.")
  rna <- x[["RNA"]]
  if(length(grep("^counts",SeuratObject::Layers(rna)))>1) {x <- SeuratObject::JoinLayers(x,assay="RNA"); rna <- x[["RNA"]]}
  md <- x[[]]
  if(is.null(cluster_col) || !cluster_col %in% names(md)) stop("Choose the cluster column.")
  if(is.null(umap) || is.na(umap) || !umap %in% names(x@reductions)) stop("The object has no 2-D embedding (UMAP / t-SNE) to show; run the standard pipeline instead.")
  # Keep the user's labels: copy columns the app reserves for its own results under an imported_ name.
  reserved <- c("seurat_clusters","cluster_label","annotation_state","annotation_status",grep("^(harmonized_|final_|prog_|BERLIN_|cluster_res_)|_snn_res\\.",names(md),value=TRUE))
  for(k in intersect(c(cluster_col,annotation_cols),reserved)) md[[paste0("imported_",k)]] <- as.character(md[[k]])
  ann_cols <- vapply(annotation_cols,function(k) if(k %in% reserved) paste0("imported_",k) else k,"",USE.NAMES=FALSE)
  counts <- SeuratObject::LayerData(x,assay="RNA",layer="counts")
  obj <- make_object(counts,md)
  # Normalized values: reuse the object's log-normalized RNA data when present, else LogNormalize.
  reuse <- FALSE
  if(sc$has_data) {d <- tryCatch(SeuratObject::LayerData(x,assay="RNA",layer="data"),error=function(e) NULL)
    if(!is.null(d) && identical(dim(d),dim(counts)) && max(d@x %||% 0)<50 && !isTRUE(all.equal(d@x[seq_len(min(1000,length(d@x)))],counts@x[seq_len(min(1000,length(counts@x)))]))) {
      SeuratObject::LayerData(obj,assay="RNA",layer="data") <- d[rownames(obj),colnames(obj)]; reuse <- TRUE}}
  if(!reuse) obj <- Seurat::NormalizeData(obj,verbose=FALSE)
  obj <- Seurat::FindVariableFeatures(obj,nfeatures=min(2000,nrow(obj)-1),verbose=FALSE)
  if(sc$has_sct) obj[["SCT"]] <- x[["SCT"]]
  # Embeddings: all reductions are copied; the chosen 2-D one also as "umap", the chosen space also as "integrated" when not PCA.
  for(r in names(x@reductions)) {e <- SeuratObject::Embeddings(x,r)[colnames(obj),,drop=FALSE]
    key <- paste0(gsub("[^A-Za-z0-9]","",r),"_"); colnames(e) <- paste0(key,seq_len(ncol(e)))
    obj[[r]] <- SeuratObject::CreateDimReducObject(embeddings=e,key=key,assay="RNA")}
  if(!identical(umap,"umap")) {e <- SeuratObject::Embeddings(x,umap)[colnames(obj),1:2,drop=FALSE]; colnames(e) <- c("umap_1","umap_2")
    obj[["umap"]] <- SeuratObject::CreateDimReducObject(embeddings=e,key="umap_",assay="RNA")}
  red <- if(!is.na(space %||% NA) && space %in% names(obj@reductions)) space else NULL
  if(!is.null(red) && !identical(tolower(red),"pca")) {e <- SeuratObject::Embeddings(obj,red); colnames(e) <- paste0("integrated_",seq_len(ncol(e)))
    obj[["integrated"]] <- SeuratObject::CreateDimReducObject(embeddings=e,key="integrated_",assay="RNA"); red <- "integrated"}
  if(!is.null(red) && identical(tolower(red),"pca") && !"pca" %in% names(obj@reductions)) red <- NULL
  # Clusters from the chosen column.
  cl <- as.character(md[colnames(obj),cluster_col]); if(anyNA(cl)) cl[is.na(cl)] <- "NA"
  lv <- unique(cl); num <- suppressWarnings(as.numeric(lv)); lv <- if(!anyNA(num)) lv[order(num)] else sort(lv)
  obj$seurat_clusters <- factor(cl,levels=lv); Seurat::Idents(obj) <- "seurat_clusters"
  info <- list(levels=numeric(),active="imported",reduction=red %||% "umap",dims=if(!is.null(red)) min(30,ncol(SeuratObject::Embeddings(obj,red))) else 2,
    summary=NULL,markers=list(),imported=list(cluster_col=cluster_col))
  lv_r <- tryCatch(cl_parse_levels(levels),error=function(e) numeric())
  if(length(lv_r) && !is.null(red)) {
    obj <- Seurat::FindNeighbors(obj,reduction=red,dims=seq_len(info$dims),k.param=min(20,ncol(obj)-1),graph.name=c("RNA_nn","RNA_snn"),verbose=FALSE)
    for(r in lv_r) {obj <- Seurat::FindClusters(obj,graph.name="RNA_snn",resolution=r,random.seed=seed,verbose=FALSE); obj[[paste0("cluster_",level_suffix(r))]] <- obj[[cl_col(r)]][,1]}
    obj$seurat_clusters <- factor(cl,levels=lv); Seurat::Idents(obj) <- "seurat_clusters"
    info$levels <- lv_r; info$summary <- tryCatch(cl_summary(obj,lv_r,red,info$dims),error=function(e) NULL)}
  ns <- load_counts(s,counts,source,md)
  ns$object <- obj; ns$stage <- "clustered"
  ns$norm <- list(method=if(sc$has_sct) "sct" else "lognorm",batch_field="none",integration=if(identical(red,"integrated")) space else "none",nfeatures=2000,scale_factor=1e4,
    regress=character(),harmony_vars=character(),warnings=character(),sct_prepared=NA,imported=TRUE)
  ns$clustering <- info
  ns$imported <- list(cluster_col=cluster_col,annotation_cols=ann_cols,umap=umap,space=space,reductions=names(x@reductions),reused_normalized=reuse,
    sct=sc$has_sct,n_clusters=length(lv),time=format(Sys.time(),"%Y-%m-%d %H:%M"))
  ns$imported$qc <- tryCatch(qc_by_group(ns,ann_cols[1] %||% "seurat_clusters"),error=function(e) NULL)
  ns
}

# ---- Quick QC by existing cluster / annotation ----
imp_ribo <- function(obj) {g <- grep("^(RP[SL][0-9]|Rp[sl][0-9])",rownames(obj),value=TRUE); if(!length(g)) return(rep(NA_real_,ncol(obj)))
  cs <- Matrix::colSums(SeuratObject::LayerData(obj,assay="RNA",layer="counts")[g,,drop=FALSE]); 100*cs/pmax(obj$nCount_RNA,1)}
imp_sample_col <- function(s) {md <- s$object[[]]; for(k in c(s$qc_config$group_field,s$condition$design$replicate_field,"sample","orig.ident","sample_id")) if(length(k) && nzchar(k %||% "") && k %in% names(md) && length(unique(md[[k]]))>1 && length(unique(md[[k]]))<=200) return(k); NULL}
# Robust z of each group's median against the medians of all groups (median / MAD across groups).
imp_rz <- function(v) {m <- stats::median(v,na.rm=TRUE); d <- stats::mad(v,na.rm=TRUE); if(!is.finite(d) || d==0) d <- max(stats::sd(v,na.rm=TRUE),1e-9); (v-m)/d}
qc_by_group <- function(s,group_col="seurat_clusters",sample_col=NULL,mad_k=3) {
  obj <- s$object; md <- obj[[]]; if(!group_col %in% names(md)) stop("Unknown column: ",group_col)
  g <- as.character(md[[group_col]]); g[is.na(g)] <- "NA"
  ribo <- if("percent.ribo" %in% names(md)) md$percent.ribo else imp_ribo(obj)
  dbl <- c(grep("scDblFinder.score|doublet.?score|DF.pANN|pANN",names(md),value=TRUE,ignore.case=TRUE))[1]
  dsc <- if(!is.na(dbl)) as.numeric(md[[dbl]]) else NULL
  cls <- c(grep("scDblFinder.class|DF.classification|doublet.?class|predicted_doublet",names(md),value=TRUE,ignore.case=TRUE))[1]
  dcl <- if(!is.na(cls)) tolower(as.character(md[[cls]])) %in% c("doublet","true","1") else NULL
  lc <- log10(pmax(md$nCount_RNA,1)); lf <- log10(pmax(md$nFeature_RNA,1)); mt <- md$percent.mt
  # Dataset-wide adaptive bounds (median +/- k MAD on log counts / genes; mito upper).
  lo_c <- stats::median(lc)-mad_k*stats::mad(lc); lo_f <- stats::median(lf)-mad_k*stats::mad(lf); hi_c <- stats::median(lc)+mad_k*stats::mad(lc)
  hi_m <- if(all(is.na(mt))) Inf else stats::median(mt,na.rm=TRUE)+mad_k*stats::mad(mt,na.rm=TRUE)
  out_cell <- lc<lo_c | lf<lo_f | (!is.na(mt) & mt>hi_m)
  sc <- sample_col %||% imp_sample_col(s); smp <- if(!is.null(sc)) as.character(md[[sc]]) else NULL
  lv <- unique(g); num <- suppressWarnings(as.numeric(lv)); lv <- if(!anyNA(num)) lv[order(num)] else sort(lv)
  t <- do.call(rbind,lapply(lv,function(k) {ix <- g==k
    data.frame(group=k,cells=sum(ix),pct_cells=round(100*mean(ix),2),median_UMI=stats::median(md$nCount_RNA[ix]),median_genes=stats::median(md$nFeature_RNA[ix]),
      median_pct_mt=round(stats::median(mt[ix],na.rm=TRUE),2),median_pct_ribo=round(stats::median(ribo[ix],na.rm=TRUE),2),
      genes_per_UMI=round(stats::median(lf[ix]/pmax(lc[ix],1e-9)),3),
      pct_outlier_cells=round(100*mean(out_cell[ix]),1),pct_high_UMI=round(100*mean(lc[ix]>hi_c),1),
      doublet_score=if(!is.null(dsc)) round(stats::median(dsc[ix],na.rm=TRUE),3) else NA_real_,pct_called_doublet=if(!is.null(dcl)) round(100*mean(dcl[ix]),1) else NA_real_,
      top_sample_pct=if(!is.null(smp)) round(100*max(table(smp[ix]))/sum(ix),1) else NA_real_,top_sample=if(!is.null(smp)) names(which.max(table(smp[ix]))) else NA_character_,
      stringsAsFactors=FALSE)}))
  z_mt <- imp_rz(t$median_pct_mt); z_gn <- imp_rz(log10(t$median_genes)); z_umi <- imp_rz(log10(t$median_UMI)); z_cx <- imp_rz(t$genes_per_UMI)
  ns <- if(!is.null(smp)) length(unique(smp)) else 1
  flag <- function(i) {f <- character()
    if(isTRUE(z_mt[i]>3 && t$median_pct_mt[i]>5)) f <- c(f,"high mitochondrial")
    if(isTRUE(z_gn[i]< -3) || isTRUE(t$pct_outlier_cells[i]>50)) f <- c(f,"low quality (few genes / many outlier cells)")
    if(isTRUE(z_cx[i]< -3) && isTRUE(t$median_genes[i]<stats::median(t$median_genes))) f <- c(f,"low complexity")
    if(isTRUE(z_umi[i]>3) || isTRUE(t$pct_high_UMI[i]>30) || isTRUE(t$pct_called_doublet[i]>40)) f <- c(f,"possible doublets (high UMI)")
    if(isTRUE(t$median_pct_ribo[i]>stats::median(t$median_pct_ribo,na.rm=TRUE)+3*max(stats::mad(t$median_pct_ribo,na.rm=TRUE),1))) f <- c(f,"high ribosomal")
    if(ns>1 && isTRUE(t$top_sample_pct[i]>90) && t$cells[i]>=20) f <- c(f,paste0("sample-specific (",t$top_sample[i],")"))
    if(t$cells[i]<20) f <- c(f,"very small group")
    paste(f,collapse="; ")}
  t$flags <- vapply(seq_len(nrow(t)),flag,""); t$z_mito <- round(z_mt,2); t$z_genes <- round(z_gn,2); t$z_UMI <- round(z_umi,2)
  n_out <- sum(out_cell)
  notes <- c(sprintf("%d groups in '%s'; %d flagged for review. %s of cells (%s) fall outside dataset-wide bounds (%g MAD on log UMI or genes, or high mitochondrial).",
      nrow(t),group_col,sum(nzchar(t$flags)),paste0(round(100*n_out/length(out_cell),1),"%"),format(n_out,big.mark=","),mad_k),
    "Flags compare each group's median with the medians of all groups (robust z > 3) and are prompts for review, not removal criteria: some cell types are naturally small, mitochondria-rich or high in RNA (e.g. plasma cells, cycling cells, macrophages).",
    if(is.null(sc)) "No sample column found, so sample-specific groups are not checked." else paste0("Sample-specific groups use '",sc,"'."),
    if(is.null(dsc) && is.null(dcl)) "No doublet scores in the object; doublets are judged from UMI counts only (scDblFinder in the QC tab can score them)." else paste0("Doublet column used: ",dbl %na_or% cls,"."))
  list(table=t,group_col=group_col,sample_col=sc,mad_k=mad_k,notes=notes,flagged=t$group[nzchar(t$flags)],outlier_cells=n_out,cell_outlier=out_cell)
}
`%na_or%` <- function(a,b) if(is.null(a) || is.na(a)) b else a

qc_group_plot <- function(s,res) {md <- s$object[[]]; g <- as.character(md[[res$group_col]]); g[is.na(g)] <- "NA"
  ribo <- if("percent.ribo" %in% names(md)) md$percent.ribo else imp_ribo(s$object)
  d <- rbind(data.frame(g=g,metric="UMI per cell (log10)",v=log10(pmax(md$nCount_RNA,1))),data.frame(g=g,metric="Genes per cell (log10)",v=log10(pmax(md$nFeature_RNA,1))),
    data.frame(g=g,metric="% mitochondrial",v=md$percent.mt),if(!all(is.na(ribo))) data.frame(g=g,metric="% ribosomal",v=ribo))
  d <- d[!is.na(d$v),,drop=FALSE]; d$g <- factor(d$g,levels=res$table$group); d$flag <- ifelse(as.character(d$g) %in% res$flagged,"Flagged","OK")
  ggplot2::ggplot(d,ggplot2::aes(g,v,fill=flag))+ggplot2::geom_violin(scale="width",colour=NA,alpha=.85)+ggplot2::geom_boxplot(width=.15,outlier.shape=NA,fill="white",alpha=.7)+
    ggplot2::facet_wrap(~metric,ncol=1,scales="free_y")+ggplot2::scale_fill_manual(values=c(OK="#9DB4C7",Flagged="#D9534F"),name=NULL)+
    ggplot2::labs(x=NULL,y=NULL,title=paste0("Quick QC by ",res$group_col),subtitle=paste0(length(res$flagged)," of ",nrow(res$table)," groups flagged for review"))+
    ggplot2::theme_bw(base_size=11)+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45,hjust=1),legend.position="top",plot.title=ggplot2::element_text(face="bold"))}
qc_group_plot_size <- function(res) c(width=min(24,4+0.42*nrow(res$table)),height=9)
qc_group_umap <- function(s,res) {xy <- SeuratObject::Embeddings(s$object,"umap")[,1:2]
  d <- data.frame(x=xy[,1],y=xy[,2],flag=ifelse(as.character(s$object[[res$group_col]][,1]) %in% res$flagged,"Flagged group",ifelse(res$cell_outlier,"Outlier cell","OK")))
  d <- d[order(match(d$flag,c("OK","Outlier cell","Flagged group"))),]
  ggplot2::ggplot(d,ggplot2::aes(x,y,colour=flag))+ggplot2::geom_point(size=max(.15,min(1,8000/nrow(d))),stroke=0)+
    ggplot2::scale_colour_manual(values=c(OK="#D5DCE2",`Outlier cell`="#E8A33D",`Flagged group`="#D9534F"),name=NULL)+ggplot2::coord_equal()+
    ggplot2::guides(colour=ggplot2::guide_legend(override.aes=list(size=3)))+ggplot2::labs(x="UMAP_1",y="UMAP_2",title="Flagged groups and outlier cells on the existing UMAP")+
    ggplot2::theme_classic(base_size=11)+ggplot2::theme(axis.text=ggplot2::element_blank(),axis.ticks=ggplot2::element_blank(),plot.title=ggplot2::element_text(face="bold"))}

# ---- UI ----
import_ui <- function() tags$details(tags$summary("Use the existing analysis in a Seurat object"),
  tags$small(class="muted","For an uploaded Seurat .rds that was already processed: keep its embeddings (UMAP, PCA, Harmony), clusters and annotations, skip QC/normalization/clustering, and run a quick QC per existing cluster or cell type."),
  actionButton("import_open","Load existing embeddings & annotations",class="btn-default wide"))

import_server <- function(input,output,session,s,busy,show_tab,dt) {
  obj_cache <- reactiveVal(NULL)
  observeEvent(input$import_open,{f <- if(!is.null(session$userData$src_file)) session$userData$src_file() else input$upload
    if(is.null(f) || !imp_is_seurat_file(f$datapath,f$name)) {showNotification("Choose a processed Seurat .rds first (step 1: upload it, or open it from this computer).",type="warning"); return()}
    x <- tryCatch(withProgress(message="Reading the Seurat object",imp_read(f$datapath)),error=function(e) {showNotification(conditionMessage(e),type="error"); NULL}); req(x)
    sc <- imp_scan(x); obj_cache(list(x=x,scan=sc,name=f$name))
    r <- sc$reductions; rl <- paste0(names(r)," (",r," dims)")
    showModal(modalDialog(title=paste("Use the existing analysis in",f$name),size="l",easyClose=FALSE,
      tags$p(sprintf("%s cells \u00d7 %s genes. Embeddings found: %s. %s%s",format(sc$n_cells,big.mark=","),format(sc$n_genes,big.mark=","),
        if(length(r)) paste(rl,collapse=", ") else "none",if(sc$has_data) "Log-normalized RNA values found (reused). " else "No normalized values (LogNormalize will be run). ",
        if(sc$has_sct) "SCT assay found (kept)." else "")),
      if(!length(r) || is.na(sc$umap)) div(class="empty-note","No 2-D embedding (UMAP / t-SNE) in this object: use the standard pipeline instead."),
      div(class="inline-inputs",selectInput("imp_cluster","Cluster column",sc$categorical,selected=sc$cluster_col,width="260px"),
        selectInput("imp_umap","2-D embedding to show",names(r)[r==2],selected=sc$umap,width="200px"),
        selectInput("imp_space","Space for neighbours / trajectories",c("(none)"="",names(r)[r>2]),selected=sc$space %na_or% "",width="240px")),
      selectizeInput("imp_ann","Annotation columns to keep for QC and plots (first one is used for the quick QC)",sc$categorical,selected=sc$annotation_cols,multiple=TRUE,width="100%",
        options=list(plugins=list("remove_button","drag_drop"))),
      checkboxInput("imp_levels","Also compute clusters at resolutions 0.2, 0.5, 1.0 and 2.0 on that space (for comparison; the existing clusters stay active)",TRUE),
      tags$small(class="muted","The app's QC, normalization and clustering steps are skipped; the methods text records that the embeddings, clusters and annotations were imported from the object."),
      footer=tagList(modalButton("Cancel"),actionButton("imp_go","Load and run quick QC",class="btn-primary"))))})
  observeEvent(input$imp_go,{z <- obj_cache(); req(z); removeModal()
    st <- tryCatch(withProgress(message="Importing the existing analysis",value=.3,
      import_existing(s(),z$x,input$imp_cluster,input$imp_ann %||% character(),input$imp_umap,if(nzchar(input$imp_space %||% "")) input$imp_space else NA,
        if(isTRUE(input$imp_levels)) "0.2,0.5,1.0,2.0" else "")),error=function(e) {showNotification(paste("Import failed:",conditionMessage(e)),type="error",duration=10); NULL})
    req(st); st$upload_name <- z$name; st$revision <- (s()$revision %||% 0L)+1L
    st$audit <- c(st$audit,list(list(time=format(Sys.time(),"%Y-%m-%d %H:%M:%S"),tool="import_existing_analysis",args=list(file="(uploaded)",cluster_col=input$imp_cluster,
      annotation_cols=paste(input$imp_ann,collapse=", "),umap=input$imp_umap,space=input$imp_space),origin="manual",status="OK")))
    s(st); obj_cache(NULL); show_tab(session,"qc")
    q <- st$imported$qc; showNotification(paste0("Existing analysis loaded: ",st$imported$n_clusters," clusters",if(!is.null(q)) paste0("; quick QC flagged ",length(q$flagged)," of ",nrow(q$table)," groups") else "","."),type="message",duration=10)})
  output$imp_qc_panel <- renderUI({st <- s(); if(is.null(st$imported)) return(NULL)
    cols <- unique(c(st$imported$annotation_cols,"seurat_clusters")); cols <- cols[cols %in% names(st$object[[]])]
    panel("Quick QC by existing annotation",
      tags$p(class="muted",paste0("Imported from the Seurat object: clusters from '",st$imported$cluster_col,"'",if(length(st$imported$annotation_cols)) paste0(", annotations ",paste(st$imported$annotation_cols,collapse=", ")) else "",
        "; embeddings ",paste(st$imported$reductions,collapse=", "),". QC, normalization and clustering were not rerun.")),
      div(class="inline-inputs",selectInput("imp_qc_col","Check by",cols,selected=st$imported$qc$group_col %||% cols[1],width="260px"),
        numericInput("imp_qc_mad","Outlier bound (MADs)",3,2,6,step=.5,width="160px"),actionButton("imp_qc_run","Run quick QC")),
      uiOutput("imp_qc_notes"),fig_output("imp_qc_violin",height=640),fig_output("imp_qc_umap",height=460),
      div(class="download-row",downloadButton("imp_qc_csv","Quick QC table CSV")),DTOutput("imp_qc_table"),
      subtitle="Flags are for review. To remove a flagged group or outlier cells, use 'Subset cells' in step 1 (e.g. remove a cell type), then rerun the analysis on the subset.")})
  qc_res <- reactiveVal(NULL)
  observeEvent(s()$imported,qc_res(s()$imported$qc),ignoreNULL=FALSE)
  observeEvent(input$imp_qc_run,{req(s()$imported); qc_res(tryCatch(qc_by_group(s(),input$imp_qc_col,mad_k=input$imp_qc_mad %||% 3),error=function(e) {showNotification(conditionMessage(e),type="error"); NULL}))})
  output$imp_qc_notes <- renderUI({r <- qc_res(); req(r); tags$div(class="note",lapply(r$notes,tags$p))})
  output$imp_qc_violin <- fig_render("imp_qc_violin",{r <- qc_res(); req(r); qc_group_plot(s(),r)},bg="white",size=function() qc_group_plot_size(qc_res()))
  output$imp_qc_umap <- fig_render("imp_qc_umap",{r <- qc_res(); req(r); qc_group_umap(s(),r)},bg="white",size=function() c(width=7.5,height=5.5))
  output$imp_qc_table <- renderDT({r <- qc_res(); req(r); t <- r$table; t <- t[order(!nzchar(t$flags)),c("group","cells","pct_cells","flags","median_UMI","median_genes","median_pct_mt","median_pct_ribo",
    "pct_outlier_cells","pct_high_UMI","doublet_score","pct_called_doublet","top_sample","top_sample_pct","z_mito","z_genes","z_UMI")]; dt(t,25)})
  output$imp_qc_csv <- downloadHandler(function() dl_name("quick_QC_by",qc_res()$group_col,ext="csv"),function(file) utils::write.csv(qc_res()$table,file,row.names=FALSE))
}
