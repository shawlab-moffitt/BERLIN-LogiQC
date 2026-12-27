# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# BERLIN extensions, placed in the workflow tab each belongs to (no separate BERLIN tab).
be_capture_import_ui <- function() tags$details(tags$summary("Load several 10x captures"),
   tags$p(class="muted","Stage each called-cell capture (matrix, barcodes, features), then load them together; the capture becomes the QC group and the default integration batch."),
   fileInput("be_mtx","Matrix (.mtx / .mtx.gz)",accept=c(".mtx",".gz")),
   fileInput("be_barcodes","Barcodes TSV",accept=c(".tsv",".gz")),
   fileInput("be_features","Features TSV",accept=c(".tsv",".gz")),
   selectInput("be_feature_col","Feature identifiers",c("Gene symbols (column 2)"=2,"Gene IDs (column 1)"=1)),
   action("be_stage","Stage capture"),actionButton("be_reset_captures","Clear staged",class="btn-default wide"),textOutput("be_captures"),
   action("be_load_captures","Load staged captures"))
be_doubletfinder_panel <- function() panel("DoubletFinder (optional second doublet method)",
   tags$p("Scores each capture separately (100–6,000 eligible cells per capture) to compare with scDblFinder above. pK is exploratory and needs sensitivity review. No cells are removed automatically."),
   div(class="inline-inputs",numericInput("be_df_rate","Expected doublet fraction",.05,.001,.3,step=.01),numericInput("be_df_pk","pK",.01,.005,.1,step=.005),numericInput("be_df_pcs","PCs",20,3,50)),
   action("be_df_run","Score with DoubletFinder"),DTOutput("be_df_table"))
be_cycle_panel <- function() panel("Cell cycle & regression sensitivity",
   action("be_cycle_run","Score cell cycle (S/G2M)"),DTOutput("be_cycle_table"),
   div(class="inline-inputs",selectInput("be_reg_cov","Covariate",choices=c("nCount_RNA","nFeature_RNA","percent.mt","S.Score","G2M.Score","cycle_difference")),action("be_reg_run","Preview regression only")),
   DTOutput("be_reg_table"),
   subtitle="Scores are not regressed and no cells are removed; the preview shows how much a covariate would change the PCA.")
be_tsne_panel <- function() panel("tSNE",
   div(class="inline-inputs",numericInput("be_tsne_dims","PCs",20,2,100),numericInput("be_tsne_perp","Perplexity",30,2,100),action("be_tsne_run","Run tSNE")),
   fig_output("be_tsne_fig",height=380),subtitle="An additional view; don't tune clusters to its geometry.")
be_resolution_panel <- function() panel("Compare clustering resolutions",
   div(class="inline-inputs",textInput("be_res_values","Resolutions","0.2,0.5,0.8,1.0"),action("be_res_run","Compare")),DTOutput("be_res_table"),
   subtitle="Uses the current graph; cluster counts and agreement (ARI) with the current clustering. Nothing is adopted.")
be_overlap_panel <- function() panel("Marker overlap with gene sets (Jaccard)",
   selectInput("be_set_source","Gene-set library",choices=c("Species-specific local panels"="panels","User-registered sets"="custom","Original BERLIN pathway library (installed package)"="berlin_pathways",setNames(berlin_tissues,paste("ScType:",berlin_tissues)))),
   div(class="inline-inputs",textInput("be_set_query","Search term / all","all"),action("be_list_sets","Explore gene sets")),DTOutput("be_set_catalog"),
   div(class="inline-inputs",numericInput("be_overlap_fc","Min positive logFC",.25,0,5,step=.05),
    numericInput("be_overlap_pct","Min detection fraction",.1,0,1,step=.05),numericInput("be_overlap_p","Max adjusted p",.05,0,1,step=.01)),
   action("be_overlap_run","Calculate overlap"),DTOutput("be_overlap_table"),downloadButton("be_overlap_csv","Overlap CSV"),
   tags$details(tags$summary("Register your own gene sets"),fileInput("be_custom_sets_file","CSV with columns set,gene",accept=".csv"),action("be_custom_sets_save","Register gene sets")),
   subtitle="Jaccard and overlap are descriptive, not a calibrated enrichment test.")
be_sctype_panel <- function() panel("ScType tissue-marker annotation",
   tags$p("Needs current cluster markers and a confirmed annotation context. ScType tissue models are human-oriented; for mouse data prefer mouse panels, scGate mouse models or a mouse atlas."),
   div(class="inline-inputs",selectInput("be_tissue","ScType tissue",choices=berlin_tissues,selected="immune"),
     numericInput("be_min_markers","Min measured markers",2,2,20),numericInput("be_sctype_min","Min mean cluster score",.25,0,5,step=.05)),
   action("be_sctype","Run ScType"),DTOutput("be_sctype_summary"))
be_custom_gate_panel <- function() panel("Custom hierarchical scGate models",
   tags$details(tags$summary("Register a model"),
     fileInput("be_gate_file","Model CSV (levels,use_as,name,signature)",accept=".csv"),
     div(class="inline-inputs",textInput("be_gate_id","Model ID","custom_gate"),textInput("be_gate_label","Identity label",""),
       selectInput("be_gate_species","Organism",c("Human"="human","Mouse"="mouse"))),
     action("be_gate_save","Register model"),
     tags$p(class="muted","Rows: level1, level2, …; use_as positive or negative; signature = semicolon-separated genes.")),
   uiOutput("be_gate_select"),
   div(class="inline-inputs",numericInput("be_gate_pos","Positive threshold",.2,.01,1,step=.05),numericInput("be_gate_neg","Negative threshold",.2,.01,1,step=.05)),
   action("be_gate_run","Run registered model"),
   uiOutput("be_legacy_gate_select"),action("be_legacy_gate_run","Run original BERLIN positive signature"),
   subtitle="Results join the other methods above. Original BERLIN signatures are human-oriented.")
be_export_ui <- function() tagList(
   div(class="download-row",downloadButton("report","HTML report"),downloadButton("be_full_rds","Seurat RDS (all results)"),
     downloadButton("be_meta_csv","Metadata CSV"),downloadButton("be_h5","H5Seurat"),downloadButton("download_audit","Audit CSV")),
   div(class="inline-inputs",uiOutput("be_subset_choice"),downloadButton("be_subset_rds","Cluster subset RDS")),
   tags$p(class="muted","The RDS and metadata include per-cell reference predictions and resolution sweeps when run. H5Seurat needs SeuratDisk."))

# Dot heatmap: dot size = % of cells with the gene detected, colour = expression (z-scored per gene across
# clusters by default, so genes with different levels are comparable), clusters labelled with their identity.
be_scpubr_ok <- function() all(vapply(c("SCpubr","viridis","forcats"),function(p) requireNamespace(p,quietly=TRUE),TRUE))
# SCpubr (Blanco-Carmona) dot plot: computed from the cells, markers grouped under the cluster they mark.
# Rows of the dot heatmap: one per group (cluster with identity by default, or any metadata column), optionally split
# by a second column (e.g. genotype): "3 · CD8 T cell · Stemness | KO". Rows with fewer than min_cells (10) cells are left out.
be_dot_rows <- function(s,group_by="cluster",split_by="none",labels=TRUE,min_cells=10) {
  g <- if(identical(group_by,"cluster")) expr_cluster_factor(s,labels) else {v<-as.character(s$object[[group_by]][,1]); lv<-unique(v[!is.na(v)])
    lv<-lv[order(suppressWarnings(as.numeric(sub(" .*","",lv))),lv)]; factor(v,levels=lv)}
  if(identical(split_by,"none") || is.null(split_by) || !split_by %in% names(s$object[[]])) {r <- g} else {
    sp <- as.character(s$object[[split_by]][,1]); d <- s$condition$design
    sl <- if(!is.null(d) && identical(d$condition_field,split_by)) unique(c(d$reference,d$test,sort(unique(sp)))) else sort(unique(sp))
    lev <- as.vector(t(outer(levels(g),sl,paste,sep=" | "))); r <- factor(ifelse(is.na(g)|is.na(sp),NA,paste(as.character(g),sp,sep=" | ")),levels=lev)}
  n <- table(r); keep <- names(n)[n>=min_cells]; r[!as.character(r) %in% keep] <- NA; droplevels(r)
}
be_dot_rows_table <- function(s,genes,rows) {
  a<-expr_assay(s);x<-SeuratObject::LayerData(s$object,assay=a,layer="data");c<-if(a=="RNA") get_counts(s) else SeuratObject::LayerData(s$object,assay=a,layer="counts")
  do.call(rbind,lapply(levels(rows),function(k) {j<-which(rows==k)
    data.frame(cluster=k,n_cells=length(j),gene=genes,mean_log=as.numeric(Matrix::rowMeans(x[genes,j,drop=FALSE])),
      detected_pct=100*as.numeric(Matrix::rowMeans(c[genes,j,drop=FALSE]>0)),stringsAsFactors=FALSE)}))
}
be_dot_fig_scpubr <- function(s,color="scaled",labels=TRUE,group_by="cluster",split_by="none",flip=FALSE) {
  d<-s$berlin$dotplot;a<-d$assay %||% "RNA";q<-s$object;Seurat::DefaultAssay(q)<-a
  rows<-be_dot_rows(s,group_by,split_by,labels); q<-q[,!is.na(rows)]; rows<-droplevels(rows[!is.na(rows)])
  q@meta.data$berlin_cluster<-factor(as.character(rows),levels=rev(levels(rows)))
  genes<-d$genes %||% unique(d$table$gene)
  go<-be_dot_groups(d)
  feat<-if(!is.null(go)) {g<-unname(go[genes]);split(genes,factor(g,levels=unique(g)))} else genes
  old<-options(SCpubr.verbose=FALSE);on.exit(options(old))
  p<-SCpubr::do_DotPlot(sample=q,features=feat,assay=a,group.by="berlin_cluster",zscore.data=identical(color,"scaled"),
    dot.scale=7,font.size=11,axis.text.x.angle=90,legend.position="right",plot.title=d$source %||% NULL,flip=isTRUE(flip),
    plot.subtitle=expr_assay_label(a))
  # Wrap group headings so short groups (1-2 genes) don't cut them off.
  if(is.list(feat)&&!is.null(p$facet$params$labeller)) {p$facet$params$labeller<-ggplot2::label_wrap_gen(width=12)
    p<-p+ggplot2::theme(strip.text=ggplot2::element_text(size=8.5,lineheight=.85),strip.clip="off")}
  p
}
# Gene -> group heading (marker of cluster k, or lineage set), or NULL for a plain gene list.
be_dot_groups <- function(d) if(!is.null(d$group_of)) d$group_of else if(!is.null(d$marker_of)) setNames(paste("Cluster",d$marker_of),names(d$marker_of)) else NULL
# flip = TRUE puts genes on the rows and clusters on the columns, so long gene lists fit.
be_dot_fig <- function(s,color=c("scaled","mean"),labels=TRUE,style=c("scpubr","basic"),group_by="cluster",split_by="none",flip=FALSE) {
  color<-match.arg(color);style<-match.arg(style); group_by<-group_by %||% "cluster"; split_by<-split_by %||% "none"
  d<-s$berlin$dotplot;genes<-if(!is.null(d$genes)) d$genes else unique(d$table$gene); note<-NULL
  if(style=="scpubr"&&be_scpubr_ok()) {p<-tryCatch(be_dot_fig_scpubr(s,color,labels,group_by,split_by,flip),error=function(e) {if(exists("live_log",mode="function")) live_log("scpubr_failed",error=conditionMessage(e));NULL})
    # SCpubr drops genes detected in very few cells; a missing column would read as "not measured", so draw the basic plot instead.
    dropped <- if(!is.null(p) && "Gene" %in% names(p$data)) setdiff(genes,as.character(unique(p$data$Gene))) else character()
    if(!is.null(p) && !length(dropped)) return(p)
    if(length(dropped)) note <- paste0("Basic style: SCpubr would drop ",length(dropped)," rarely detected gene(s) (",paste(utils::head(dropped,6),collapse=", "),if(length(dropped)>6) ", ...",")")}
  custom<-!(identical(group_by,"cluster") && identical(split_by,"none"))
  z<-if(custom) be_dot_rows_table(s,genes,be_dot_rows(s,group_by,split_by,labels)) else d$table
  cl<-unique(z$cluster); if(!custom) cl<-cl[order(suppressWarnings(as.numeric(cl)),cl)]
  if(color=="scaled") {z$value<-ave(z$mean_log,z$gene,FUN=function(v) {sd<-stats::sd(v);if(!is.finite(sd)||sd==0) v*0 else (v-mean(v))/sd});z$value<-pmax(pmin(z$value,2.5),-2.5)}
  else z$value<-z$mean_log
  lab<-if(labels && !custom) vapply(cl,function(k) be_cluster_label(s,k),"") else cl
  if(flip) {z$gene<-factor(z$gene,levels=rev(genes));z$cluster<-factor(z$cluster,levels=cl,labels=lab)}
  else {z$gene<-factor(z$gene,levels=genes);z$cluster<-factor(z$cluster,levels=rev(cl),labels=rev(lab))}
  p<-ggplot2::ggplot(z,if(flip) ggplot2::aes(x=cluster,y=gene,size=detected_pct,color=value) else ggplot2::aes(x=gene,y=cluster,size=detected_pct,color=value))+
    ggplot2::geom_point()+ggplot2::scale_size_area(max_size=7,limits=c(0,100),breaks=c(25,50,75,100))+
    (if(color=="scaled") ggplot2::scale_color_gradient2(low="#3B6FB6",mid="#F2F2F2",high="#C0392B",midpoint=0,limits=c(-2.5,2.5))
     else ggplot2::scale_color_viridis_c())+
    ggplot2::theme_minimal(base_size=11)+(if(flip) ggplot2::theme(axis.text.x=ggplot2::element_text(angle=60,hjust=1,vjust=1),axis.text.y=ggplot2::element_text(face="italic"))
      else ggplot2::theme(axis.text.x=ggplot2::element_text(angle=60,hjust=1,vjust=1,face="italic")))+ggplot2::theme(
      panel.grid.major=ggplot2::element_line(color="#EEEEEE"))+
    ggplot2::labs(x=NULL,y=NULL,size="% detected",color=if(color=="scaled") "Expression\n(z-score)" else "Mean log\nexpression",
      title=d$source %||% NULL,subtitle=paste(c(expr_assay_label(d$assay %||% "RNA"),note),collapse="  \u00b7  "))
  go<-be_dot_groups(d)
  if(!is.null(go)) {
    z$block<-factor(unname(go[as.character(z$gene)]),levels=unique(unname(go[genes])))
    p<-ggplot2::`%+%`(p,z)+(if(flip) ggplot2::facet_grid(block~.,scales="free_y",space="free_y",labeller=ggplot2::label_wrap_gen(width=14))
      else ggplot2::facet_grid(.~block,scales="free_x",space="free_x",labeller=ggplot2::label_wrap_gen(width=7)))+
      ggplot2::theme(strip.text=ggplot2::element_text(size=8.5,lineheight=.85),strip.text.y=ggplot2::element_text(angle=0,hjust=0),panel.spacing=grid::unit(4,"pt"),strip.clip="off",
        panel.border=ggplot2::element_rect(fill=NA,color="#DDDDDD",linewidth=.3))
  }
  p
}
be_dot_size <- function(s,group_by="cluster",split_by="none",flip=FALSE) {d<-s$berlin$dotplot;n_g<-length(d$genes %||% unique(d$table$gene))
  n_c<-if(identical(group_by %||% "cluster","cluster") && identical(split_by %||% "none","none")) length(unique(d$table$cluster)) else
    length(levels(be_dot_rows(s,group_by %||% "cluster",split_by %||% "none")))
  w<-if(identical(group_by %||% "cluster","cluster") && identical(split_by %||% "none","none")) 0 else 1.5
  if(isTRUE(flip)) {plain <- identical(group_by %||% "cluster","cluster") && identical(split_by %||% "none","none")
    lab <- tryCatch(if(plain) vapply(unique(as.character(d$table$cluster)),function(k) be_cluster_label(s,k),"") else levels(be_dot_rows(s,group_by %||% "cluster",split_by %||% "none")),error=function(e) "")
    # rotated column labels take height in proportion to their length
    return(c(width=max(6,4.8+.42*n_c+w),height=max(4,2.2+.26*n_g+.075*min(80,max(nchar(lab),0)))))}
  c(width=max(7,4.5+.33*n_g+w),height=max(4,2.2+.42*n_c))}
