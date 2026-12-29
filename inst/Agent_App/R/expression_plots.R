# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Expression plots tab: dot heatmap and violin plots for top markers, preset lineage gene sets or a gene list.
# Expression is always log-normalized RNA. Figures are drawn locally; the agent gets only the gene/cluster table.

lineage_table <- function() {
  x <- utils::read.csv("knowledge/lineage_gene_sets.csv",stringsAsFactors=FALSE,check.names=FALSE)
  x[nzchar(x$group),,drop=FALSE]
}
lineage_kb <- lineage_table()

# Species for gene symbols: the confirmed context, else inferred from symbol case.
lineage_species <- function(s) {
  # The data's gene names win when they clearly show the species (e.g. mouse genes with a context left at human).
  dn <- tryCatch(gene_species_from_names(expr_genes(s)),error=function(e) "unknown"); if(dn %in% c("human","mouse")) return(dn)
  sp <- tryCatch(ann_species(s),error=function(e) "auto")
  if(sp %in% c("human","mouse")) return(sp)
  sp <- autopilot_infer_species(s); if(sp %in% c("human","mouse")) sp else "human"
}

lineage_choices <- function() split(lineage_kb$group,factor(lineage_kb$category,levels=unique(lineage_kb$category)))

# Genes for the chosen groups, in group order; a gene listed in several groups is shown under the first.
lineage_genes <- function(s,groups) {
  groups <- unique(trimws(groups)); groups <- groups[nzchar(groups)]
  bad <- setdiff(groups,lineage_kb$group)
  if(!length(groups)) stop("Choose at least one lineage gene set.")
  if(length(bad)) stop(paste0("Lineage gene set not found: ",paste(head(bad,3),collapse=", "),". Use list_lineage_gene_sets for the names."))
  sp <- lineage_species(s)
  rows <- lapply(groups,function(g) {r<-lineage_kb[lineage_kb$group==g,][1,];genes<-strsplit(r[[sp]],";",fixed=TRUE)[[1]]
    data.frame(group=g,gene=trimws(genes),stringsAsFactors=FALSE)})
  d <- do.call(rbind,rows); d <- d[!duplicated(d$gene),,drop=FALSE]
  m <- gene_map(d$gene,expr_genes(s)); g <- m$gene[match(d$gene,m$query)]
  d$gene <- ifelse(is.na(g),d$gene,g); d$found <- !is.na(g); d <- d[!duplicated(d$gene),,drop=FALSE]
  d
}

be_lineage_dotplot <- function(s,groups) {
  need(s,"clustered")
  if(length(groups)==1) groups <- strsplit(groups,",",fixed=TRUE)[[1]]
  d <- lineage_genes(s,groups); f <- d[d$found,,drop=FALSE]
  if(!nrow(f)) stop("No genes of the chosen lineage sets are measured in this dataset.")
  if(nrow(f)>80) stop("Choose fewer lineage gene sets (at most 80 genes).")
  s$berlin$dotplot <- list(assay=expr_assay(s),table=be_dot_compute(s,f$gene),missing=d$gene[!d$found],genes=f$gene,group_of=setNames(f$group,f$gene),
    source=paste0("Lineage gene sets (",length(unique(f$group)),")"),species=lineage_species(s))
  s
}

# Cluster factor labelled with identities, for violins and dot plots.
expr_cluster_factor <- function(s,labels=TRUE) {
  cl <- as.character(s$object$seurat_clusters); lev <- unique(cl); lev <- lev[order(suppressWarnings(as.numeric(lev)),lev)]
  lab <- if(labels) vapply(lev,function(k) be_cluster_label(s,k),"") else lev
  factor(lab[match(cl,lev)],levels=lab)
}

expr_group_fields <- function(s) {
  if(is.null(s$object)) return(character())
  m <- s$object[[]]
  ok <- vapply(names(m),function(k) {v<-m[[k]]; !is.numeric(v) && length(unique(v))>=2 && length(unique(v))<=40},TRUE)
  setdiff(names(m)[ok],c("seurat_clusters",grep("_snn_res\\.",names(m),value=TRUE)))
}

expr_violin <- function(s,genes,group_by="cluster",split_by="none",style=c("dots","scpubr","basic"),labels=TRUE) {
  p <- expr_violin_core(s,genes,group_by,split_by,style,labels)
  gcol <- if(identical(group_by,"cluster")) "seurat_clusters" else group_by
  tryCatch(fp_plot(p,s,group=gcol,split=split_by,group_label="Groups (x axis)",
    extra=paste0("Values: ",expr_assay(s)," data layer",if(identical(group_by,"cluster") && labels) "; cluster names are the current labels" else "")),error=function(e) p)
}
expr_violin_core <- function(s,genes,group_by="cluster",split_by="none",style=c("dots","scpubr","basic"),labels=TRUE) {
  need(s,"clustered"); style <- match.arg(style)
  genes <- unique(genes[genes %in% expr_genes(s)])
  if(!length(genes)) stop("No measured genes chosen.")
  if(length(genes)>12) stop("Choose at most 12 genes for violin plots.")
  a <- expr_assay(s); q <- s$object; Seurat::DefaultAssay(q) <- a
  q@meta.data$berlin_group <- if(identical(group_by,"cluster")) expr_cluster_factor(s,labels) else factor(as.character(q[[group_by]][,1]))
  sp <- if(!identical(split_by,"none") && split_by %in% names(q[[]])) split_by else NULL
  if(!is.null(sp)) {q@meta.data$berlin_split <- factor(as.character(q[[sp]][,1])); sp <- "berlin_split"}
  nc <- min(3,length(genes))
  if(style=="dots") {
    x <- SeuratObject::LayerData(q,assay=a,layer="data"); grp <- q@meta.data$berlin_group; spv <- if(!is.null(sp)) q@meta.data$berlin_split else NULL
    ylab <- if(a=="SCT") "SCT expression" else "Log expression"
    lv <- levels(grp); keyed <- FALSE; keylab <- NULL
    if(max(nchar(lv))>12) {  # long group names: number the groups on the axis and explain them in one shared key
      ids <- if(identical(group_by,"cluster")) sub(" \u00b7 .*$","",lv) else as.character(seq_along(lv))
      if(anyDuplicated(ids)) ids <- as.character(seq_along(lv))
      keylab <- vapply(seq_along(lv),function(i) paste(strwrap(if(startsWith(lv[i],paste0(ids[i]," \u00b7 "))) lv[i] else paste0(ids[i]," \u00b7 ",lv[i]),46),collapse="\n"),"")
      grp <- factor(ids[match(as.character(grp),lv)],levels=ids); keyed <- is.null(spv)
    }
    ps <- lapply(genes,function(g) {d <- data.frame(x=grp,y=as.numeric(x[g,])); if(!is.null(spv)) d$fill <- spv
      pp_violin(d,max_pts=if(is.null(spv)) 300 else 150,name=if(!is.null(spv)) split_by else NULL,labels=if(keyed) keylab else NULL)+
        ggplot2::labs(title=g,x=if(identical(group_by,"cluster")) "seurat_clusters" else group_by,y=ylab)+pp_theme(11)+
        ggplot2::theme(plot.title=ggplot2::element_text(face="bold.italic",hjust=0),axis.text.x=ggplot2::element_text(angle=if(max(nchar(levels(grp)))>3) 45 else 0,hjust=if(max(nchar(levels(grp)))>3) 1 else .5,size=10.5),
          legend.position=if(is.null(spv) && !keyed) "none" else "bottom")+
        (if(keyed) ggplot2::guides(colour=ggplot2::guide_legend(ncol=2,override.aes=list(size=3,alpha=1),title=NULL)) else NULL)})
    p <- patchwork::wrap_plots(ps,ncol=nc)
    if(!is.null(spv) || keyed) p <- p+patchwork::plot_layout(guides="collect")&ggplot2::theme(legend.position="bottom",legend.text=ggplot2::element_text(size=10))
    if(!is.null(spv) && !is.null(keylab)) p <- p+patchwork::plot_annotation(caption=paste(sub("\n"," ",keylab),collapse="   "))
    return(p)
  }
  if(style=="scpubr" && requireNamespace("SCpubr",quietly=TRUE)) {
    p <- tryCatch({old<-options(SCpubr.verbose=FALSE);on.exit(options(old));
      SCpubr::do_ViolinPlot(sample=q,features=genes,assay=a,group.by="berlin_group",split.by=sp,ncol=nc,order=FALSE,
        plot_boxplot=is.null(sp),font.size=11,axis.text.x.angle=45,legend.position=if(is.null(sp)) "none" else "bottom",
        legend.title=if(is.null(sp)) NULL else split_by,ylab=paste(genes,if(a=="SCT") "(SCT expr.)" else "(log expr.)"),xlab=rep("",length(genes)))},error=function(e) {if(exists("live_log",mode="function")) live_log("scpubr_violin_failed",error=conditionMessage(e));NULL})
    if(!is.null(p)) return(p)
  }
  Seurat::VlnPlot(q,features=genes,assay=a,group.by="berlin_group",split.by=sp,pt.size=0,ncol=nc)&
    ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45,hjust=1),axis.title.x=ggplot2::element_blank())
}
expr_violin_size <- function(n_genes,n_groups) {nc<-min(3,n_genes);nr<-ceiling(n_genes/nc)
  c(width=max(7,nc*max(3.2,1.6+.45*n_groups)),height=max(4.5,nr*3.4+1.4))}

expression_ui <- function() tabPanel("Expression plots",value="expression",
  panel("Genes to plot",
    radioButtons("be_dot_mode","Genes",c("Lineage gene sets"="lineage","Top markers per cluster"="markers","My gene list"="list"),selected="lineage",inline=TRUE),
    conditionalPanel("input.be_dot_mode === 'lineage'",
      selectizeInput("expr_lineage","Lineage and cell-state gene sets",choices=lineage_choices(),multiple=TRUE,
        selected=c("T cells (pan)","CD4 T cells","CD8 T cells","NK cells","B cells","Classical monocytes","Macrophages","cDC2"),
        options=list(plugins=list("remove_button"))),
      textOutput("expr_species")),
    conditionalPanel("input.be_dot_mode === 'markers'",numericInput("be_dot_top","Markers per cluster",3,1,10,step=1)),
    conditionalPanel("input.be_dot_mode === 'list'",
      textAreaInput("be_dot_genes","Gene symbols (up to 80): comma separated, or one group per line as Group: Gene1, Gene2",
        be_default_gene_groups,rows=10,width="100%"),
      tags$small(class="text-muted","An R list such as markers <- list(B_Cells = c(\"Cd19\", \"Ms4a1\"), ...) can be pasted as is. Mouse and human symbols are matched to the dataset.")),
    action("be_dot_run","Draw dot heatmap"),
    subtitle="Lineage sets use mouse or human symbols to match the dataset. The violin gene list below is filled from the dot heatmap."),
  panel("Dot heatmap",
    div(class="inline-inputs",radioButtons("be_dot_color","Colour",c("Z-score per gene"="scaled","Mean log expression"="mean"),inline=TRUE),
      radioButtons("be_dot_orient","Layout",c("Genes as columns"="cols","Genes as rows (flipped, for long lists)"="rows"),inline=TRUE),
      radioButtons("be_dot_style","Style",c("SCpubr (if installed)"="scpubr","Basic"="basic"),inline=TRUE)),
    div(class="inline-inputs",uiOutput("be_dot_group_ui"),uiOutput("be_dot_split_ui")),
    uiOutput("be_dot_plot_ui"),
    div(class="download-row",downloadButton("be_dot_csv","Table CSV")),
    textOutput("be_dot_missing"),tags$details(tags$summary("Values per cluster"),DTOutput("be_dot_table")),
    subtitle="Dot size: % of cells in the cluster with the gene detected. Colour: mean log-normalized expression, z-scored per gene across clusters by default. Clusters are labelled with their reviewed, proposed or top-ranked identity."),
  panel("Violin plots",
    selectizeInput("expr_vln_genes","Genes (up to 12)",choices=NULL,multiple=TRUE,options=list(maxItems=12,plugins=list("remove_button"),placeholder="Type gene symbols")),
    div(class="inline-inputs",uiOutput("expr_vln_group_ui"),uiOutput("expr_vln_split_ui"),
      radioButtons("expr_vln_style","Style",c("Violin + cells as dots"="dots","SCpubr (if installed)"="scpubr","Basic"="basic"),selected="dots",inline=TRUE)),
    action("expr_vln_run","Draw violin plots"),uiOutput("expr_vln_plot_ui"),
    subtitle="Log-normalized RNA expression per cell. Split by a condition (e.g. KO vs WT) to compare it within each cluster."),
  panel("Genes on UMAP",
    selectizeInput("feature_genes","Genes (up to 9)",choices=NULL,multiple=TRUE,options=list(maxItems=9,plugins=list("remove_button"),placeholder="Type gene symbols, e.g. Tcf7")),
    div(class="inline-inputs",uiOutput("feature_split_ui"),action("inspect","Show on UMAP")),
    uiOutput("gene_plot_ui"),uiOutput("gene_note"),
    tags$h4("Expression per cluster"),DTOutput("gene_table"),
    subtitle="One square panel per gene, cells expressing it drawn on top. Split by a condition to compare it side by side (same colour scale within a gene)."),
  panel("Pathway scores (UCell)",
    selectizeInput("ucell_paths","Pathways from the gene-set library (type to search; up to 60)",choices=NULL,multiple=TRUE,width="100%",
      options=list(maxItems=60,plugins=list("remove_button"),placeholder="e.g. HALLMARK.E2F.TARGETS")),
    actionLink("ucell_hallmark","Select all Hallmark pathways"),
    textAreaInput("ucell_custom","Your own gene sets (one per line: Name: Gene1, Gene2, ...)","",rows=3,width="100%",placeholder="NK_receptors: Ncr1, Klrb1c, Tyrobp, Fcer1g"),
    action("ucell_run","Score and add to metadata"),uiOutput("ucell_status"),DTOutput("ucell_table"),
    subtitle="UCell ranks each cell's genes and scores how high a gene set ranks (0 to 1; robust to sequencing depth). Each set becomes a metadata column UCell_<name>, which can be plotted and tested below, in the Metadata tab and in the reports. Sets need at least 3 measured genes."),
  panel("Explore a feature: metadata or gene",
    div(class="inline-inputs",radioButtons("fx_source","Feature",c("Metadata column"="meta","Gene"="gene"),inline=TRUE),
      selectizeInput("fx_feature","Metadata column or gene (type to search)",choices=NULL,width="420px",options=list(placeholder="Choose a column or gene"))),
    div(class="inline-inputs",radioButtons("fx_type","Plot",c("Violin"="violin","Box"="box","UMAP"="umap"),inline=TRUE),
      uiOutput("fx_group_ui"),uiOutput("fx_cond_ui"),uiOutput("fx_rep_ui")),
    div(class="inline-inputs",uiOutput("fx_groups_ui"),checkboxInput("fx_show_p","Show p-values on the plot",TRUE)),
    action("fx_run","Plot and test"),
    fig_output("fx_plot",height=520),uiOutput("fx_notes"),
    div(class="download-row",downloadButton("fx_csv","Statistics CSV")),
    tags$h4("Between conditions within each group"),DTOutput("fx_within"),
    tags$h4("Across groups"),DTOutput("fx_across"),
    subtitle=paste("Numeric features (scores, QC metrics, genes): across groups by Kruskal-Wallis, then each group vs all other cells (Wilcoxon, BH).",
      "Between conditions within each group the primary test uses the replicates, because cells from one sample are not independent: a Welch t-test on per-replicate means",
      "(pseudobulk), or with >= 3 replicates per condition a linear mixed model with the replicate as random effect; BH-adjusted across groups. The cell-level Wilcoxon p is shown for reference only.",
      "Categorical features: % of cells per category, chi-square across groups, t-test on per-replicate proportions between conditions. Genes use the expression values chosen under Markers (RNA log-normalized or SCT).")))
