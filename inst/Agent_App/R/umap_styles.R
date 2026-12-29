# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# UMAP styles (Embedding tab): publication / artistic renderings of the embedding with optional packages.
# Every style that needs a package checks for it; styles with a built-in equivalent fall back to it and say so in the
# caption, the others show how to install the package.

us_styles <- list(
  clean=list(label="Clean: soft silhouette, numbered clusters and a legend (built in)",pkgs=character(),kind="group"),
  default=list(label="Seurat DimPlot",pkgs="Seurat",kind="group"),
  scpubr=list(label="SCpubr: outlined dots, boxed labels",pkgs="SCpubr",kind="group"),
  scpubr_feature=list(label="SCpubr: feature plot (gene)",pkgs="SCpubr",kind="gene"),
  ditto=list(label="dittoSeq: colour-blind-safe, boxed labels",pkgs="dittoSeq",kind="group"),
  sccustom=list(label="scCustomize: DimPlot_scCustom",pkgs="scCustomize",kind="group",native_only=TRUE),
  scp=list(label="SCP: CellDimPlot with outlines",pkgs="SCP",kind="group",native_only=TRUE),
  hull_corner=list(label="Smooth outlines + corner axes (ggunchull, tidydr)",pkgs=c("ggunchull","tidydr"),fallback="ggforce",kind="group"),
  mark_hull=list(label="Labelled hulls (ggforce)",pkgs="ggforce",kind="group"),
  glow=list(label="Glow on dark background (ggshadow)",pkgs="ggshadow",kind="group"),
  density=list(label="Expression density (Nebulosa)",pkgs="Nebulosa",fallback="ks",kind="gene"),
  pointdensity=list(label="Cell density (ggpointdensity)",pkgs="ggpointdensity",kind="none"),
  hdr=list(label="Where each condition concentrates (ggdensity)",pkgs="ggdensity",kind="split"),
  hex=list(label="Hexagon bins of a gene (schex)",pkgs="schex",fallback="hexbin",kind="gene"))

us_has <- function(p) all(vapply(p,requireNamespace,TRUE,quietly=TRUE))
us_status <- function(k) {st <- us_styles[[k]]; if(us_has(st$pkgs)) "ok" else if(!is.null(st$fallback) && us_has(st$fallback)) "fallback" else "missing"}
us_choices <- function() {k <- names(us_styles); lab <- vapply(k,function(x) {st <- us_status(x); paste0(us_styles[[x]]$label,switch(st,ok="",fallback=" \u2014 built-in equivalent",missing=" \u2014 not installed"))},"")
  stats::setNames(k,lab)}
us_install_cmd <- list(SCpubr='install.packages("SCpubr")',dittoSeq='BiocManager::install("dittoSeq")',scCustomize='install.packages("scCustomize")',
  SCP='remotes::install_github("zhanghao-njmu/SCP")',ggunchull='remotes::install_github("sajuukLyu/ggunchull")',tidydr='install.packages("tidydr")',
  ggforce='install.packages("ggforce")',ggshadow='install.packages("ggshadow")',Nebulosa='BiocManager::install("Nebulosa")',ks='install.packages("ks")',
  ggpointdensity='install.packages("ggpointdensity")',ggdensity='install.packages("ggdensity")',schex='BiocManager::install("schex")',hexbin='install.packages("hexbin")',
  MetBrewer='install.packages("MetBrewer")',scico='install.packages("scico")',ggsci='install.packages("ggsci")',paletteer='install.packages("paletteer")')
us_missing_msg <- function(k) {p <- us_styles[[k]]$pkgs; p <- p[!vapply(p,requireNamespace,TRUE,quietly=TRUE)]
  paste0("This style needs ",paste(p,collapse=", "),". Install with: ",paste(unlist(us_install_cmd[p]),collapse="; "),", then restart the app.")}

# ---- palettes ----
us_palettes <- c("Default"="default","Okabe-Ito (colour-blind safe)"="okabe","MetBrewer: Renoir"="met:Renoir","MetBrewer: Klimt"="met:Klimt","MetBrewer: Hiroshige"="met:Hiroshige",
  "MetBrewer: Signac"="met:Signac","MetBrewer: Cross"="met:Cross","scico: batlow"="scico:batlow","scico: roma"="scico:roma","ggsci: Nature (npg)"="ggsci:npg",
  "ggsci: Lancet"="ggsci:lancet","ggsci: NEJM"="ggsci:nejm","ggsci: JCO"="ggsci:jco","Tableau 10"="tableau","viridis"="viridis")
us_palette <- function(name,n) {
  if(is.null(name) || identical(name,"default") || n<1) return(NULL)
  stretch <- function(v) if(length(v)>=n) v[seq_len(n)] else grDevices::colorRampPalette(v)(n)
  if(identical(name,"okabe")) return(stretch(c("#E69F00","#56B4E9","#009E73","#F0E442","#0072B2","#D55E00","#CC79A7","#999999","#000000")))
  if(identical(name,"tableau")) return(stretch(c("#4E79A7","#F28E2B","#E15759","#76B7B2","#59A14F","#EDC948","#B07AA1","#FF9DA7","#9C755F","#BAB0AC")))
  if(identical(name,"viridis")) return(grDevices::hcl.colors(n,"viridis"))
  sp <- strsplit(name,":",fixed=TRUE)[[1]]
  out <- tryCatch(switch(sp[1],
    met=if(requireNamespace("MetBrewer",quietly=TRUE)) as.character(MetBrewer::met.brewer(sp[2],n,type=if(n>length(MetBrewer::MetPalettes[[sp[2]]][[1]])) "continuous" else "discrete")) else NULL,
    scico=if(requireNamespace("scico",quietly=TRUE)) scico::scico(n,palette=sp[2]) else NULL,
    ggsci=if(requireNamespace("ggsci",quietly=TRUE)) stretch(switch(sp[2],npg=ggsci::pal_npg()(10),lancet=ggsci::pal_lancet()(9),nejm=ggsci::pal_nejm()(8),jco=ggsci::pal_jco()(10))) else NULL,
    NULL),error=function(e) NULL)
  out
}
us_palette_status <- function(name) {if(!grepl(":",name)) return(TRUE); p <- c(met="MetBrewer",scico="scico",ggsci="ggsci")[[sub(":.*","",name)]]; requireNamespace(p,quietly=TRUE)}

# ---- data ----
us_reductions <- function(s) {r <- names(s$object@reductions); d <- vapply(r,function(x) ncol(SeuratObject::Embeddings(s$object,x)),0)
  r2 <- r[d==2]; c(intersect("umap",r2),setdiff(r2,"umap"),if(!length(r2)) intersect(r,"umap"))}
us_data <- function(s,reduction="umap",group="seurat_clusters",gene=NULL,split=NULL) {
  obj <- s$object; xy <- SeuratObject::Embeddings(obj,reduction)[,1:2,drop=FALSE]
  g <- if(!is.null(group) && group %in% names(obj[[]])) as.character(obj[[group]][,1]) else tryCatch(as.character(cmp_group_vector(s,group)),error=function(e) as.character(obj$seurat_clusters))
  lv <- unique(g); num <- suppressWarnings(as.numeric(sub("^C","",lv))); lv <- if(!anyNA(num)) lv[order(num)] else sort(lv)
  d <- data.frame(x=xy[,1],y=xy[,2],group=factor(g,levels=lv),stringsAsFactors=FALSE)
  if(!is.null(gene) && nzchar(gene)) {fv <- fx_values(s,gene,"gene"); d$gene <- fv$values; attr(d,"gene") <- fv$label; attr(d,"gene_source") <- fv$source}
  if(!is.null(split) && !identical(split,"none") && split %in% names(obj[[]])) {v <- as.character(obj[[split]][,1]); d$split <- factor(v,levels=fx_cond_levels(s,split,unique(stats::na.omit(v))))}
  attr(d,"axes") <- paste0(toupper(sub("\\..*$","",reduction)),c("_1","_2")); d
}
us_core <- function(d,frac=.7) do.call(rbind,lapply(split(d,d$group),function(z) {if(nrow(z)<4) return(z)
  dd <- sqrt((z$x-stats::median(z$x))^2+(z$y-stats::median(z$y))^2); z[dd<=stats::quantile(dd,frac),,drop=FALSE]}))
us_centres <- function(d) {a <- stats::aggregate(cbind(x,y)~group,d,stats::median); a}
us_ps <- function(d,pt) if(!is.null(pt) && is.finite(pt) && pt>0) pt else max(.2,min(1.4,9000/nrow(d)))
us_theme_clean <- function() ggplot2::theme_classic(base_size=12)+ggplot2::theme(axis.text=ggplot2::element_blank(),axis.ticks=ggplot2::element_blank(),plot.title=ggplot2::element_text(face="bold"))
us_corner_axes <- function(d,axes) {
  if(requireNamespace("tidydr",quietly=TRUE)) return(list(tidydr::theme_dr(),ggplot2::theme(panel.grid=ggplot2::element_blank()),ggplot2::labs(x=axes[1],y=axes[2])))
  rx <- range(d$x); ry <- range(d$y); L <- .18
  a <- grid::arrow(length=grid::unit(.12,"inches"),type="closed")
  list(ggplot2::annotate("segment",x=rx[1],y=ry[1],xend=rx[1]+L*diff(rx),yend=ry[1],arrow=a),ggplot2::annotate("segment",x=rx[1],y=ry[1],xend=rx[1],yend=ry[1]+L*diff(ry),arrow=a),
    ggplot2::annotate("text",x=rx[1]+L*diff(rx)/2,y=ry[1]-.04*diff(ry),label=axes[1],size=3.2),ggplot2::annotate("text",x=rx[1]-.04*diff(rx),y=ry[1]+L*diff(ry)/2,label=axes[2],angle=90,size=3.2),
    ggplot2::theme_void())
}
us_scale <- function(pal,aes=c("colour","fill")) {if(is.null(pal)) return(NULL); lapply(aes,function(a) ggplot2::scale_discrete_manual(aesthetics=a,values=pal))}

# ---- the plot ----
# style: key of us_styles; group: grouping for colours; gene: for gene styles; split: condition column (facets);
# palette: us_palettes value; core: fraction of each group's cells used for outlines.
us_plot <- function(s,style="default",reduction="umap",group="seurat_clusters",gene=NULL,split="none",palette="default",labels=TRUE,pt=NULL,core=.7) {
  need(s,"clustered"); st <- us_styles[[style]] %||% stop("Unknown style.")
  status <- us_status(style); if(identical(status,"missing")) stop(us_missing_msg(style))
  if(identical(st$kind,"gene") && (is.null(gene) || !nzchar(gene))) stop("Choose a gene for this style.")
  if(identical(st$kind,"split") && (is.null(split) || identical(split,"none") || !split %in% names(s$object[[]]))) stop("Choose a condition in 'Split by' for this style.")
  d <- us_data(s,reduction,group,if(identical(st$kind,"gene")) gene else NULL,split); axes <- attr(d,"axes"); n <- nlevels(d$group)
  pal <- us_palette(palette,n); if(!is.null(pal)) names(pal) <- levels(d$group); ps <- us_ps(d,pt); has_split <- "split" %in% names(d)
  facet <- if(has_split && !identical(st$kind,"split")) ggplot2::facet_wrap(~split) else NULL
  note <- NULL; obj <- s$object
  gcol <- if(group %in% names(obj[[]])) group else "group"; scol <- if(has_split) split else NULL
  seurat_group <- function() {o <- obj; o[[gcol]] <- d$group; if(has_split) o[[scol]] <- d$split; o}
  p <- switch(style,
    default={o <- seurat_group(); Seurat::DimPlot(o,reduction=reduction,group.by=gcol,split.by=if(has_split) scol else NULL,label=labels,repel=TRUE,pt.size=ps,cols=if(!is.null(pal)) unname(pal) else NULL)+
      ggplot2::labs(title=NULL)},
    scpubr={o <- seurat_group(); Seurat::Idents(o) <- gcol
      long <- max(nchar(levels(d$group)))>22
      SCpubr::do_DimPlot(o,reduction=reduction,group.by=gcol,split.by=if(has_split) scol else NULL,label=labels && !has_split,repel=TRUE,colors.use=pal,pt.size=ps,
        legend.position=if(long) "right" else "bottom",legend.ncol=if(long) 1 else NULL)},
    scpubr_feature={o <- obj; SCpubr::do_FeaturePlot(o,features=attr(d,"gene"),reduction=reduction,split.by=if(has_split) split else NULL,pt.size=ps)},
    ditto={o <- seurat_group(); dittoSeq::dittoDimPlot(o,gcol,reduction.use=reduction,split.by=if(has_split) scol else NULL,do.label=labels,labels.highlight=TRUE,
      color.panel=if(!is.null(pal)) unname(pal) else dittoSeq::dittoColors(),size=ps,main=NULL,legend.title=group)},
    sccustom={o <- seurat_group(); scCustomize::DimPlot_scCustom(o,reduction=reduction,group.by=gcol,split.by=if(has_split) scol else NULL,label=labels,colors_use=pal,pt.size=ps)},
    scp={o <- seurat_group(); SCP::CellDimPlot(o,group.by=gcol,reduction=reduction,split.by=if(has_split) scol else NULL,label=labels,label_insitu=TRUE,
      add_mark=TRUE,mark_type="hull",palcolor=if(!is.null(pal)) list(unname(pal)) else NULL,pt.size=ps)},
    clean={lv <- levels(d$group); id <- sub("^(\\S+?)( \u00b7 | ).*$","\\1",lv)
      if(anyDuplicated(id) || any(nchar(id)>4)) id <- as.character(seq_along(lv))
      short <- all(id==lv); cen <- us_centres(d); cen$id <- id[match(as.character(cen$group),lv)]
      keytxt <- if(short) lv else vapply(seq_along(lv),function(i) {rest <- lv[i]
        for(sep in c(" \u00b7 "," ")) if(startsWith(lv[i],paste0(id[i],sep))) {rest <- substring(lv[i],nchar(id[i])+nchar(sep)+1); break}
        paste(strwrap(paste0(id[i],"  ",rest),42,exdent=4),collapse="\n")},"")
      q <- ggplot2::ggplot(d,ggplot2::aes(x,y))+  # soft grey silhouette of the whole map behind the cells
        ggplot2::geom_point(colour="#C9D2D9",size=ps*5+2.4,stroke=0)+ggplot2::geom_point(colour="#F3F5F7",size=ps*5+1.4,stroke=0)+
        ggplot2::geom_point(ggplot2::aes(colour=group),size=ps*1.5,alpha=.92,stroke=0)
      if(labels) q <- q+ggplot2::geom_point(data=cen,ggplot2::aes(x,y,colour=group),shape=21,fill="white",size=8.5,stroke=1.6,show.legend=FALSE)+
        ggplot2::geom_text(data=cen,ggplot2::aes(x,y,label=id),colour="#1F2A33",fontface="bold",size=3.6)
      cols <- pal %||% stats::setNames(pp_palette(length(lv)),lv)
      q+ggplot2::scale_colour_manual(values=cols,breaks=lv,labels=keytxt,name=NULL)+us_corner_axes(d,axes)+ggplot2::coord_equal()+
        ggplot2::guides(colour=ggplot2::guide_legend(override.aes=list(size=4),ncol=1,byrow=TRUE))+
        ggplot2::theme(legend.position=if(short && labels) "none" else "right",legend.text=ggplot2::element_text(size=10,lineheight=.95),
          legend.key.spacing.y=grid::unit(3,"pt"),plot.title=ggplot2::element_text(face="bold"))},
    hull_corner={cd <- us_core(d,core); q <- ggplot2::ggplot(d,ggplot2::aes(x,y))
      q <- if(us_has("ggunchull")) q+ggunchull::stat_unchull(data=cd,ggplot2::aes(fill=group,colour=group),alpha=.1,linewidth=.7,delta=.6,th=.6,show.legend=FALSE)
        else {note <- "outlines drawn with ggforce (ggunchull not installed)"; q+ggforce::geom_mark_hull(data=cd,ggplot2::aes(fill=group,colour=group),alpha=.1,concavity=3,expand=grid::unit(1.5,"mm"),show.legend=FALSE)}
      q <- q+ggplot2::geom_point(ggplot2::aes(colour=group),size=ps,stroke=0)
      if(labels) q <- q+ggplot2::geom_label(data=us_centres(d),ggplot2::aes(label=group,colour=group),fill="white",label.size=.3,size=3.3,fontface="bold",show.legend=FALSE)
      q+us_corner_axes(d,axes)+ggplot2::theme(legend.position=if(labels) "none" else "right")+ggplot2::guides(colour=ggplot2::guide_legend(override.aes=list(size=3)))},
    mark_hull={cd <- us_core(d,core); ggplot2::ggplot(d,ggplot2::aes(x,y,colour=group))+
      ggforce::geom_mark_hull(data=cd,ggplot2::aes(fill=group,label=if(labels) group else NULL),concavity=3,expand=grid::unit(2,"mm"),alpha=.08,label.fontsize=8,con.colour="grey40",show.legend=FALSE)+
      ggplot2::geom_point(size=ps,stroke=0)+ggplot2::coord_equal()+ggplot2::theme_void()+ggplot2::guides(colour=ggplot2::guide_legend(override.aes=list(size=3)))},
    glow={ggplot2::ggplot(d,ggplot2::aes(x,y,colour=group))+ggshadow::geom_glowpoint(size=ps,shadowsize=max(.15,ps*.35),shadowalpha=.05)+ggplot2::coord_equal()+ggplot2::theme_void()+
      ggplot2::theme(plot.background=ggplot2::element_rect(fill="#0B0F1A",colour=NA),legend.text=ggplot2::element_text(colour="grey85"),legend.title=ggplot2::element_blank(),
        strip.text=ggplot2::element_text(colour="grey85"),plot.title=ggplot2::element_text(colour="white",face="bold"),plot.subtitle=ggplot2::element_text(colour="grey75"),
        plot.caption=ggplot2::element_text(colour="grey65"))+ggplot2::guides(colour=ggplot2::guide_legend(override.aes=list(size=3)))},
    density={g <- attr(d,"gene")
      if(us_has("Nebulosa")) Nebulosa::plot_density(obj,features=g,reduction=reduction,size=ps)
      else {note <- "Nebulosa's method (expression-weighted kernel density, ks::kde); Nebulosa not installed"
        xy <- as.matrix(d[,c("x","y")]); w <- d$gene; if(sum(w)<=0) stop(g," is not expressed.")
        d$dens <- ks::kde(xy,w=w/sum(w)*length(w),eval.points=xy)$estimate
        ggplot2::ggplot(d[order(d$dens),],ggplot2::aes(x,y,colour=dens))+ggplot2::geom_point(size=ps,stroke=0)+ggplot2::scale_colour_viridis_c(option="inferno",name="Density")+
          ggplot2::coord_equal()+us_theme_clean()+ggplot2::labs(x=axes[1],y=axes[2])}},
    pointdensity={ggplot2::ggplot(d,ggplot2::aes(x,y))+ggpointdensity::geom_pointdensity(size=ps,adjust=.6)+ggplot2::scale_colour_viridis_c(option="mako",name="Neighbours")+
      ggplot2::coord_equal()+us_theme_clean()+ggplot2::labs(x=axes[1],y=axes[2])},
    hdr={cols <- us_palette(if(identical(palette,"default")) "okabe" else palette,nlevels(d$split)); names(cols) <- levels(d$split)
      ggplot2::ggplot(d,ggplot2::aes(x,y))+ggplot2::geom_point(colour="grey85",size=ps*.7,stroke=0)+
        ggdensity::geom_hdr_lines(ggplot2::aes(colour=split),probs=c(.95,.8,.5,.25),linewidth=.55)+ggplot2::facet_wrap(~split)+ggplot2::scale_colour_manual(values=cols)+
        ggplot2::coord_equal()+us_theme_clean()+ggplot2::theme(legend.position="none")+ggplot2::labs(x=axes[1],y=axes[2],subtitle="Contours hold 25 / 50 / 80 / 95% of each condition's cells")},
    hex={g <- attr(d,"gene")
      if(us_has("schex")) {o <- obj; red <- reduction; h <- schex::make_hexbin(o,nbins=40,dimension_reduction=red); schex::plot_hexbin_feature(h,feature=g,type="data",action="mean",xlab=axes[1],ylab=axes[2],title=g)}
      else {note <- "hexagon bins drawn with ggplot2 (schex not installed)"
        ggplot2::ggplot(d,ggplot2::aes(x,y,z=gene))+ggplot2::stat_summary_hex(fun=mean,bins=35)+ggplot2::scale_fill_viridis_c(option="viridis",name=paste("Mean",g))+
          ggplot2::coord_equal()+us_theme_clean()+ggplot2::labs(x=axes[1],y=axes[2])}})
  if(inherits(p,"ggplot")) {
    if(!is.null(pal) && style %in% c("hull_corner","mark_hull","glow")) p <- p+us_scale(pal)
    if(!is.null(facet) && style %in% c("clean","hull_corner","mark_hull","glow","pointdensity","density","hex") && !(style=="density" && us_has("Nebulosa")) && !(style=="hex" && us_has("schex"))) p <- p+facet
    lab <- if(!is.null(note)) sub(" \\([^)]*\\)$","",st$label) else st$label
    if(!identical(style,"clean")) p <- p+ggplot2::labs(colour=if(style %in% c("hull_corner","mark_hull","glow")) group else ggplot2::waiver())
    ttl <- if(identical(style,"clean")) NULL else paste0(lab,if(identical(st$kind,"gene")) paste0(" \u00b7 ",attr(d,"gene")) else if(!identical(st$kind,"none")) paste0(" \u00b7 ",group) else "")
    p <- p+ggplot2::labs(title=ttl,caption=note)
  }
  p <- tryCatch(fp_add(p,fp_caption(s,group=if(st$kind %in% c("gene")) NULL else group,reduction=reduction,split=split,
    gene=if(identical(st$kind,"gene")) gene else NULL)),error=function(e) p)
  attr(p,"us_note") <- note; p
}
us_size <- function(s,style,split="none",group=NULL) {w <- 7.5; h <- 6.5
  sp <- !is.null(split) && !identical(split,"none") && split %in% names(s$object[[]]); if(sp) {k <- length(unique(stats::na.omit(s$object[[split]][,1]))); w <- min(22,1.5+5*k); h <- 5.8}
  if(!is.null(group) && group %in% names(s$object[[]])) {L <- max(nchar(unique(as.character(s$object[[group]][,1]))),0)
    if(L>22) w <- w+min(6,1+L*.075)}   # room for a long legend on the right
  c(width=w,height=h)}

# ---- UI ----
us_panel <- function() panel("UMAP styles",
  div(class="inline-inputs",uiOutput("us_style_ui"),uiOutput("us_red_ui"),uiOutput("us_group_ui")),
  div(class="inline-inputs",uiOutput("us_gene_ui"),uiOutput("us_split_ui"),selectInput("us_palette","Palette",us_palettes,width="220px")),
  div(class="inline-inputs",checkboxInput("us_labels","Labels",TRUE),numericInput("us_pt","Point size (0 = auto)",0,0,5,step=.1,width="150px"),
    sliderInput("us_core","Outline core (% of each group's cells)",min=40,max=100,value=70,step=5,width="260px"),action("us_draw","Draw")),
  uiOutput("us_note"),fig_output("us_plot",height=560),
  subtitle=paste("Alternative renderings of the embedding. Styles marked 'built-in equivalent' use the same method drawn with ggplot2 because the named package is not installed;",
    "styles marked 'not installed' show the install command. Outlines use the central part of each group (slider) so stray cells do not stretch them. Use Download figure for PNG / PDF / SVG."))

us_server <- function(input,output,session,s) {
  ok <- reactive(at_least(s(),"clustered"))
  output$us_style_ui <- renderUI(selectInput("us_style","Style",us_choices(),selected=isolate(input$us_style) %||% "clean",width="360px"))
  output$us_red_ui <- renderUI({req(ok()); r <- us_reductions(s()); selectInput("us_red","Embedding",r,selected=if(isolate(input$us_red) %||% "" %in% r) isolate(input$us_red) else r[1],width="160px")})
  output$us_group_ui <- renderUI({req(ok()); m <- s()$object[[]]
    extra <- names(m)[vapply(m,function(v) !is.numeric(v) && {u <- length(unique(stats::na.omit(v))); u>=2 && u<=80},TRUE)]
    ch <- c(cmp_group_choices(s()),stats::setNames(setdiff(extra,c("seurat_clusters")),setdiff(extra,"seurat_clusters")))
    selectInput("us_group","Colour by",ch[!duplicated(ch)],selected=isolate(input$us_group) %||% cc_default_group(s()),width="240px")})
  output$us_gene_ui <- renderUI({req(ok()); selectizeInput("us_gene","Gene (gene styles)",choices=NULL,width="200px",options=list(placeholder="e.g. Gzmb"))})
  us_key <- reactive({req(ok()); paste(nrow(s()$object[[expr_assay(s())]]),ncol(s()$object))})
  observeEvent(us_key(),{updateSelectizeInput(session,"us_gene",choices=rownames(s()$object[[expr_assay(s())]]),selected=isolate(input$us_gene),server=TRUE)})
  output$us_split_ui <- renderUI({req(ok()); ch <- fx_condition_choices(s()); selectInput("us_split","Split by",c("None"="none",stats::setNames(ch,ch)),selected=isolate(input$us_split) %||% "none",width="180px")})
  args <- eventReactive(input$us_draw,{req(ok()); list(style=input$us_style %||% "scpubr",red=input$us_red %||% "umap",group=input$us_group %||% "seurat_clusters",gene=input$us_gene,
    split=input$us_split %||% "none",palette=input$us_palette %||% "default",labels=isTRUE(input$us_labels),pt=if((input$us_pt %||% 0)>0) input$us_pt else NULL,core=(input$us_core %||% 70)/100)})
  output$us_note <- renderUI({st <- input$us_style; req(st); x <- us_status(st)
    msgs <- c(if(identical(x,"missing")) us_missing_msg(st) else if(identical(x,"fallback")) paste0("The named package is not installed; the same method is drawn with ",us_styles[[st]]$fallback,". ",us_missing_msg(st)),
      if(!us_palette_status(input$us_palette %||% "default")) "This palette's package is not installed; the style's default colours are used.")
    if(length(msgs)) div(class="empty-note",paste(msgs,collapse=" "))})
  output$us_plot <- fig_render("us_plot",{a <- args(); tryCatch(us_plot(s(),a$style,a$red,a$group,a$gene,a$split,a$palette,a$labels,a$pt,a$core),
      error=function(e) validate(shiny::need(FALSE,conditionMessage(e))))},bg="white",size=function() {a <- args(); us_size(s(),a$style,a$split,a$group)})
}

# ---- Gene expression on the embedding: several genes (or numeric metadata such as UCell scores) in one figure ----
ug_styles <- c("Plain (expressing cells on top)"="plain","SCpubr feature plot"="scpubr","Expression density (Nebulosa)"="density","Hexagon bins (mean)"="hex")
ug_palettes <- c("Grey to teal (app)"="app","viridis"="viridis","rocket"="magma","inferno"="inferno","mako"="mako","Grey to red"="greyred",
  "scico: lajolla"="scico:lajolla","scico: batlow"="scico:batlow")
ug_cols <- function(p) {
  if(identical(p,"greyred")) return(c("#E4E7EA","#F4B59A","#D6604D","#8C1D18"))
  if(p %in% c("viridis","magma","inferno","mako")) return(grDevices::hcl.colors(9,switch(p,viridis="viridis",magma="Rocket",inferno="Inferno",mako="Mako"),rev=TRUE))  # light = low
  if(startsWith(p,"scico:") && requireNamespace("scico",quietly=TRUE)) return(scico::scico(9,palette=sub("scico:","",p),direction=if(grepl("lajolla",p)) -1 else 1))
  c("#E4E7EA","#9CC9CF","#2A8A94","#0B3C49")
}
ug_choices <- function(s) {m <- s$object[[]]; num <- names(m)[vapply(m,is.numeric,TRUE)]
  num <- setdiff(num,c("nCount_RNA","nFeature_RNA")); c(rownames(s$object[[expr_assay(s)]]),num)}
ug_value <- function(s,f) {
  if(f %in% rownames(s$object[[expr_assay(s)]])) {fv <- fx_values(s,f,"gene"); return(list(v=as.numeric(fv$values),label=fv$label,gene=TRUE))}
  if(f %in% names(s$object[[]]) && is.numeric(s$object[[f]][,1])) return(list(v=as.numeric(s$object[[f]][,1]),label=f,gene=FALSE))
  stop("'",f,"' is not a gene or a numeric metadata column.")
}
# features: genes and/or numeric metadata columns; scale: "gene" (one scale per feature) or "shared"
us_gene_plot <- function(s,features,style="plain",reduction="umap",split="none",palette="app",scale="gene",ncol=NULL,pt=NULL) {
  need(s,"clustered"); features <- unique(features[nzchar(features)])
  if(!length(features)) stop("Choose at least one gene."); if(length(features)>12) stop("Choose up to 12 genes.")
  if(identical(style,"scpubr") && !us_has("SCpubr")) stop(us_missing_msg("scpubr"))
  xy <- SeuratObject::Embeddings(s$object,reduction)[,1:2,drop=FALSE]; axes <- paste0(toupper(sub("\\..*$","",reduction)),c("_1","_2"))
  sp <- if(!is.null(split) && !identical(split,"none") && split %in% names(s$object[[]])) {v <- as.character(s$object[[split]][,1]); factor(v,levels=fx_cond_levels(s,split,unique(stats::na.omit(v))))} else NULL
  vals <- lapply(features,function(f) ug_value(s,f)); names(vals) <- features
  shared <- identical(scale,"shared"); lim_all <- c(0,max(1e-6,unlist(lapply(vals,function(z) max(z$v,na.rm=TRUE)))))
  cols <- ug_cols(palette); n <- nrow(xy); ps <- if(!is.null(pt) && is.finite(pt) && pt>0) pt else if(n>20000) .3 else if(n>5000) .55 else .9
  note <- NULL
  th <- ggplot2::theme_void(base_size=11)+ggplot2::theme(aspect.ratio=1,plot.title=ggplot2::element_text(face="bold.italic",hjust=.5,size=12),
    legend.key.width=grid::unit(5,"pt"),legend.key.height=grid::unit(14,"pt"),panel.border=ggplot2::element_rect(colour="#D5DCE0",fill=NA,linewidth=.4),
    strip.text=ggplot2::element_text(face="bold",margin=ggplot2::margin(2,0,2,0)))
  one <- function(f) {
    z <- vals[[f]]; d <- data.frame(x=xy[,1],y=xy[,2],v=z$v); if(!is.null(sp)) d$grp <- sp
    lim <- if(shared) lim_all else c(min(0,min(d$v,na.rm=TRUE)),max(1e-6,max(d$v,na.rm=TRUE)))
    title <- z$label; fac <- if(!is.null(sp)) ggplot2::facet_wrap(~grp,nrow=1) else NULL
    if(identical(style,"scpubr")) {
      p <- SCpubr::do_FeaturePlot(s$object,features=f,reduction=reduction,split.by=if(!is.null(sp)) split else NULL,pt.size=ps,plot.title=title,
        scale.limits=if(shared) lim_all else NULL)
      return(p)
    }
    if(identical(style,"density")) {
      if(!z$gene) stop("Expression density needs a gene ('",f,"' is a metadata column).")
      if(sum(d$v,na.rm=TRUE)<=0) stop(title," is not expressed in these cells.")
      dens <- function(dd) {w <- pmax(dd$v,0); if(sum(w)<=0) return(rep(0,nrow(dd)))
        ks::kde(as.matrix(dd[,c("x","y")]),w=w/sum(w)*length(w),eval.points=as.matrix(dd[,c("x","y")]))$estimate}
      if(!us_has("ks")) stop(us_missing_msg("density"))
      d$dens <- if(is.null(sp)) dens(d) else stats::ave(seq_len(nrow(d)),d$grp,FUN=function(i) dens(d[i,]))
      note <<- "Density = expression-weighted kernel density, per panel."
      d <- d[order(d$dens),]
      return(ggplot2::ggplot(d,ggplot2::aes(x,y,colour=dens))+ggplot2::geom_point(size=ps,stroke=0)+fac+
        ggplot2::scale_colour_gradientn(colours=cols,name=NULL)+ggplot2::labs(title=title)+th)
    }
    if(identical(style,"hex")) {
      return(ggplot2::ggplot(d,ggplot2::aes(x,y,z=v))+ggplot2::stat_summary_hex(fun=mean,bins=30)+fac+
        ggplot2::scale_fill_gradientn(colours=cols,limits=lim,name=NULL)+ggplot2::labs(title=title)+th)
    }
    d <- d[order(d$v),]
    ggplot2::ggplot(d,ggplot2::aes(x,y,colour=v))+ggplot2::geom_point(size=ps,stroke=0)+fac+
      ggplot2::scale_colour_gradientn(colours=cols,limits=lim,name=NULL)+ggplot2::labs(title=title)+th
  }
  ps_list <- lapply(features,one)
  nc <- if(!is.null(sp)) 1 else ncol %||% min(4,length(features)); if(!is.null(sp) && !is.null(ncol)) nc <- 1
  p <- patchwork::wrap_plots(ps_list,ncol=nc)
  cap <- c(note,if(shared) "One colour scale for all genes." else "One colour scale per gene.")
  p <- p+patchwork::plot_annotation(caption=paste(cap,collapse=" "),theme=ggplot2::theme(plot.caption=ggplot2::element_text(colour="#5B6770",size=9)))
  attr(p,"ug_layout") <- c(n=length(features),ncol=nc,k=if(is.null(sp)) 1 else nlevels(droplevels(sp))); p
}
us_gene_size <- function(n,ncol=NULL,k=1) {
  if(k>1) return(c(width=min(24,3.3*k+0.9),height=3.3*n+0.5))
  nc <- ncol %||% min(4,n); c(width=3.5*nc+0.9,height=3.4*ceiling(n/nc)+0.5)
}

ug_panel <- function() panel("Gene expression on the embedding",
  selectizeInput("ug_genes","Genes or numeric metadata such as UCell scores (up to 12)",choices=NULL,multiple=TRUE,width="100%",
    options=list(maxItems=12,plugins=list("remove_button"),placeholder="Type gene symbols, e.g. Tcf7, Gzmb, Havcr2")),
  div(class="inline-inputs",selectInput("ug_style","Style",ug_styles,width="250px"),uiOutput("ug_red_ui"),uiOutput("ug_split_ui"),
    selectInput("ug_palette","Colours",ug_palettes,width="190px")),
  div(class="inline-inputs",radioButtons("ug_scale","Colour scale",c("Per gene"="gene","Shared by all genes"="shared"),inline=TRUE),
    numericInput("ug_ncol","Columns (0 = auto)",0,0,6,width="130px"),numericInput("ug_pt","Point size (0 = auto)",0,0,5,step=.1,width="140px"),action("ug_draw","Draw")),
  uiOutput("ug_note"),uiOutput("ug_plot_ui"),
  subtitle=paste("One square panel per gene in a single figure. With Split by, each gene is a row and each condition a column, on the same colour scale",
    "so KO and WT can be compared directly. Expression is log-normalized RNA (or the assay chosen for expression)."))

ug_server <- function(input,output,session,s) {
  ok <- reactive(at_least(s(),"clustered"))
  # refresh the choices only when the gene list or the numeric metadata changes (not on every state change, which would reset the box)
  ug_key <- reactive({req(ok()); o <- s()$object; paste(nrow(o[[expr_assay(s())]]),ncol(o),paste(names(o[[]])[vapply(o[[]],is.numeric,TRUE)],collapse=","))})
  observeEvent(ug_key(),{updateSelectizeInput(session,"ug_genes",choices=ug_choices(s()),selected=isolate(input$ug_genes),server=TRUE)})
  output$ug_red_ui <- renderUI({req(ok()); r <- us_reductions(s()); selectInput("ug_red","Embedding",r,selected=r[1],width="150px")})
  output$ug_split_ui <- renderUI({req(ok()); ch <- fx_condition_choices(s()); selectInput("ug_split","Split by",c("None"="none",stats::setNames(ch,ch)),width="170px")})
  output$ug_note <- renderUI({st <- input$ug_style; req(st)
    m <- if(identical(st,"scpubr") && !us_has("SCpubr")) us_missing_msg("scpubr") else if(identical(st,"density") && !us_has("Nebulosa")) "Nebulosa is not installed; the same method (expression-weighted density) is drawn with ks." else NULL
    if(!is.null(m)) div(class="empty-note",m)})
  args <- eventReactive(input$ug_draw,{req(ok()); if(!length(input$ug_genes)) {showNotification("Choose at least one gene.",type="warning"); req(FALSE)}
    list(f=input$ug_genes,style=input$ug_style,red=input$ug_red %||% "umap",split=input$ug_split %||% "none",pal=input$ug_palette,scale=input$ug_scale,
      ncol=if((input$ug_ncol %||% 0)>0) input$ug_ncol else NULL,pt=if((input$ug_pt %||% 0)>0) input$ug_pt else NULL)})
  dims <- reactive({a <- args(); k <- if(!identical(a$split,"none")) length(unique(stats::na.omit(s()$object[[a$split]][,1]))) else 1
    us_gene_size(length(a$f),if(k>1) NULL else a$ncol,k)})
  output$ug_plot_ui <- renderUI({d <- dims(); fig_output("ug_plot",height=paste0(round(95*d[["height"]]),"px"))})
  output$ug_plot <- fig_render("ug_plot",{a <- args(); tryCatch(us_gene_plot(s(),a$f,a$style,a$red,a$split,a$pal,a$scale,a$ncol,a$pt),
      error=function(e) validate(shiny::need(FALSE,conditionMessage(e))))},bg="white",size=function() dims())
}
