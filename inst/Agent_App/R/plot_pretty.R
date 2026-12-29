# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Shared "pretty" plot pieces: a calm categorical palette, a clean theme, and box / violin layers that show the cells as dots.
# Dots use ggbeeswarm's quasirandom layout when installed (jitter otherwise) and are sub-sampled per group so large data stay fast.

pp_palette <- function(n) {
  base <- c("#3B7EA1","#E07B39","#5AA469","#C2504F","#8B6BB1","#C9A227","#4DB6AC","#D47FA6","#7F8C8D","#2E4A62","#A3C46B","#B0846A")
  if(n <= length(base)) base[seq_len(n)] else grDevices::colorRampPalette(base)(n)
}
pp_theme <- function(base_size=12) ggplot2::theme_minimal(base_size=base_size)+ggplot2::theme(
  panel.grid.major.x=ggplot2::element_blank(),panel.grid.minor=ggplot2::element_blank(),panel.grid.major.y=ggplot2::element_line(colour="#E9EDF0",linewidth=.4),
  axis.line.x=ggplot2::element_line(colour="#9AA5AE",linewidth=.4),axis.ticks.x=ggplot2::element_line(colour="#9AA5AE",linewidth=.4),
  axis.text=ggplot2::element_text(colour="#2F3B45"),axis.title=ggplot2::element_text(colour="#2F3B45"),
  strip.text=ggplot2::element_text(face="bold",hjust=0,colour="#1F2A33",size=base_size*.92),strip.background=ggplot2::element_blank(),
  panel.spacing=grid::unit(10,"pt"),plot.title=ggplot2::element_text(face="bold"),plot.subtitle=ggplot2::element_text(colour="#5B6770",size=base_size*.8),
  legend.position="none")

# Rows to draw as dots: at most `max_pts` per group (and per split level), evenly spaced.
pp_subsample <- function(d,by,max_pts=300) {
  key <- interaction(d[by],drop=TRUE)  # even thinning, no random numbers, so the global RNG is untouched
  keep <- unlist(lapply(split(seq_len(nrow(d)),key),function(i) if(length(i)>max_pts) i[unique(round(seq(1,length(i),length.out=max_pts)))] else i))
  d[keep,,drop=FALSE]
}
pp_dots <- function(d,mapping,size=.55,alpha=.45,width=.32,dodge=NULL) {
  if(requireNamespace("ggbeeswarm",quietly=TRUE)) {
    if(is.null(dodge)) ggbeeswarm::geom_quasirandom(data=d,mapping=mapping,size=size,alpha=alpha,width=width,stroke=0,varwidth=FALSE)
    else ggbeeswarm::geom_quasirandom(data=d,mapping=mapping,size=size,alpha=alpha,width=width/2,stroke=0,dodge.width=dodge)
  } else {
    pos <- if(is.null(dodge)) ggplot2::position_jitter(width=width*.6,height=0,seed=1) else ggplot2::position_jitterdodge(jitter.width=width*.5,dodge.width=dodge,seed=1)
    ggplot2::geom_point(data=d,mapping=mapping,size=size,alpha=alpha,stroke=0,position=pos)
  }
}

# Box plot with the cells as dots. d: data.frame with columns x (factor), y (numeric) and optional fill (factor, for a split).
pp_box <- function(d,max_pts=300,box_width=.5,pal=NULL,name=NULL,facet=NULL) {
  has_split <- "fill" %in% names(d)
  if(!has_split) {
    pd <- pp_subsample(d,c("x",facet),max_pts)
    ggplot2::ggplot(d,ggplot2::aes(x,y))+pp_dots(pd,ggplot2::aes(x,y,colour=x),size=.6,alpha=.4)+
      ggplot2::geom_boxplot(ggplot2::aes(colour=x),fill="white",alpha=.55,width=box_width,outlier.shape=NA,linewidth=.6,fatten=1.6)+
      ggplot2::scale_colour_manual(values=pal %||% pp_palette(nlevels(factor(d$x))))
  } else {
    pd <- pp_subsample(d,c("x","fill",facet),max_pts); dg <- .78
    ggplot2::ggplot(d,ggplot2::aes(x,y,colour=fill))+pp_dots(pd,ggplot2::aes(x,y,colour=fill),size=.55,alpha=.4,dodge=dg)+
      ggplot2::geom_boxplot(fill="white",alpha=.55,width=box_width*.8,outlier.shape=NA,linewidth=.55,fatten=1.6,position=ggplot2::position_dodge(dg))+
      ggplot2::scale_fill_manual(values=pal %||% pp_palette(nlevels(factor(d$fill))),name=name %||% ggplot2::waiver(),guide="none")+
      ggplot2::scale_colour_manual(values=pal %||% pp_palette(nlevels(factor(d$fill))),name=name %||% ggplot2::waiver())
  }
}

# Violin with the cells as dots and a slim box. Same input as pp_box. Zero-heavy genes stay readable: violins are scaled to equal width.
pp_violin <- function(d,max_pts=250,show_box=TRUE,pal=NULL,name=NULL,facet=NULL,labels=NULL,dot_size=.9) {
  has_split <- "fill" %in% names(d)
  if(!has_split) {
    pal <- pal %||% pp_palette(nlevels(factor(d$x))); pd <- pp_subsample(d,c("x",facet),max_pts)
    p <- ggplot2::ggplot(d,ggplot2::aes(x,y))+
      ggplot2::geom_violin(ggplot2::aes(fill=x,colour=x),scale="width",trim=TRUE,alpha=.22,linewidth=.45,width=.85)+
      pp_dots(pd,ggplot2::aes(x,y,colour=x),size=dot_size,alpha=.55,width=.32)
    if(show_box) p <- p+ggplot2::geom_boxplot(width=.1,outlier.shape=NA,fill="white",colour="#2F3B45",linewidth=.4,fatten=2)
    p+ggplot2::scale_fill_manual(values=pal,guide="none")+ggplot2::scale_colour_manual(values=pal,labels=labels %||% ggplot2::waiver(),name=name %||% ggplot2::waiver())
  } else {
    pal <- pal %||% pp_palette(nlevels(factor(d$fill))); pd <- pp_subsample(d,c("x","fill",facet),max_pts); dg <- .85
    p <- ggplot2::ggplot(d,ggplot2::aes(x,y,fill=fill,colour=fill))+
      ggplot2::geom_violin(scale="width",trim=TRUE,alpha=.22,linewidth=.45,width=.8,position=ggplot2::position_dodge(dg))+
      pp_dots(pd,ggplot2::aes(x,y,colour=fill),size=dot_size*.85,alpha=.55,width=.3,dodge=dg)
    if(show_box) p <- p+ggplot2::geom_boxplot(ggplot2::aes(group=interaction(x,fill)),width=.08,outlier.shape=NA,fill="white",colour="#2F3B45",linewidth=.35,fatten=2,
      position=ggplot2::position_dodge(dg),show.legend=FALSE)
    p+ggplot2::scale_fill_manual(values=pal,name=name %||% ggplot2::waiver())+ggplot2::scale_colour_manual(values=pal,name=name %||% ggplot2::waiver())
  }
}
