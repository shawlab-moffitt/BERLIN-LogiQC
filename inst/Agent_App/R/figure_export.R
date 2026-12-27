# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Figure export: every figure gets a "Download figure" button that opens one dialog
# (format PNG / PDF / SVG / TIFF, width, height, units, resolution). The figure is redrawn
# from the same code as the on-screen plot, so the file matches what is shown.

# Static files are linked with a content stamp (styles.css?v=<md5>) so browsers fetch the new copy after an update
# instead of a cached old one.
www_versioned <- function(f) {p <- file.path(Sys.getenv("BERLIN_APP_DIR",getwd()),"www",f)
  v <- tryCatch(substr(unname(tools::md5sum(p)),1,10),error=function(e) NA_character_); if(is.na(v)) f else paste0(f,"?v=",v)}

# ---- Download file names: BERLIN_LogiQC_<content keywords>_<dataset>_<YYYYMMDD_HHMM>.<ext>, letters/digits/underscores only ----
dl_safe <- function(x) {x <- paste(as.character(x),collapse="_")
  x <- enc2utf8(x); g <- intToUtf8(c(0x3b1,0x3b2,0x3b3,0x3b4,0x3ba,0x3bb,0xb5,0x3bc),multiple=TRUE)
  for(i in seq_along(g)) x <- gsub(g[i],c("a","b","g","d","k","l","u","u")[i],x,fixed=TRUE)
  x <- gsub("+","pos",x,fixed=TRUE); x <- iconv(x,"UTF-8","ASCII//TRANSLIT",sub=""); x <- gsub("[^A-Za-z0-9]+","_",x); gsub("^_+|_+$","",x)}
dl_dataset <- function() {dom <- shiny::getDefaultReactiveDomain(); ds <- if(!is.null(dom)) dom$userData$dl_dataset else NULL
  if(is.null(ds) || !nzchar(ds)) return(NULL); substr(dl_safe(tools::file_path_sans_ext(basename(ds))),1,40)}
dl_name <- function(...,ext,dataset=TRUE,when=Sys.time()) {
  parts <- vapply(list(...),function(p) dl_safe(p),""); parts <- parts[nzchar(parts)]
  core <- paste(c("BERLIN_LogiQC",parts,if(dataset) dl_dataset()),collapse="_"); core <- gsub("_+","_",substr(core,1,140))
  paste0(core,"_",format(when,"%Y%m%d_%H%M"),".",gsub("[^A-Za-z0-9]","",ext))
}
# Readable keywords for a figure id (e.g. cc_circle -> CellChat_circle).
fig_keywords <- function(id) {map <- c(rep_flow="analysis_flowchart",cc_="CellChat_",gsea_="GSEA_",harm_="harmonized_annotation_",ann_="annotation_",qc_="QC_",
    us_plot="UMAP_style",ug_plot="genes_on_embedding",imp_qc_violin="quick_QC_by_annotation",imp_qc_umap="quick_QC_flagged_UMAP",traj_umap="trajectory_UMAP",traj_trend="pseudotime_trends",traj_heat="pseudotime_heatmap",traj_density="pseudotime_by_condition",fx_plot="feature_plot",cmp_bf_genes="lead_gene_dot_plot",cmp_bf_evidence="biological_themes_evidence",cmp_="condition_comparison_",be_dot="expression_dot_heatmap",expr_="expression_",cl_="clustering_",prog_="functional_programs_",tam_="macrophage_subtypes_",
    int_="integration_",ref_="reference_mapping_",meta_="metadata_",pb_="QC_playbook_",umap="UMAP",network="ligand_receptor_screen",gene_plot="gene_UMAP")
  for(k in names(map)) if(startsWith(id,k)) return(paste0(map[[k]],substring(id,nchar(k)+1)))
  id}

fig_formats <- c("PNG"="png","PDF (vector)"="pdf","SVG (vector, editable)"="svg","TIFF (LZW)"="tiff")

# UI: the plot plus a small download button under it.
fig_output <- function(id,height="400px",...) {
  tagList(plotOutput(id,height=height,...),
    tags$div(class="fig-dl-row",
      tags$button(type="button",class="btn btn-default btn-xs fig-explain-btn",title="Open this figure in a resizable window with the agent's interpretation",
        onclick=sprintf("if(window.berlinFigExplain){berlinFigExplain('%s',this)}else{alert('The Explain feature is not loaded in this page yet. Reload the page (Mac: Cmd+Shift+R, Windows: Ctrl+F5).')}",id),icon("magnifying-glass-chart")," Explain"),
      tags$button(type="button",class="btn btn-default btn-xs fig-dl-btn",
      onclick=sprintf("Shiny.setInputValue('fig_dl_open','%s',{priority:'event'})",id),icon("download")," Download figure"),
      tags$button(type="button",class="btn btn-default btn-xs fig-add-btn",title="Save this figure, as drawn now, into the reports (each click adds a new figure)",
      onclick=sprintf("Shiny.setInputValue('fig_add_open','%s',{priority:'event'})",id),icon("square-plus")," Add to report")))
}

# Server: drop-in for renderPlot that also remembers how to redraw the figure for export.
# `size` (optional) is a function returning c(width=, height=) in inches, used as the dialog default.
fig_render <- function(id,expr,...,size=NULL,env=parent.frame(),quoted=FALSE) {
  q <- if(quoted) expr else substitute(expr)
  dom <- shiny::getDefaultReactiveDomain()
  if(!is.null(dom)) {if(is.null(dom$userData$figs)) dom$userData$figs <- new.env(); assign(id,list(q=q,env=env,size=size),envir=dom$userData$figs)}
  shiny::renderPlot(q,...,env=env,quoted=TRUE)
}

fig_open_device <- function(file,format,width,height,dpi) {
  cairo <- isTRUE(capabilities("cairo"))
  switch(format,
    png=grDevices::png(file,width=width,height=height,units="in",res=dpi,bg="white",type=if(cairo) "cairo" else getOption("bitmapType")),
    tiff=grDevices::tiff(file,width=width,height=height,units="in",res=dpi,bg="white",compression="lzw",type=if(cairo) "cairo" else getOption("bitmapType")),
    pdf=if(cairo) grDevices::cairo_pdf(file,width=width,height=height,bg="white") else grDevices::pdf(file,width=width,height=height,bg="white",useDingbats=FALSE),
    svg=if(requireNamespace("svglite",quietly=TRUE)) svglite::svglite(file,width=width,height=height,bg="white") else grDevices::svg(file,width=width,height=height,bg="white"),
    stop("Unknown figure format."))
}

# Draw a registered figure into a file. Returns invisibly; errors (e.g. nothing to plot yet) propagate.
fig_write <- function(fig,file,format="png",width=7,height=5,dpi=300) {
  stopifnot(is.numeric(width),is.numeric(height),width>0,height>0,width<=60,height<=60,dpi>=72,dpi<=1200)
  fig_open_device(file,format,width,height,dpi); on.exit(grDevices::dev.off(),add=TRUE)
  x <- eval(fig$q,fig$env)
  if(inherits(x,c("gg","ggplot","patchwork"))) print(x) else if(inherits(x,"grob")||inherits(x,"gtable")) grid::grid.draw(x)
  else if(inherits(x,"recordedplot")) grDevices::replayPlot(x)
  invisible(file)
}

fig_size_from_screen <- function(session,id) {
  w <- session$clientData[[paste0("output_",id,"_width")]]; h <- session$clientData[[paste0("output_",id,"_height")]]
  if(is.null(w)||is.null(h)||!is.finite(w)||w<=0) return(c(width=7,height=5))
  c(width=max(3,round(w/96,1)),height=max(2.5,round(h/96,1)))
}

# Server: one dialog and one download handler shared by every figure.
fig_export_server <- function(input,output,session) {
  cur <- reactiveVal(NULL)
  observeEvent(input$fig_dl_open,{
    id <- input$fig_dl_open; figs <- session$userData$figs
    if(is.null(figs)||!exists(id,envir=figs,inherits=FALSE)) {showNotification("This figure cannot be exported yet.",type="warning");return()}
    f <- get(id,envir=figs); sz <- tryCatch(if(is.function(f$size)) f$size() else NULL,error=function(e) NULL)
    if(is.null(sz)) sz <- fig_size_from_screen(session,id)
    cur(id); last <- session$userData$fig_last %||% list(format="png",dpi=300,units="in")
    showModal(modalDialog(title="Download figure",size="s",easyClose=TRUE,
      selectInput("fig_dl_format","Format",fig_formats,selected=last$format),
      div(class="inline-inputs",
        numericInput("fig_dl_w","Width",value=round(sz[["width"]],2),min=.5,max=60,step=.5),
        numericInput("fig_dl_h","Height",value=round(sz[["height"]],2),min=.5,max=60,step=.5),
        selectInput("fig_dl_units","Units",c("inches"="in","cm"="cm","mm"="mm"),selected=last$units)),
      conditionalPanel("input.fig_dl_format == 'png' || input.fig_dl_format == 'tiff'",
        numericInput("fig_dl_dpi","Resolution (dpi)",value=last$dpi,min=72,max=1200,step=50)),
      tags$p(class="muted","SVG and PDF are vector files (resolution does not apply). Size defaults to the figure as shown; journals often ask for 3.5 in (single column) or 7 in (double column) wide."),
      footer=tagList(modalButton("Cancel"),downloadButton("fig_dl_go","Download",class="btn-primary"))))
  })
  output$fig_dl_go <- downloadHandler(
    filename=function() dl_name("figure",fig_keywords(cur() %||% "figure"),ext=input$fig_dl_format %||% "png"),
    content=function(file) {
      k <- c("in"=1,cm=1/2.54,mm=1/25.4)[[input$fig_dl_units %||% "in"]]
      w <- as.numeric(input$fig_dl_w)*k; h <- as.numeric(input$fig_dl_h)*k; dpi <- as.numeric(input$fig_dl_dpi %||% 300)
      if(!is.finite(w)||!is.finite(h)||w<=0||h<=0||w>60||h>60) {showNotification("Width and height must be between 0 and 60 inches.",type="error");stop("bad size")}
      if(!is.finite(dpi)) dpi <- 300; dpi <- min(1200,max(72,dpi))
      session$userData$fig_last <- list(format=input$fig_dl_format,dpi=dpi,units=input$fig_dl_units)
      tryCatch(fig_write(get(cur(),envir=session$userData$figs),file,input$fig_dl_format,w,h,dpi),
        error=function(e) {showNotification(paste("Figure not ready:",conditionMessage(e)),type="error");stop(e)})
      removeModal()
    })
}
