# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# "Add to report": every figure has a button that saves that exact figure, as drawn at that moment with the settings
# on screen, into the session's list of report figures (s$report_figs). Each click adds a new entry, so the same panel
# can contribute several figures (different genes, styles, splits, ...). The list is shown in the Report tab, where
# figures can be reordered, re-captioned or removed, and every saved figure goes into the reports:
#   analysis report (HTML) or QC report (HTML), by the figure's report choice; slide deck (one slide per figure);
#   Quarto ZIP (PNG files plus a "Selected figures" section).
# The figure is stored as a PNG snapshot (it does not change if the analysis or settings change later). Nothing here is
# sent to a model. In the app the list is kept beside the analysis state (so adding a figure does not redraw the page) and
# attached to the state when a report is written (rf_attach). It is cleared when a different data file is loaded.

rf_titles <- c(umap="UMAP",pca_plot="Principal components",composition="Cluster composition",us_plot="UMAP style",ug_plot="Gene expression on the embedding",
  gene_plot="Genes on UMAP",fx_plot="Feature explorer",be_dot="Expression dot heatmap",traj_umap="Trajectory on UMAP",traj_trend="Expression along pseudotime",
  traj_heat="Pseudotime heatmap",traj_density="Conditions along pseudotime",cmp_bf_genes="Lead-gene dot plot",cmp_bf_evidence="Biological themes: evidence",
  imp_qc_violin="Quick QC by annotation",imp_qc_umap="Quick QC: flagged groups on UMAP")
rf_default_title <- function(id,settings="") {
  t <- if(id %in% names(rf_titles)) rf_titles[[id]] else {k <- names(rf_titles)[vapply(names(rf_titles),function(k) startsWith(id,k),TRUE)]
    if(length(k)) rf_titles[[k[1]]] else {x <- gsub("_"," ",fig_keywords(id)); paste0(toupper(substr(x,1,1)),substring(x,2))}}
  # tell apart several figures from the same panel: add the genes / feature / style they show
  for(key in c("genes","gene","feature","features","style")) {m <- regmatches(settings,regexpr(paste0("(^|; )",key,": [^;]+"),settings))
    if(length(m)) {v <- sub(paste0("^(; )?",key,": "),"",m); if(nchar(v)>60) v <- paste0(substr(v,1,57),"..."); return(paste0(t," \u00b7 ",v))}}
  t
}
rf_default_target <- function(id) if(grepl("^(qc_|pb_|imp_qc|dbl_|cc_qc)",id)) "qc" else "analysis"

# The on-screen settings that shaped this figure: inputs sharing the figure's prefix (e.g. ug_genes, ug_split for ug_plot).
rf_settings <- function(inputs,id) {
  pre <- paste0(sub("_.*$","",id),"_"); if(identical(pre,paste0(id,"_"))) pre <- id
  nm <- sort(grep(paste0("^",gsub("([.])","\\\\\\1",pre)),names(inputs),value=TRUE))
  nm <- nm[!grepl("(_run|_draw|_go|_btn|_open|_apply|_search|_rows_|_cell_|_state|_columns_|_page)",nm)]
  out <- character()
  for(k in nm) {v <- inputs[[k]]
    if(inherits(v,"shinyActionButtonValue") || is.null(v) || is.list(v) || !length(v) || length(v)>40) next
    v <- paste(as.character(v),collapse=", "); if(!nzchar(v) || nchar(v)>300) next
    out <- c(out,paste0(sub(paste0("^",pre),"",k),": ",v))}
  if(length(out)) paste(out,collapse="; ") else ""
}

rf_snapshot <- function(fig,width,height,dpi=200) {
  f <- tempfile(fileext=".png"); on.exit(unlink(f))
  fig_write(fig,f,"png",width,height,dpi)
  readBin(f,"raw",file.info(f)$size)
}
rf_next_uid <- function(s) {n <- s$rf_counter %||% 0L; sprintf("F%03d",n+1L)}
rf_add <- function(s,id,png,title,caption="",settings="",width=7,height=5,target="analysis",when=Sys.time()) {
  stopifnot(is.raw(png),length(png)>0)
  uid <- rf_next_uid(s); s$rf_counter <- (s$rf_counter %||% 0L)+1L
  s$report_figs <- c(s$report_figs %||% list(),list(list(uid=uid,id=id,title=title,caption=caption,settings=settings,width=width,height=height,
    target=if(target %in% c("analysis","qc")) target else "analysis",time=format(when,"%Y-%m-%d %H:%M"),png=png)))
  s
}
rf_index <- function(s,uid) which(vapply(s$report_figs %||% list(),function(f) identical(f$uid,uid),TRUE))
rf_remove <- function(s,uid) {i <- rf_index(s,uid); if(length(i)) s$report_figs <- s$report_figs[-i]; s}
rf_move <- function(s,uid,dir=c("up","down")) {dir <- match.arg(dir); L <- s$report_figs %||% list(); i <- rf_index(s,uid); if(!length(i)) return(s)
  j <- if(dir=="up") i-1L else i+1L; if(j<1 || j>length(L)) return(s); L[c(i,j)] <- L[c(j,i)]; s$report_figs <- L; s}
rf_edit <- function(s,uid,title=NULL,caption=NULL,target=NULL) {i <- rf_index(s,uid); if(!length(i)) return(s)
  if(!is.null(title) && nzchar(title)) s$report_figs[[i]]$title <- title; if(!is.null(caption)) s$report_figs[[i]]$caption <- caption
  if(!is.null(target) && target %in% c("analysis","qc")) s$report_figs[[i]]$target <- target; s}
rf_list <- function(s,target=NULL) {L <- s$report_figs %||% list(); if(is.null(target)) L else Filter(function(f) identical(f$target,target),L)}
rf_b64 <- function(f) paste0("data:image/png;base64,",base64enc::base64encode(f$png))
rf_full_caption <- function(f) {x <- trimws(f$caption %||% ""); x <- if(nzchar(x)) x else f$title
  paste0(x,if(!grepl("[.!?]$",x)) "." else "",if(nzchar(f$settings %||% "")) paste0(" Settings: ",f$settings,".") else "",
    " Saved ",f$time,".")}

# HTML section for a report (R = rep_sections() so figure numbers continue).
rf_report_html <- function(s,R,target) {
  L <- rf_list(s,target); if(!length(L)) return(NULL)
  paste0('<p class="note">Figures you added with "Add to report", in the order you set in the Report tab. Each is a snapshot of the figure as drawn when it was added.</p>',
    paste(vapply(L,function(f) {R$n <- R$n+1L
      paste0('<figure><h3>',esc(f$title),'</h3><img alt="',esc(f$title),'" style="width:100%;max-width:',round(f$width*96),'px" src="',rf_b64(f),'"/>',
        '<figcaption><b>Figure ',R$n,'.</b> ',esc(rf_full_caption(f)),'</figcaption></figure>')},""),collapse=""))
}

# Slide deck: one slide per saved figure, fitted to the slide with its caption.
rf_pptx_slides <- function(d,meta) {
  L <- meta$rf %||% list(); if(!length(L)) return(list(d=d,meta=meta))
  dm <- pp_dim(d)
  for(f in L) {
    d <- officer::add_slide(d,layout="Blank"); meta$n <- meta$n+1L; d <- pp_header(d,f$title,"Selected figures")
    tf <- tempfile(fileext=".png"); writeBin(f$png,tf)
    bw <- dm[["w"]]-.7; bh <- 5.3; sc <- min(bw/f$width,bh/f$height); w <- f$width*sc; h <- f$height*sc
    d <- officer::ph_with(d,officer::external_img(tf,width=w,height=h),location=officer::ph_location(left=.35+(bw-w)/2,top=1.0+(bh-h)/2,width=w,height=h))
    d <- pp_caption(d,rf_full_caption(f),.35,6.4,bw); d <- pp_footer(d,meta,meta$n)
  }
  list(d=d,meta=meta)
}

# Quarto bundle: PNG files and a section to append to the document.
rf_quarto_files <- function(s,dir) {
  L <- rf_list(s); if(!length(L)) return(character())
  dir.create(file.path(dir,"selected_figures"),showWarnings=FALSE)
  md <- c("","# Selected figures","","Figures added in the app with \"Add to report\" (PNG snapshots of the figures as drawn in the session; they are not re-computed when this document is rendered).","")
  for(i in seq_along(L)) {f <- L[[i]]; fn <- sprintf("selected_figures/%s_%s.png",f$uid,substr(dl_safe(f$title),1,50))
    writeBin(f$png,file.path(dir,fn)); md <- c(md,paste0("## ",f$title),"",paste0("![",gsub("[][]","",rf_full_caption(f)),"](",fn,")"),"")}
  md
}

# ---- UI and server ----
rf_server <- function(input,output,session,s) {
  cur <- reactiveVal(NULL); store <- reactiveVal(list(report_figs=list(),rf_counter=0L)); ds <- reactiveVal(NULL)
  # a different data file (or a cleared session) starts an empty list
  observe({st <- s(); key <- if(is.null(st$object)) "" else st$upload_name %||% st$source %||% ""
    old <- isolate(ds()); if(!identical(key,old)) {if(!is.null(old) && (identical(key,"") || nzchar(old))) store(list(report_figs=list(),rf_counter=0L)); ds(key)}})
  observeEvent(input$fig_add_open,{
    id <- input$fig_add_open; figs <- session$userData$figs
    if(is.null(figs) || !exists(id,envir=figs,inherits=FALSE)) {showNotification("This figure is not ready yet.",type="warning"); return()}
    f <- get(id,envir=figs); sz <- tryCatch(if(is.function(f$size)) isolate(f$size()) else NULL,error=function(e) NULL)
    if(is.null(sz)) sz <- fig_size_from_screen(session,id)
    set <- rf_settings(isolate(reactiveValuesToList(input)),id); cur(list(id=id,settings=set))
    n <- length(store()$report_figs)
    showModal(modalDialog(title="Add this figure to the report",size="m",easyClose=TRUE,
      textInput("rf_title","Title",rf_default_title(id,set),width="100%"),
      textAreaInput("rf_caption","Caption (optional)","",rows=2,width="100%",placeholder="e.g. Tcf7 and Gzmb in KO vs WT cells."),
      if(nzchar(set)) tags$p(class="muted",tags$b("Settings recorded with it: "),set),
      radioButtons("rf_target","Report",c("Analysis report"="analysis","QC report"="qc"),selected=rf_default_target(id),inline=TRUE),
      div(class="inline-inputs",numericInput("rf_w","Width (in)",round(sz[["width"]],1),1,30,step=.5),numericInput("rf_h","Height (in)",round(sz[["height"]],1),1,30,step=.5),
        numericInput("rf_dpi","Resolution (dpi)",200,72,600,step=50)),
      tags$p(class="muted",paste0("A snapshot of the figure as it is now. The report already has ",n," added figure",if(n!=1) "s",". It also goes into the slide deck and the Quarto ZIP.")),
      footer=tagList(modalButton("Cancel"),actionButton("rf_add_go","Add to report",class="btn-primary"))))
  })
  observeEvent(input$rf_add_go,{
    z <- cur(); req(z); f <- get(z$id,envir=session$userData$figs)
    w <- as.numeric(input$rf_w); h <- as.numeric(input$rf_h); dpi <- as.numeric(input$rf_dpi %||% 200)
    if(!is.finite(w) || !is.finite(h) || w<=0 || h<=0 || w>30 || h>30) {showNotification("Width and height must be between 0 and 30 inches.",type="error"); return()}
    if(!is.finite(dpi)) dpi <- 200; dpi <- min(600,max(72,dpi))
    png <- tryCatch(isolate(rf_snapshot(f,w,h,dpi)),error=function(e) {showNotification(paste("Figure not ready:",conditionMessage(e)),type="error"); NULL})
    if(is.null(png)) return()
    st <- rf_add(store(),z$id,png,trimws(input$rf_title %||% rf_default_title(z$id)),trimws(input$rf_caption %||% ""),z$settings,w,h,input$rf_target %||% "analysis")
    uid <- st$report_figs[[length(st$report_figs)]]$uid; store(st)
    live_log("add_figure_to_report",figure=z$id,uid=uid)
    removeModal(); showNotification(paste0("Added to the report as ",uid," (",length(st$report_figs)," figure",if(length(st$report_figs)!=1) "s"," saved). See the Report tab."),type="message")
  })
  observeEvent(input$rf_action,{a <- input$rf_action; req(a$op,a$uid)
    x <- store(); st <- switch(a$op,up=rf_move(x,a$uid,"up"),down=rf_move(x,a$uid,"down"),remove=rf_remove(x,a$uid),
      target=rf_edit(x,a$uid,target=a$value),caption=rf_edit(x,a$uid,caption=a$value),title=rf_edit(x,a$uid,title=a$value),x)
    store(st)})
  output$rf_list <- renderUI({L <- store()$report_figs
    if(!length(L)) return(empty_note("No figures added yet. Use 'Add to report' under any figure."))
    js <- function(op,uid,val="null") sprintf("Shiny.setInputValue('rf_action',{op:'%s',uid:'%s',value:%s,t:Date.now()},{priority:'event'})",op,uid,val)
    tagList(tags$p(class="muted",paste(length(L),"figure(s): analysis report",sum(vapply(L,function(f) f$target=="analysis",TRUE)),
        "\u00b7 QC report",sum(vapply(L,function(f) f$target=="qc",TRUE)))),
      lapply(seq_along(L),function(i) {f <- L[[i]]
      div(class="rf-item",style="display:flex;gap:14px;align-items:flex-start;border:1px solid #dce5e9;border-radius:10px;padding:10px;margin:8px 0;background:#fff",
        tags$img(src=rf_b64(f),style="width:170px;max-height:150px;object-fit:contain;border:1px solid #eef2f4;border-radius:6px"),
        div(style="flex:1;min-width:0",
          div(tags$b(paste0(i,". ")),tags$input(type="text",value=f$title,style="width:70%;font-weight:600;border:1px solid #dce5e9;border-radius:5px;padding:2px 6px",
            onchange=js("title",f$uid,"this.value")),tags$span(class="muted",style="margin-left:8px",paste0(f$uid," \u00b7 ",f$time))),
          tags$textarea(rows=2,style="width:100%;margin-top:6px;border:1px solid #dce5e9;border-radius:5px;padding:4px 6px;font-size:13px",
            placeholder="Caption (optional)",onchange=js("caption",f$uid,"this.value"),f$caption %||% ""),
          if(nzchar(f$settings %||% "")) tags$div(class="muted",style="font-size:12px",paste("Settings:",f$settings)),
          div(style="margin-top:6px;display:flex;gap:6px;align-items:center;flex-wrap:wrap",
            tags$select(onchange=js("target",f$uid,"this.value"),style="font-size:12px",
              tags$option(value="analysis",selected=if(f$target=="analysis") NA else NULL,"Analysis report"),
              tags$option(value="qc",selected=if(f$target=="qc") NA else NULL,"QC report")),
            tags$button(type="button",class="btn btn-default btn-xs",disabled=if(i==1) NA else NULL,onclick=js("up",f$uid),icon("arrow-up")," Up"),
            tags$button(type="button",class="btn btn-default btn-xs",disabled=if(i==length(L)) NA else NULL,onclick=js("down",f$uid),icon("arrow-down")," Down"),
            tags$button(type="button",class="btn btn-default btn-xs",onclick=paste0("if(confirm('Remove this figure from the report?')){",js("remove",f$uid),"}"),icon("trash")," Remove"))))}))
  })
  # attach the saved figures to a state before a report is written
  function(st) {x <- isolate(store()); st$report_figs <- x$report_figs; st$rf_counter <- x$rf_counter; st}
}
