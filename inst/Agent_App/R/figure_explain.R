# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# "Explain" pop-out for every figure: a floating, resizable window that redraws the figure at the window's size and
# shows an agent's interpretation. The model never sees the image or any cell-level values: it gets a text digest of
# the figure (labels, encodings and the plotted values, aggregated by group when there is one point per cell), the
# study context, and the aggregate summary of the analysis behind the figure (e.g. CellChat, GSEA). Sample / capture
# names are replaced by pseudonyms. Every request passes model_guard_check. With data sharing off, the window shows the
# figure and the digest without calling the model.

fig_sig <- function(v) if(is.numeric(v)) signif(v,3) else v
fig_label_of <- function(p,aes) {l <- p$labels[[aes]]; if(is.null(l)) aes else paste(as.character(l),collapse=" ")}

# Values that identify samples or captures, replaced by pseudonyms everywhere in the digest.
fig_sample_aliases <- function(s) {
  m <- tryCatch(s$object[[]],error=function(e) NULL); if(is.null(m)) m <- tryCatch(s$raw_meta,error=function(e) NULL); if(is.null(m)) return(character())
  rf <- s$condition$design$replicate_field
  cols <- intersect(unique(c("orig.ident","sample","Sample","capture","donor","SamplePool","library",if(!is.null(rf) && !identical(rf,"none")) rf)),names(m))
  v <- unique(unlist(lapply(cols,function(k) as.character(unique(m[[k]])))))
  d <- s$condition$design; keep <- unique(c(d$test,d$reference))
  v <- setdiff(v[!is.na(v) & nchar(v)>=2],keep)
  al <- if(length(v)) stats::setNames(paste0("sample_",seq_along(v)),v) else character()
  # The uploaded file name can identify a study: replace it (and its stem) too.
  fn <- s$upload_name; if(!is.null(fn) && nchar(fn)>=3) al <- c(al,stats::setNames(c("dataset_file","dataset_file"),c(fn,tools::file_path_sans_ext(fn))))
  al[!duplicated(names(al))]
}
fig_alias <- function(x,al) {
  if(!length(al)) return(x)
  rep1 <- function(v) {if(!is.character(v) && !is.factor(v)) return(v); v <- as.character(v); hit <- v %in% names(al); v[hit] <- al[v[hit]]
    for(k in names(al)[nchar(names(al))>=3]) v <- gsub(k,al[[k]],v,fixed=TRUE); v}
  if(is.data.frame(x)) {for(n in names(x)) x[[n]] <- rep1(x[[n]]); names(x) <- rep1(names(x)); x}
  else if(is.list(x)) lapply(x,fig_alias,al=al) else rep1(x)
}

# Evaluate a layer's aesthetics on its data (data space, not colours).
gg_layer_frame <- function(p,layer) {
  d <- if(is.data.frame(layer$data) && nrow(layer$data)) layer$data else p$data
  if(!is.data.frame(d) || !nrow(d)) return(NULL)
  map <- if(isTRUE(layer$inherit.aes)) utils::modifyList(as.list(p$mapping),as.list(layer$mapping)) else as.list(layer$mapping)
  map <- map[setdiff(names(map),c("group"))]
  cols <- lapply(map,function(m) tryCatch(rlang::eval_tidy(m,d),error=function(e) NULL))
  cols <- cols[vapply(cols,function(v) length(v)==nrow(d) && is.atomic(v) || is.factor(v),TRUE)]
  fv <- tryCatch(c(names(p$facet$params$facets),names(p$facet$params$rows),names(p$facet$params$cols)),error=function(e) NULL)
  for(f in intersect(fv,names(d))) cols[[paste0("facet:",f)]] <- d[[f]]
  if(!length(cols)) return(NULL)
  as.data.frame(lapply(cols,function(v) if(is.factor(v)) as.character(v) else v),stringsAsFactors=FALSE,check.names=FALSE)
}
gg_layer_digest <- function(p,layer,max_rows=150) {
  f <- gg_layer_frame(p,layer); geom <- sub("^Geom","",class(layer$geom)[1])
  if(is.null(f)) return(list(geom=geom))
  nm <- names(f); names(f) <- ifelse(grepl("^facet:",nm),nm,paste0(nm," (",vapply(nm,function(a) fig_label_of(p,a),""),")"))
  disc <- names(f)[vapply(f,function(v) is.character(v)||is.logical(v),TRUE)]; num <- setdiff(names(f),disc)
  if(nrow(f)<=max_rows) return(list(geom=geom,n_marks=nrow(f),values=as.data.frame(lapply(f,fig_sig),check.names=FALSE)))
  # Many marks (e.g. one per cell): summarise per combination of the discrete encodings.
  out <- list(geom=geom,n_marks=nrow(f),note="one mark per cell or point: summarised per group (n = marks; quantiles of each numeric encoding)")
  if(length(disc)) {
    key <- interaction(f[disc],drop=TRUE,sep=" | "); g <- split(seq_len(nrow(f)),key)
    if(length(g)>max_rows) g <- g[order(-lengths(g))][seq_len(max_rows)]
    out$by_group <- do.call(rbind,lapply(names(g),function(k) {i <- g[[k]]; r <- f[i[1],disc,drop=FALSE]; r$n <- length(i)
      for(v in num) {x <- f[[v]][i]; q <- stats::quantile(x,c(.25,.5,.75),na.rm=TRUE,names=FALSE)
        r[[paste0(v," median")]] <- signif(q[2],3); r[[paste0(v," IQR")]] <- paste0(signif(q[1],3),"\u2013",signif(q[3],3))
        if(all(x>=0,na.rm=TRUE) && !grepl("^(x|y) ",v)) r[[paste0(v," % > 0")]] <- round(100*mean(x>0,na.rm=TRUE),1)}
      r}))
    rownames(out$by_group) <- NULL
  } else out$overall <- as.data.frame(lapply(f[num],function(x) signif(stats::quantile(x,c(0,.1,.25,.5,.75,.9,1),na.rm=TRUE,names=FALSE),3)),check.names=FALSE,
    row.names=c("min","p10","p25","median","p75","p90","max"))
  out
}
# Decorative backdrops (the same points redrawn in one fixed colour, e.g. a silhouette or outline under the cells) say nothing new: drop them
# when the plot also has a layer that encodes something beyond x and y.
gg_decorative <- function(p,l) {map <- if(isTRUE(l$inherit.aes)) utils::modifyList(as.list(p$mapping),as.list(l$mapping)) else as.list(l$mapping)
  all(names(map) %in% c("x","y","group")) && !is.null(l$aes_params$colour)}
gg_digest <- function(p) {
  lab <- p$labels; lab <- lab[vapply(lab,function(v) is.character(v) && length(v)==1 && nzchar(v),TRUE)]
  deco <- vapply(p$layers,function(l) isTRUE(tryCatch(gg_decorative(p,l),error=function(e) FALSE)),TRUE)
  layers <- utils::head(if(any(deco) && !all(deco)) p$layers[!deco] else p$layers,6)
  list(labels=lab,facets=tryCatch(c(names(p$facet$params$facets),names(p$facet$params$rows),names(p$facet$params$cols)),error=function(e) NULL),
    layers=lapply(layers,function(l) tryCatch(gg_layer_digest(p,l),error=function(e) list(geom=sub("^Geom","",class(l$geom)[1]),note="could not summarise"))))
}
gg_panels <- function(x) {
  if(inherits(x,"patchwork")) {ps <- c(x$patches$plots,list(x)); ps <- lapply(ps,function(q) {if(inherits(q,"patchwork")) {q$patches <- NULL; class(q) <- setdiff(class(q),"patchwork")}; q})
    Filter(function(q) inherits(q,"ggplot"),ps)} else if(inherits(x,"ggplot")) list(x) else list()
}

# Aggregate context from the analysis behind a figure, by figure id.
fig_clusters <- function(s) tryCatch({z <- cluster_table(s)
  z$identity <- vapply(as.character(z$cluster),function(k) tryCatch(as.character(cl_identity(s,k))[1],error=function(e) NA_character_),"")
  z[,intersect(c("cluster","cells","percent","identity"),names(z)),drop=FALSE]},error=function(e) NULL)
fig_context <- function(s,id) {
  cl <- if(grepl("umap|^cl_|pca|composition|gene_plot|^expr_|^be_|^qc_umap|^prog_|^tam_|^int_",id) && isTRUE(tryCatch(at_least(s,"clustered"),error=function(e) FALSE)))
    list(clusters=fig_clusters(s)) else NULL
  an <- tryCatch({
    if(startsWith(id,"cc_") && !is.null(s$cellchat)) list(cellchat=cc_summary(s,10))
    else if(startsWith(id,"gsea_") && !is.null(s$gsea$results)) list(gsea=gsea_agent_summary(s,10))
    else if(startsWith(id,"traj_")) list(trajectory=traj_summary(s))
    else if(startsWith(id,"cmp_bf_")) list(biological_findings=bf_agent_summary(s))
    else if(identical(id,"rep_flow")) list(workflow=lapply(flow_steps(s),function(z) z[c("title","program","params","inputs","who","time")]))
    else if(grepl("^(be_dot|expr_|harm_|ann_)",id) && !is.null(s$cell_annotation$harmonized)) list(harmonized_annotation=utils::head(tryCatch(harm_summary(s),error=function(e) NULL),40))
    else NULL},error=function(e) NULL)
  c(cl,an)
}

# Build the digest of a registered figure. The figure expression is evaluated on a null device (nothing is drawn on screen).
fig_digest <- function(fig,s,id) {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(),add=TRUE)
  x <- eval(fig$q,fig$env)
  panels <- gg_panels(x)
  d <- list(figure_id=id,kind=if(length(panels)) paste0("ggplot (",length(panels)," panel",if(length(panels)>1) "s",")") else "base graphics / heatmap (no plotted values available; see analysis context)",
    panels=lapply(utils::head(panels,6),gg_digest),analysis_context=fig_context(s,id),
    study_context=tryCatch(ann_context_text(s),error=function(e) NULL))
  fig_alias(d,fig_sample_aliases(s))
}

fig_explain_system <- paste(
  "You are an expert single-cell RNA-seq analyst helping a scientist read one figure from their analysis.",
  "You receive a text digest of the figure (titles, axis and legend labels, and the plotted values, summarised per group when there is one mark per cell),",
  "the study context, and sometimes an aggregate summary of the analysis behind the figure. You do not see the image.",
  "Explain what the figure encodes and what it shows, citing numbers from the digest. Never invent values, genes, groups or statistics that are not in the digest;",
  "if the digest cannot support a statement, say so. Point out caveats (small groups, cells treated as replicates, scaling, multiple testing) and suggest 1-3 concrete next checks.",
  "Sample names are pseudonyms (sample_1, ...). Be concise.",
  "Answer as JSON: {\"title\": short title, \"what_it_shows\": 1-3 sentences, \"key_findings\": [3-6 short bullet strings with numbers],",
  "\"caveats\": [0-4 strings], \"next_steps\": [0-3 strings]}. For a follow-up question, answer it in key_findings and keep the other fields short.")

fig_explain <- function(s,digest,question=NULL,history=NULL,config=agent_config(),send=getOption("berlin.send",post_api)) {
  # The digest becomes text inside the request, where per-cell tables can no longer be recognised: check the object itself first.
  bad <- model_guard_check(digest,s)
  if(length(bad) && exists("ai_outbound_note",mode="function")) ai_outbound_note("blocked","",NA_real_,"Figure explanation",paste(bad,collapse="; "))
  if(length(bad)) stop("Withheld: the figure digest contained data that must not leave this computer (",paste(bad,collapse="; "),").")
  user <- paste0("FIGURE DIGEST (JSON):\n",json(digest),
    if(length(history)) paste0("\n\nEARLIER ANSWERS:\n",paste(utils::tail(history,3),collapse="\n---\n")) else "",
    if(!is.null(question) && nzchar(question)) paste0("\n\nFOLLOW-UP QUESTION: ",question) else "")
  r <- llm_json(s,fig_explain_system,user,config=config,send=send,label="figure explanation")
  r$title <- as.character(r$title %||% ""); for(k in c("key_findings","caveats","next_steps")) r[[k]] <- as.character(unlist(r[[k]]))
  r$what_it_shows <- as.character(r$what_it_shows %||% ""); r
}
fig_explain_html <- function(r,question=NULL) {
  li <- function(v) if(length(v)) shiny::tags$ul(lapply(v,shiny::tags$li)) else NULL
  shiny::tagList(if(!is.null(question) && nzchar(question)) shiny::tags$p(class="muted",shiny::tags$b("Q: "),question),
    if(nzchar(r$title)) shiny::tags$h5(r$title),if(nzchar(r$what_it_shows)) shiny::tags$p(r$what_it_shows),
    if(length(r$key_findings)) shiny::tagList(shiny::tags$b("Key findings"),li(r$key_findings)),
    if(length(r$caveats)) shiny::tagList(shiny::tags$b("Caveats"),li(r$caveats)),
    if(length(r$next_steps)) shiny::tagList(shiny::tags$b("Next checks"),li(r$next_steps)))
}
fig_digest_html <- function(d) {
  tb <- function(x) if(is.data.frame(x) && nrow(x)) shiny::tags$div(style="overflow-x:auto",shiny::HTML(html_table(utils::head(x,40)))) else NULL
  shiny::tagList(shiny::tags$details(shiny::tags$summary("What the agent receives (figure digest)"),
    lapply(seq_along(d$panels),function(i) {p <- d$panels[[i]]; shiny::tagList(shiny::tags$p(shiny::tags$b(paste0("Panel ",i,": ")),paste(paste0(names(p$labels),": ",unlist(p$labels)),collapse="; ")),
      lapply(p$layers,function(l) shiny::tagList(shiny::tags$p(class="muted",paste0(l$geom,if(!is.null(l$n_marks)) paste0(" (",l$n_marks," marks)") else "",if(!is.null(l$note)) paste0(" \u2014 ",l$note) else "")),
        tb(l$values),tb(l$by_group),tb(l$overall))))}),
    if(!is.null(d$analysis_context)) shiny::tags$p(class="muted",paste("Plus the aggregate summary of:",paste(names(d$analysis_context),collapse=", ")))))
}

# Word document with the figure (redrawn at the window's proportions) and the discussion so far.
fig_docx <- function(file,title,fig,size_px,raw,meta=list()) {
  if(!requireNamespace("officer",quietly=TRUE)) stop("Word export needs the officer package: install.packages('officer').")
  w_in <- max(3,size_px[1]/96); h_in <- max(2,size_px[2]/96); sc <- min(1,6.5/w_in,8/h_in)
  png <- tempfile(fileext=".png"); on.exit(unlink(png),add=TRUE)
  fig_write(fig,png,"png",w_in,h_in,300)
  d <- officer::read_docx()
  d <- officer::body_add_par(d,title,style="heading 1")
  d <- officer::body_add_par(d,paste0("BERLIN-LogiQC \u00b7 ",format(Sys.time(),"%Y-%m-%d %H:%M"),if(length(meta$dataset) && nzchar(meta$dataset)) paste0(" \u00b7 dataset: ",meta$dataset) else ""),style="Normal")
  d <- officer::body_add_img(d,png,width=w_in*sc,height=h_in*sc,style="centered")
  d <- officer::body_add_par(d,"Discussion",style="heading 2")
  bullets <- function(d,v) {for(x in v) d <- officer::body_add_par(d,paste0("\u2022 ",x),style="Normal"); d}
  if(!length(raw)) d <- officer::body_add_par(d,if(isTRUE(meta$sharing)) "No interpretation has been generated yet." else
    "No interpretation: sharing summaries with the model was off, so the agent was not asked.",style="Normal")
  for(a in raw) {r <- a$r
    if(!is.null(a$q) && nzchar(a$q)) d <- officer::body_add_fpar(d,officer::fpar(officer::ftext("Question: ",officer::fp_text(bold=TRUE)),officer::ftext(a$q)))
    if(nzchar(r$title %||% "")) d <- officer::body_add_par(d,r$title,style="heading 3")
    if(nzchar(r$what_it_shows %||% "")) d <- officer::body_add_par(d,r$what_it_shows,style="Normal")
    for(sec in list(c("key_findings","Key findings"),c("caveats","Caveats"),c("next_steps","Next checks"))) if(length(r[[sec[1]]])) {
      d <- officer::body_add_fpar(d,officer::fpar(officer::ftext(sec[2],officer::fp_text(bold=TRUE)))); d <- bullets(d,r[[sec[1]]])}
  }
  d <- officer::body_add_par(d,"",style="Normal")
  d <- officer::body_add_fpar(d,officer::fpar(officer::ftext(paste0(
    if(length(raw)) paste0("Interpretation generated by ",meta$model %||% "the configured model"," from a text digest of the figure (labels and aggregated plotted values; ",
      "no image or cell-level data were sent; sample names pseudonymised). AI-generated: verify against the data before use.") else "",
    ""),officer::fp_text(italic=TRUE,font.size=9,color="#555555"))))
  print(d,target=file); invisible(file)
}

# Server: pop-out windows, one per figure. State per window: answers so far, a busy flag, the digest shown underneath.
fig_explain_server <- function(input,output,session,s,cfg,consent) {
  getcfg <- if(is.function(cfg)) cfg else function() cfg   # the model connection can change during the session
  st <- reactiveValues(); sizes <- reactiveValues()
  safe <- function(id) gsub("[^A-Za-z0-9_]","_",id)
  # Replace fields one by one (modifyList would merge the answers list recursively and drop its unnamed entries).
  upd <- function(k,...) {cur <- isolate(st[[k]]) %||% list(answers=list(),raw=list(),hist=character(),busy=FALSE,digest=NULL,msg=NULL); new <- list(...)
    for(n in names(new)) cur[n] <- list(new[[n]]); st[[k]] <- cur}
  answer <- function(id,question=NULL) {
    k <- safe(id); f <- get(id,envir=session$userData$figs)
    d <- tryCatch(fig_digest(f,s(),id),error=function(e) e)
    if(inherits(d,"error")) return(upd(k,busy=FALSE,msg=paste("The figure could not be summarised:",conditionMessage(d))))
    if(!isTRUE(consent())) return(upd(k,busy=FALSE,digest=d,msg="Sharing summaries with the model is off (sidebar), so no interpretation was requested. The digest below is what the agent would receive."))
    cur <- isolate(st[[k]]); r <- tryCatch(fig_explain(s(),d,question,cur$hist,config=getcfg()),error=function(e) e)
    if(exists("live_log",mode="function")) live_log("figure_explain",figure=id,follow_up=!is.null(question),ok=!inherits(r,"error"))
    if(inherits(r,"error")) return(upd(k,busy=FALSE,digest=d,msg=conditionMessage(r)))
    upd(k,busy=FALSE,digest=d,msg=NULL,answers=c(cur$answers,list(fig_explain_html(r,question))),raw=c(cur$raw,list(list(q=question,r=r,time=format(Sys.time(),"%Y-%m-%d %H:%M")))),
      hist=c(cur$hist,paste(c(r$what_it_shows,r$key_findings),collapse=" ")))
  }
  observeEvent(input$figpop_open,{
    id <- input$figpop_open$id; figs <- session$userData$figs
    if(is.null(figs)||!exists(id,envir=figs,inherits=FALSE)) {showNotification("This figure is not drawn yet.",type="warning"); return()}
    k <- safe(id); st[[k]] <- list(answers=list(),raw=list(),hist=character(),busy=TRUE,digest=NULL,msg=NULL)
    ttl0 <- input$figpop_open$title %||% id
    local({id <- id; k <- k; ttl <- ttl0
      output[[paste0("figpop_img_",k)]] <- renderImage({
        sz <- sizes[[k]] %||% c(760,460); w <- max(240,round(sz[1])); h <- max(180,round(sz[2])); f <- tempfile(fileext=".png")
        fig_write(get(id,envir=session$userData$figs),f,"png",w/96,h/96,192)
        list(src=f,width=w,height=h,contentType="image/png",alt=id)},deleteFile=TRUE)
      output[[paste0("figpop_docx_",k)]] <- downloadHandler(
        filename=function() dl_name("figure_discussion",substr(dl_safe(ttl),1,40),ext="docx"),
        content=function(file) {z <- isolate(st[[k]]); sz <- isolate(sizes[[k]]) %||% c(760,460)
          tryCatch(fig_docx(file,ttl,get(id,envir=session$userData$figs),sz,z$raw,
            meta=list(model=if(isTRUE(isolate(consent()))) getcfg()$model else NULL,dataset=isolate(s()$upload_name),sharing=isTRUE(isolate(consent())))),
            error=function(e) {showNotification(paste("Word export failed:",conditionMessage(e)),type="error",duration=12); stop(e)})})
      output[[paste0("figpop_txt_",k)]] <- renderUI({z <- st[[k]]; req(z)
        shiny::tagList(z$answers,if(isTRUE(z$busy)) shiny::tags$p(class="muted",shiny::icon("spinner",class="fa-spin")," The agent is reading the figure\u2026"),
          if(!is.null(z$msg)) shiny::tags$p(class=if(is.null(z$digest)) "text-danger" else "muted",z$msg),if(!is.null(z$digest)) fig_digest_html(z$digest))})})
    session$sendCustomMessage("figpop_create",list(id=id,key=k,title=input$figpop_open$title %||% id))
    session$onFlushed(function() isolate(answer(id)),once=TRUE)
  })
  observeEvent(input$figpop_size,{z <- input$figpop_size; sizes[[z$key]] <- c(as.numeric(z$w),as.numeric(z$h))})
  observeEvent(input$figpop_ask,{z <- input$figpop_ask; q <- trimws(z$q %||% ""); if(!nzchar(q)) return()
    upd(safe(z$id),busy=TRUE); session$onFlushed(function() isolate(answer(z$id,q)),once=TRUE)})
  observeEvent(input$figpop_redo,{id <- input$figpop_redo; st[[safe(id)]] <- list(answers=list(),raw=list(),hist=character(),busy=TRUE,digest=NULL,msg=NULL)
    session$onFlushed(function() isolate(answer(id)),once=TRUE)})
}
