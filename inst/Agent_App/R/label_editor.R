# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Cluster label editor: every cluster on one page with its current label, the harmonized proposal and its status, and a box to
# set the label. Saving writes the cluster_label metadata column (used by UMAP labels, reports and exports) for all edited
# clusters at once and records each change in the annotation review history. Human-only: the agent cannot call it.

le_cluster_order <- function(ks) {n <- suppressWarnings(as.numeric(ks)); ks[order(is.na(n),n,ks)]}
le_current_label <- function(s,k) s$annotation[[k]] %||% paste("Cluster",k)
le_status <- function(s,k) {
  r <- s$cell_annotation$active[[k]]; p <- s$cell_annotation$proposals[[k]]
  if(!is.null(r)) {
    if(identical(r$decision,"manual_edit")) return("Edited by researcher")
    if(identical(r$final_label,"Unassigned")) return("Reviewed: unassigned")
    return(if(ref_review_due(s,k)) "Reviewed; new reference evidence" else "Human-reviewed")
  }
  if(!is.null(p) && identical(p$status,"pending_context_review")) return("Proposed (awaiting review)")
  "Not reviewed"
}
# What the researcher sees as the cluster's label now: the saved label if any, else the provisional call (proposal, harmonized,
# scFlowGate, top-ranked) that the rest of the app shows.
le_display <- function(s,k) {
  if(!is.null(s$annotation[[k]])) return(list(label=s$annotation[[k]],status=le_status(s,k),saved=TRUE))
  d <- tryCatch(de_cluster_identity(s,k),error=function(e) list(cell_type="",status="Not annotated"))
  list(label=if(nzchar(d$cell_type %||% "")) d$cell_type else paste("Cluster",k),status=d$status %||% "Not annotated",saved=FALSE)
}
le_table <- function(s) {
  need(s,"clustered"); ks <- le_cluster_order(unique(as.character(s$object$seurat_clusters)))
  h <- harm_current(s); cl <- as.character(s$object$seurat_clusters); d <- lapply(ks,function(k) le_display(s,k))
  sfg <- vapply(ks,function(k) {g <- tryCatch(sfg_cluster_call(s,k),error=function(e) NULL); if(is.null(g)) "" else as.character(g)[1]},"")
  data.frame(cluster=ks,n_cells=vapply(ks,function(k) sum(cl==k),0L),
    current_label=vapply(d,`[[`,"","label"),saved=vapply(d,`[[`,TRUE,"saved"),
    harmonized=if(is.null(h)) rep("",length(ks)) else {x <- h$harmonized_label[match(ks,as.character(h$cluster))]; ifelse(is.na(x),"",x)},
    scflowgate=sfg,status=vapply(d,`[[`,"","status"),stringsAsFactors=FALSE,row.names=NULL)
}

# edits: one "cluster = label" per line. Only clusters whose label changes are written.
le_parse_edits <- function(edits) {
  ln <- trimws(strsplit(edits %||% "","\n",fixed=TRUE)[[1]]); ln <- ln[nzchar(ln)]
  if(!length(ln)) stop("No label edits were given.")
  bad <- ln[!grepl("=",ln,fixed=TRUE)]; if(length(bad)) stop("Each line needs the form cluster = label.")
  k <- trimws(sub("=.*$","",ln)); v <- trimws(sub("^[^=]*=","",ln))
  if(any(!nzchar(k))) stop("Each line needs the form cluster = label.")
  if(anyDuplicated(k)) stop(paste0("Unknown or repeated cluster in the edits: ",paste(unique(k[duplicated(k)]),collapse=", "),"."))
  if(any(!nzchar(v))) stop("Label cannot be empty.")
  if(any(nchar(v)>120)) stop("Choose labels of at most 120 characters.")
  stats::setNames(v,k)
}
# Metadata column for the saved labels. Suggested: cell_type_res<active resolution>; editable. A column this editor made can be
# overwritten; any other existing column (QC, clusters, sample, harmonized calls...) cannot.
le_column_owned <- function(s) unique(unlist(s$cell_annotation$label_columns %||% character()))
le_suggest_column <- function(s) {
  own <- le_column_owned(s); if(length(own)) return(own[length(own)])
  r <- s$clustering$active; base <- if(is.numeric(r)) paste0("cell_type_res",r) else "cell_type_curated"
  have <- names(s$object[[]]); x <- base; i <- 2L; while(x %in% have) {x <- paste0(base,"_",i); i <- i+1L}; x
}
le_check_column <- function(s,column) {
  column <- trimws(column %||% "")
  if(!nzchar(column)) stop("Choose a metadata column name for the labels.")
  if(nchar(column)>60 || !grepl("^[A-Za-z][A-Za-z0-9_.]*$",column)) stop("Write each column name with letters, digits, '_' or '.', starting with a letter (at most 60 characters).")
  if(column %in% names(s$object[[]]) && !column %in% c(le_column_owned(s),"cluster_label"))
    stop(paste0("Choose a metadata column name that is not already used: '",column,"' exists in the data (only columns made by this editor can be overwritten)."))
  column
}
le_column_values <- function(s) {cl <- as.character(s$object$seurat_clusters); ks <- unique(cl)
  lab <- vapply(ks,function(k) le_display(s,k)$label,""); unname(lab[match(cl,ks)])}

set_cluster_labels <- function(s,edits="",note="",column="cluster_label") {
  need(s,"clustered"); column <- le_check_column(s,column); ks <- unique(as.character(s$object$seurat_clusters))
  has_edits <- nzchar(trimws(edits %||% ""))
  e <- if(has_edits) le_parse_edits(edits) else stats::setNames(character(),character())
  unk <- setdiff(names(e),ks); if(length(unk)) stop(paste0("Unknown or repeated cluster in the edits: ",paste(unk,collapse=", "),"."))
  ch <- names(e)[vapply(names(e),function(k) !identical(e[[k]],le_current_label(s,k)),TRUE)]
  new_col <- !identical(column,"cluster_label") && (!column %in% names(s$object[[]]) || !identical(as.character(s$object[[column]][,1]),le_column_values(s)))
  if(!length(ch) && !new_col) stop("No label changed: every edit matches the current label.")
  note <- trimws(note %||% ""); if(nchar(note)>1000) stop("Choose a note of at most 1000 characters.")
  cl <- as.character(s$object$seurat_clusters); before <- vapply(ch,function(k) le_display(s,k)$label,"")
  for(k in ch) {
    prev <- le_display(s,k)$label; r <- s$cell_annotation$active[[k]]
    state <- if(!is.null(r) && !is.null(r$final_state)) r$final_state else "none"
    review <- list(proposal=list(proposal_id=paste0("manual_",k,"_",s$revision+1L),cell_type=e[[k]],candidate_id="manual",state=state,reference_epoch=s$reference$epoch),
      decision="manual_edit",plausibility="researcher",user_note=if(nzchar(note)) note else "Edited in the cluster label editor.",
      applied=TRUE,final_label=e[[k]],final_state=state,previous_label=prev,column=column,time=format(Sys.time(),tz="UTC",usetz=TRUE),revision=s$revision+1L)
    s$cell_annotation$reviews[[length(s$cell_annotation$reviews)+1L]] <- review
    s$cell_annotation$active[[k]] <- review
    p <- s$cell_annotation$proposals[[k]]; if(!is.null(p) && identical(p$status,"pending_context_review")) s$cell_annotation$proposals[[k]]$status <- "superseded_by_manual_edit"
    s <- annotate_cluster(s,k,e[[k]])
  }
  if(length(ch)) {
    s$object$annotation_state <- vapply(cl,function(k) {r <- s$cell_annotation$active[[k]]; if(is.null(r) || identical(r$final_state,"none") || is.null(r$final_state)) "Unassigned" else r$final_state},"",USE.NAMES=FALSE)
    s$object$annotation_status <- vapply(cl,function(k) le_status(s,k),"",USE.NAMES=FALSE)
  }
  # The named column holds every cell's cluster label as shown in the editor (saved label, else the provisional call).
  if(!identical(column,"cluster_label")) {
    s$object[[column]] <- le_column_values(s)
    s$cell_annotation$label_columns <- unique(c(le_column_owned(s),column))
  }
  s$cell_annotation$label_edits <- c(s$cell_annotation$label_edits,list(list(time=format(Sys.time(),tz="UTC",usetz=TRUE),clusters=ch,
    from=unname(before),to=unname(e[ch]),note=note,column=column)))
  s$narrative <- NULL; s
}

# Gene symbol that matches the request case-insensitively (PTPRC / Ptprc), or NA.
le_find_gene <- function(s,g) {f <- rownames(s$object); i <- match(toupper(g),toupper(f)); if(is.na(i)) NA_character_ else f[i]}

# ---- UI ----------------------------------------------------------------------------------------------------------------------
le_ui <- function() tagList(
  panel("Cluster labels: all clusters on one page",
    uiOutput("le_target"),
    div(class="inline-inputs",textInput("le_column","Save labels to metadata column (one value per cell)",value="",width="360px"),uiOutput("le_column_note")),
    uiOutput("le_editor"),
    div(class="inline-inputs",actionButton("le_fill_harm","Copy harmonized proposals into the boxes"),actionButton("le_reset","Reset boxes to current labels")),
    textInput("le_note","Note for the review history (optional)",placeholder="e.g. Ptprc-negative cluster relabelled as stromal",width="100%"),
    action("le_apply","Save label changes"),
    checkboxInput("le_all","Also save rows I did not change (confirms the provisional labels shown)",FALSE),uiOutput("le_msg"),
    subtitle="Current label is the saved label, or the provisional call (proposal, harmonized or scFlowGate) until one is saved. Type a new label in any row and press Save; each change is recorded with your note. The agent cannot use this."),
  panel("Final check: one gene across clusters",
    div(class="inline-inputs",selectizeInput("le_gene","Gene",choices=NULL,options=list(placeholder="Type a gene, e.g. Ptprc")),
      radioButtons("le_gene_style","Plot",c("Violin + cells as dots"="dots","Violin only"="basic"),inline=TRUE)),
    uiOutput("le_violin_src"),fig_output("le_violin",height=420),
    subtitle="Clusters are labelled with their current label. Example: Ptprc (CD45) separates immune from non-immune clusters; Epcam, Pecam1 or Col1a1 mark epithelial, endothelial and fibroblast cells."))

le_editor_html <- function(tab) {
  esc <- htmltools::htmlEscape
  rows <- lapply(seq_len(nrow(tab)),function(i) { r <- tab[i,]
    tags$tr(tags$td(tags$strong(r$cluster)),tags$td(format(r$n_cells,big.mark=",")),tags$td(r$current_label),
      tags$td(class="muted",r$harmonized),tags$td(class="muted",r$scflowgate),tags$td(tags$span(class=paste("le-status",gsub("[^a-z]+","-",tolower(r$status))),r$status)),
      tags$td(textInput(paste0("le_lab_",make.names(r$cluster)),NULL,value=r$current_label,width="100%")))})
  tags$div(class="le-wrap",tags$table(class="le-table",
    tags$thead(tags$tr(lapply(c("Cluster","Cells","Current label","Harmonized proposal","scFlowGate","Status","New label"),tags$th))),tags$tbody(rows)))
}
le_css <- function() tags$style(HTML("
.le-wrap{max-height:520px;overflow:auto;border:1px solid #dfe5ea;border-radius:6px;margin:6px 0 10px}
.le-table{width:100%;border-collapse:collapse;font-size:13px}
.le-table th{position:sticky;top:0;background:#f3f6f8;text-align:left;padding:6px 8px;border-bottom:1px solid #dfe5ea;z-index:1}
.le-table td{padding:4px 8px;border-bottom:1px solid #eef1f4;vertical-align:middle}
.le-table td .form-group{margin:0}.le-table td input{min-width:220px}
.le-table tr.le-changed td{background:#fff8e6}
.le-status{display:inline-block;padding:1px 7px;border-radius:9px;font-size:12px;background:#eef1f4;white-space:nowrap}
.le-status.proposed-awaiting-review-{background:#fff1d6}.le-status.human-reviewed,.le-status.edited-by-researcher{background:#e3f4dc}
.le-target{background:#eef6fb;border-left:0;border-radius:6px;padding:6px 10px;margin-bottom:4px}"))

# ---- server ------------------------------------------------------------------------------------------------------------------
le_bind <- function(input,output,session,s,busy,manual) {
  le_key <- reactive({x <- s(); if(!at_least(x,"clustered")) return(NULL)
    paste(x$revision,length(x$cell_annotation$reviews),nlevels(factor(x$object$seurat_clusters)),sep=":")})
  le_tab <- reactive({req(le_key()); le_table(s())})
  output$le_target <- renderUI({req(le_tab())
    tags$p(class="le-target",HTML(paste0("Each cell gets its cluster's label from the table (active clustering <code>seurat_clusters</code>, ",nrow(le_tab()),
      " clusters). Saving writes the column named below for all cells, and also updates <code>cluster_label</code>, which the UMAP, violin and report labels use. ",
      "Status and history go to <code>annotation_status</code> and the review ledger in 5 \u00b7 Decisions.")))})
  observeEvent(le_key(),{x <- s(); cur <- isolate(input$le_column); if(is.null(cur) || !nzchar(cur)) updateTextInput(session,"le_column",value=le_suggest_column(x))},ignoreNULL=TRUE)
  output$le_column_note <- renderUI({req(le_key()); x <- s(); c0 <- trimws(input$le_column %||% "")
    msg <- tryCatch({le_check_column(x,c0)
      if(c0 %in% le_column_owned(x)) list("muted",paste0("Exists (made by this editor): saving overwrites it."))
      else if(identical(c0,"cluster_label")) list("muted","Only cluster_label is written.")
      else list("muted",paste0("New column; suggested name ",le_suggest_column(x),". You can rename it."))},error=function(e) list("warn-note",conditionMessage(e)))
    tags$p(class=msg[[1]],style="margin:26px 0 0 4px",msg[[2]])})
  output$le_editor <- renderUI(le_editor_html(le_tab()))
  box_ids <- function(tab) paste0("le_lab_",make.names(tab$cluster))
  observeEvent(input$le_fill_harm,{tab <- le_tab(); n <- 0L
    for(i in seq_len(nrow(tab))) if(nzchar(tab$harmonized[i])) {updateTextInput(session,box_ids(tab)[i],value=tab$harmonized[i]); n <- n+1L}
    showNotification(if(n) paste("Copied",n,"harmonized proposals into the boxes. Nothing is saved until you press Save.") else "No harmonized labels yet: run Harmonize first.",type=if(n) "message" else "warning")})
  observeEvent(input$le_reset,{tab <- le_tab(); for(i in seq_len(nrow(tab))) updateTextInput(session,box_ids(tab)[i],value=tab$current_label[i])})
  observeEvent(input$le_apply,{
    req(!busy()); tab <- le_tab(); v <- vapply(box_ids(tab),function(id) trimws(input[[id]] %||% ""),"")
    if(any(!nzchar(v))) {output$le_msg <- renderUI(tags$p(class="warn-note","A label box is empty. Type a label (or Unassigned) before saving.")); return()}
    ch <- which(v!=tab$current_label | (isTRUE(input$le_all) & !tab$saved))
    col <- tryCatch(le_check_column(s(),input$le_column),error=function(e) {output$le_msg <- renderUI(tags$p(class="warn-note",conditionMessage(e))); NULL}); if(is.null(col)) return()
    edits <- if(length(ch)) paste(paste(tab$cluster[ch],"=",gsub("[\r\n]+"," ",v[ch])),collapse="\n") else "none"
    rev0 <- s()$revision
    nt <- trimws(input$le_note %||% ""); manual("set_cluster_labels",list(edits=edits,note=if(nzchar(nt)) nt else "none",column=col),"annotation")
    if(identical(s()$revision,rev0)) return()
    output$le_msg <- renderUI(tags$p(class="muted",paste0(if(length(ch)) paste0("Saved ",length(ch)," label change",if(length(ch)>1) "s" else "",": ",paste0("cluster ",tab$cluster[ch]," \u2192 ",v[ch],collapse="; "),". ") else "",
      if(!identical(col,"cluster_label")) paste0("Column ",col," now holds the label of every cell (",format(ncol(s()$object),big.mark=",")," cells).") else "")))
    updateTextInput(session,"le_note",value="")})
  observeEvent(le_key(),{x <- s(); g <- expr_genes(x); cur <- isolate(input$le_gene)
    sel <- if(!is.null(cur) && nzchar(cur) && cur %in% g) cur else {d <- le_find_gene(x,"PTPRC"); if(is.na(d)) g[1] else d}
    updateSelectizeInput(session,"le_gene",choices=g,selected=sel,server=TRUE)},ignoreNULL=TRUE)
  output$le_violin_src <- renderUI({req(le_key()); x <- s()
    tags$p(class="le-target",HTML(paste0("x axis: metadata column <code>seurat_clusters</code> (",htmltools::htmlEscape(sub("^seurat_clusters \\((.*)\\)$","\\1",fp_col_desc(x,"seurat_clusters"))),
      "). Cluster names in the key are the current labels (<code>cluster_label</code> where saved, otherwise the provisional call). Values: <code>",expr_assay(x),"</code> data layer.")))})
  le_n <- reactive({req(le_key()); length(unique(s()$object$seurat_clusters))})
  output$le_violin <- fig_render("le_violin",{req(le_key(),nzchar(input$le_gene %||% ""))
    expr_violin(s(),input$le_gene,style=input$le_gene_style %||% "dots",labels=TRUE)},
    size=function() expr_violin_size(1,le_n()))
}
