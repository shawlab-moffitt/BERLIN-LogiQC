# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Cell subsetting before (re)running the analysis: keep or remove cells by gene expression (e.g. CD3E or CD3D > 0)
# and/or metadata (e.g. sample in OTK1, OTW1; nCount_RNA > 1000; a cluster or annotation from an earlier run).
# The subset becomes a new dataset at the "loaded" stage built from the raw counts of the kept cells, so QC,
# normalization, clustering and everything after are rerun on it. The full dataset is kept so it can be restored.

# A rule is a list:
#   list(type="gene", genes=c("CD3E","CD3D"), logic="any"|"all"|"sum", op=">", value=0, scale="counts"|"lognorm")
#   list(type="meta", column="sample", op="in"|"not_in", levels=c(...))           (categorical)
#   list(type="meta", column="nCount_RNA", op=">"|">="|"<"|"<="|"=="|"!=", value=1000)  (numeric)
subset_ops <- c(">",">=","<","<=","==","!=")
subset_cmp <- function(x,op,v) switch(op,`>`=x>v,`>=`=x>=v,`<`=x<v,`<=`=x<=v,`==`=x==v,`!=`=x!=v,stop("Unknown operator: ",op))

subset_rule_mask <- function(obj,r) {
  if(identical(r$type,"gene")) {
    g <- r$genes[toupper(r$genes) %in% toupper(rownames(obj))]; g <- rownames(obj)[match(toupper(g),toupper(rownames(obj)))]
    miss <- setdiff(toupper(r$genes),toupper(g)); if(!length(g)) stop("None of these genes is in the data: ",paste(r$genes,collapse=", "))
    m <- SeuratObject::LayerData(obj,assay="RNA",layer="counts")[g,,drop=FALSE]
    if(identical(r$scale %||% "counts","lognorm")) {lib <- Matrix::colSums(SeuratObject::LayerData(obj,assay="RNA",layer="counts")); m <- log1p(t(t(m)/pmax(lib,1))*1e4)}
    m <- as.matrix(m); if(!(r$op %in% subset_ops)) stop("Operator must be one of ",paste(subset_ops,collapse=" "))
    logic <- r$logic %||% "any"
    out <- if(identical(logic,"sum")) subset_cmp(colSums(m),r$op,r$value) else {hit <- subset_cmp(m,r$op,r$value); if(identical(logic,"all")) colSums(hit)==nrow(hit) else colSums(hit)>0}
    out <- as.logical(out); attr(out,"missing") <- miss; return(out)
  }
  md <- obj[[]]; if(!r$column %in% names(md)) stop("Unknown metadata column: ",r$column); v <- md[[r$column]]
  if(r$op %in% c("in","not_in")) {if(!length(r$levels)) stop("Choose at least one value of ",r$column,".")
    hit <- as.character(v) %in% as.character(r$levels); hit[is.na(v)] <- FALSE; return(if(r$op=="in") hit else !hit & !is.na(v))}
  if(!is.numeric(v)) stop(r$column," is categorical: use 'is one of' / 'is not one of'.")
  out <- subset_cmp(v,r$op,as.numeric(r$value)); out[is.na(out)] <- FALSE; out
}
subset_rule_text <- function(r) {
  if(identical(r$type,"gene")) {gl <- paste(r$genes,collapse=", "); sc <- if(identical(r$scale,"lognorm")) " (log-normalized)" else " (UMI counts)"
    return(switch(r$logic %||% "any",any=paste0("any of ",gl," ",r$op," ",r$value,sc),all=paste0("all of ",gl," ",r$op," ",r$value,sc),
      sum=paste0("sum of ",gl," ",r$op," ",r$value,sc)))}
  if(r$op %in% c("in","not_in")) return(paste0(r$column,if(r$op=="in") " is one of " else " is not one of ",paste(utils::head(r$levels,12),collapse=", "),if(length(r$levels)>12) ", ..." else ""))
  paste(r$column,r$op,r$value)
}
subset_text <- function(rules,combine="all",mode="keep") {
  if(!length(rules)) return("no rule")
  paste0(if(mode=="keep") "Keep" else "Remove"," cells where ",paste(vapply(rules,subset_rule_text,""),collapse=if(combine=="all") " AND " else " OR "))}

# Which cells would be kept, with counts per sample-like column (no cell identifiers in the summary).
subset_preview <- function(s,rules,combine=c("all","any"),mode=c("keep","remove"),by=NULL) {
  need(s,"loaded"); combine <- match.arg(combine); mode <- match.arg(mode); obj <- s$object
  if(!length(rules)) stop("Add at least one rule.")
  masks <- lapply(rules,function(r) subset_rule_mask(obj,r)); miss <- unique(unlist(lapply(masks,attr,"missing")))
  hit <- Reduce(if(combine=="all") `&` else `|`,masks); keep <- if(mode=="keep") hit else !hit
  per_rule <- data.frame(rule=vapply(rules,subset_rule_text,""),cells_matching=vapply(masks,sum,0),pct=round(100*vapply(masks,mean,0),1))
  by <- by %||% subset_default_by(s)
  per_group <- if(!is.null(by) && by %in% names(obj[[]])) {g <- as.character(obj[[by]][,1])
    t0 <- table(g); t1 <- table(factor(g[keep],levels=names(t0)))
    data.frame(group=names(t0),cells_before=as.integer(t0),cells_kept=as.integer(t1),pct_kept=round(100*as.integer(t1)/as.integer(t0),1))} else NULL
  list(keep=keep,n_before=ncol(obj),n_kept=sum(keep),per_rule=per_rule,per_group=per_group,by=by,missing_genes=miss,text=subset_text(rules,combine,mode))
}
subset_default_by <- function(s) {md <- s$object[[]]
  for(k in c(s$qc_config$group_field,s$condition$design$replicate_field,"sample","orig.ident","sample_id")) if(length(k) && nzchar(k %||% "") && k %in% names(md) && length(unique(md[[k]]))<=200) return(k)
  NULL}

# Apply: a new dataset at the "loaded" stage from the raw counts of the kept cells; study context, QC settings,
# comparison design and the full dataset (for restore) are carried over. Cluster and annotation labels from an
# earlier run are kept as prev_* metadata columns so they can still be used.
subset_apply <- function(s,rules,combine="all",mode="keep",min_cells=20) {
  p <- subset_preview(s,rules,combine,mode)
  if(p$n_kept<min_cells) stop("Only ",p$n_kept," cells would remain (at least ",min_cells," needed).")
  if(p$n_kept==p$n_before) stop("The rules keep every cell; nothing to subset.")
  obj <- s$object; cells <- colnames(obj)[p$keep]
  src <- if(!is.null(s$raw) && all(cells %in% colnames(s$raw))) s$raw else obj
  counts <- SeuratObject::LayerData(src,assay="RNA",layer="counts")[,cells,drop=FALSE]
  md <- obj[[]][cells,,drop=FALSE]
  keep_prev <- intersect(c("seurat_clusters","cluster_label","harmonized_label","harmonized_program","final_cell_type","final_identity_program","functional_program","Phase"),names(md))
  for(k in keep_prev) md[[paste0("prev_",k)]] <- as.character(md[[k]])
  ns <- load_counts(s,counts,paste0(s$source %||% "data"," \u00b7 subset (",format(length(cells),big.mark=",")," cells)"),md)
  ns$report_figs <- s$report_figs; ns$rf_counter <- s$rf_counter
  for(k in c("playbook","cell_annotation","qc_config","upload_name","loaded_at","expr_values","reports")) if(!is.null(s[[k]])) ns[[k]] <- s[[k]]
  if(!is.null(s$condition$design)) {ns$condition$design <- s$condition$design; ns$condition$design_confirmed <- s$condition$design_confirmed}
  if(!is.null(s$qc_config$group_field) && nzchar(s$qc_config$group_field) && !s$qc_config$group_field %in% names(ns$object[[]])) ns$qc_config$group_field <- ""
  hist <- c(s$subset$history %||% list(),list(list(text=p$text,rules=rules,combine=combine,mode=mode,n_before=p$n_before,n_kept=p$n_kept,
    stage_before=s$stage,time=format(Sys.time(),"%Y-%m-%d %H:%M"))))
  ns$subset <- list(full=s$subset$full %||% list(object=s$raw %||% s$object,source=s$source,n=ncol(s$raw %||% s$object)),history=hist,
    text=paste(vapply(hist,`[[`,"","text"),collapse="; then "),n_kept=p$n_kept,n_full=ncol(s$subset$full$object %||% s$raw %||% s$object))
  ns
}
subset_restore <- function(s) {f <- s$subset$full; if(is.null(f)) stop("No subset to undo.")
  counts <- SeuratObject::LayerData(f$object,assay="RNA",layer="counts")
  ns <- load_counts(s,counts,f$source %||% "data",f$object[[]])
  ns$report_figs <- s$report_figs; ns$rf_counter <- s$rf_counter
  for(k in c("playbook","cell_annotation","qc_config","upload_name","loaded_at","expr_values")) if(!is.null(s[[k]])) ns[[k]] <- s[[k]]
  if(!is.null(s$condition$design)) {ns$condition$design <- s$condition$design; ns$condition$design_confirmed <- s$condition$design_confirmed}
  ns}
subset_summary <- function(s) {z <- s$subset; if(is.null(z)) return(NULL)
  list(applied=z$text,cells_kept=z$n_kept,cells_full_dataset=z$n_full,steps=lapply(z$history,function(h) h[c("text","n_before","n_kept","stage_before","time")]))}

# ---- UI ----
subset_ui <- function() tags$details(tags$summary("Subset cells (optional)"),
  tags$small(class="muted","Keep or remove cells by gene expression (e.g. CD3E or CD3D > 0) or metadata before running the analysis."),
  actionButton("subset_open","Open subset builder",class="btn-default wide"),uiOutput("subset_side"))

subset_modal <- function(s) {md <- s$object[[]]; cols <- names(md); num <- cols[vapply(md,is.numeric,TRUE)]
  cat_cols <- cols[vapply(cols,function(k) !is.numeric(md[[k]]) && length(unique(md[[k]]))<=500,TRUE)]
  genes_rule <- function(i) div(class="subset-rule",tags$b(paste("Gene rule",i)),
    div(class="inline-inputs",checkboxInput(paste0("sub_g",i,"_on"),"Use",i==1),
      selectizeInput(paste0("sub_g",i,"_genes"),"Genes",choices=NULL,multiple=TRUE,width="300px",options=list(placeholder="e.g. CD3E, CD3D",plugins=list("remove_button"))),
      selectInput(paste0("sub_g",i,"_logic"),"Combine genes",c("Any gene"="any","All genes"="all","Sum of genes"="sum"),width="140px"),
      selectInput(paste0("sub_g",i,"_op"),"Operator",subset_ops,width="90px"),
      numericInput(paste0("sub_g",i,"_val"),"Value",0,width="90px"),
      selectInput(paste0("sub_g",i,"_scale"),"Scale",c("UMI counts"="counts","Log-normalized"="lognorm"),width="140px")))
  meta_rule <- function(i) div(class="subset-rule",tags$b(paste("Metadata rule",i)),
    div(class="inline-inputs",checkboxInput(paste0("sub_m",i,"_on"),"Use",FALSE),
      selectInput(paste0("sub_m",i,"_col"),"Column",c("(choose)"="",cols),width="220px"),uiOutput(paste0("sub_m",i,"_ui"))))
  modalDialog(title="Subset cells",size="l",easyClose=FALSE,
    tags$p(class="muted",paste0("Current dataset: ",format(ncol(s$object),big.mark=",")," cells. The subset becomes a new dataset from the raw counts of the kept cells; ",
      "QC, normalization, clustering and all later steps are rerun on it. The full dataset is kept and can be restored.")),
    div(class="inline-inputs",radioButtons("sub_mode","Action",c("Keep matching cells"="keep","Remove matching cells"="remove"),inline=TRUE),
      radioButtons("sub_combine","Combine rules",c("All rules (AND)"="all","Any rule (OR)"="any"),inline=TRUE)),
    genes_rule(1),genes_rule(2),meta_rule(1),meta_rule(2),
    actionButton("sub_preview","Preview",class="btn-default"),uiOutput("sub_preview_out"),
    footer=tagList(modalButton("Cancel"),actionButton("sub_apply","Apply subset",class="btn-primary")))}

subset_server <- function(input,output,session,s,manual) {
  meta_cols <- reactive({req(at_least(s(),"loaded")); s()$object[[]]})
  observeEvent(input$subset_open,{if(!at_least(s(),"loaded")) {showNotification("Load a dataset first.",type="warning"); return()}
    showModal(subset_modal(s())); g <- rownames(s()$object)
    for(i in 1:2) updateSelectizeInput(session,paste0("sub_g",i,"_genes"),choices=g,server=TRUE)})
  for(i in 1:2) local({i <- i
    output[[paste0("sub_m",i,"_ui")]] <- renderUI({col <- input[[paste0("sub_m",i,"_col")]]; req(nzchar(col %||% "")); md <- meta_cols(); v <- md[[col]]
      if(is.numeric(v)) div(class="inline-inputs",selectInput(paste0("sub_m",i,"_op"),"Operator",subset_ops,width="90px"),
        numericInput(paste0("sub_m",i,"_val"),paste0("Value (median ",signif(stats::median(v,na.rm=TRUE),3),")"),signif(stats::median(v,na.rm=TRUE),3),width="160px"))
      else {lv <- sort(unique(as.character(stats::na.omit(v)))); n <- table(as.character(v))[lv]
        div(class="inline-inputs",selectInput(paste0("sub_m",i,"_op"),"Operator",c("is one of"="in","is not one of"="not_in"),width="140px"),
          selectizeInput(paste0("sub_m",i,"_lv"),"Values",stats::setNames(lv,paste0(lv," (",n," cells)")),multiple=TRUE,width="360px",options=list(plugins=list("remove_button"))))}})})
  rules <- function() {r <- list()
    for(i in 1:2) if(isTRUE(input[[paste0("sub_g",i,"_on")]]) && length(input[[paste0("sub_g",i,"_genes")]]))
      r[[length(r)+1]] <- list(type="gene",genes=input[[paste0("sub_g",i,"_genes")]],logic=input[[paste0("sub_g",i,"_logic")]],op=input[[paste0("sub_g",i,"_op")]],
        value=as.numeric(input[[paste0("sub_g",i,"_val")]] %||% 0),scale=input[[paste0("sub_g",i,"_scale")]])
    for(i in 1:2) if(isTRUE(input[[paste0("sub_m",i,"_on")]]) && nzchar(input[[paste0("sub_m",i,"_col")]] %||% "")) {op <- input[[paste0("sub_m",i,"_op")]] %||% "in"
      r[[length(r)+1]] <- if(op %in% c("in","not_in")) list(type="meta",column=input[[paste0("sub_m",i,"_col")]],op=op,levels=input[[paste0("sub_m",i,"_lv")]])
        else list(type="meta",column=input[[paste0("sub_m",i,"_col")]],op=op,value=as.numeric(input[[paste0("sub_m",i,"_val")]]))}
    r}
  prev <- reactiveVal(NULL)
  observeEvent(input$sub_preview,prev(tryCatch(subset_preview(s(),rules(),input$sub_combine %||% "all",input$sub_mode %||% "keep"),error=function(e) list(error=conditionMessage(e)))))
  output$sub_preview_out <- renderUI({p <- prev(); if(is.null(p)) return(NULL)
    if(!is.null(p$error)) return(div(class="empty-note",p$error))
    div(class="subset-preview",tags$p(tags$b(p$text)),tags$p(sprintf("%s of %s cells would remain (%.1f%%).",format(p$n_kept,big.mark=","),format(p$n_before,big.mark=","),100*p$n_kept/p$n_before)),
      if(length(p$missing_genes)) tags$p(class="muted",paste("Not in the data:",paste(p$missing_genes,collapse=", "))),
      HTML(html_table(stats::setNames(p$per_rule,c("Rule","Cells matching","% of cells")))),
      if(!is.null(p$per_group)) tagList(tags$p(class="muted",paste("Per",p$by)),HTML(html_table(stats::setNames(p$per_group,c(p$by,"Cells before","Cells kept","% kept"))))))})
  observeEvent(input$sub_apply,{r <- rules(); if(!length(r)) {prev(list(error="Turn on at least one rule.")); return()}
    pv <- tryCatch(subset_preview(s(),r,input$sub_combine,input$sub_mode),error=function(e) list(error=conditionMessage(e)))
    if(!is.null(pv$error)) {prev(pv); return()}
    st <- s()$stage
    rev0 <- s()$revision; manual("subset_cells",list(rules=as.character(json(r)),combine=input$sub_combine,mode=input$sub_mode),"playbook")
    if(!identical(s()$revision,rev0) && !is.null(s()$subset)) {removeModal(); prev(NULL)
      showNotification(paste0("Subset applied: ",format(pv$n_kept,big.mark=",")," cells. ",if(st!="loaded") "The analysis restarts from QC on the subset." else "Continue with QC."),type="message",duration=8)}})
  output$subset_side <- renderUI({z <- s()$subset; if(is.null(z)) return(NULL)
    div(class="note",tags$small(paste0("Subset: ",z$text," (",format(z$n_kept,big.mark=",")," of ",format(z$n_full,big.mark=",")," cells)")),
      actionLink("subset_restore","Restore all cells"))})
  observeEvent(input$subset_restore,showModal(modalDialog(title="Restore all cells?","This reloads the full dataset and discards the analysis of the subset.",
    footer=tagList(modalButton("Cancel"),actionButton("subset_restore_ok","Restore",class="btn-primary")))))
  observeEvent(input$subset_restore_ok,{removeModal(); manual("restore_all_cells",list(),"playbook")})
}

subset_parse_rules <- function(x) {r <- jsonlite::fromJSON(x,simplifyVector=TRUE,simplifyDataFrame=FALSE,simplifyMatrix=FALSE)
  if(!is.null(r$type)) r <- list(r)   # a single rule object
  lapply(r,function(z) {z$genes <- unlist(z$genes); z$levels <- unlist(z$levels); z})}
