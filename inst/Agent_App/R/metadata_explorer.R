# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Metadata explorer: browse and search the per-cell table, save filtered cells as a named subset, summarize columns,
# and test whether categories or values are enriched between groups.
#
# Saved subsets become groupings ("subset name" vs "Other") usable in the Condition comparison and violin plots,
# and can restrict summaries and tests. Cell barcodes stay on this computer: the agent only sees subset names and sizes.
#
# Enrichment:
#   categorical feature (e.g. cluster) across groups (e.g. condition): observed vs expected counts, Fisher's exact test
#   one-vs-rest per group and category (odds ratio, BH), and a chi-square test of independence. Cell-level tests treat
#   cells as independent, so with a replicate column the app also tests per-replicate proportions (arcsine-square-root,
#   t-test for 2 groups, one-way ANOVA for more), which is the appropriate test when replicates exist.
#   numeric feature (e.g. a QC metric or score): per-group summaries, Kruskal-Wallis, and each group vs the rest (Wilcoxon, BH).

meta_frame <- function(s) {
  need(s,"loaded"); m <- s$object[[]]
  drop <- grepl("^berlin_|^cmp_cond$|^integration_batch$|^unint_snn_res",names(m))
  m <- m[,!drop,drop=FALSE]
  if(at_least(s,"clustered")) {cl <- as.character(m$seurat_clusters); ids <- unique(cl)
    idn <- setNames(vapply(ids,function(k) cl_identity(s,k),""),ids); m$identity <- unname(idn[cl])
    m <- m[,c("seurat_clusters","identity",setdiff(names(m),c("seurat_clusters","identity"))),drop=FALSE]}
  m
}
meta_is_categorical <- function(v) is.character(v) || is.factor(v) || is.logical(v) || (is.numeric(v) && all(abs(v-round(v))<1e-8,na.rm=TRUE) && length(unique(v))<=20)
meta_columns <- function(s,type=c("all","categorical","numeric"),max_levels=200) {
  type <- match.arg(type); m <- meta_frame(s)
  cat <- vapply(m,meta_is_categorical,TRUE); lv <- vapply(m,function(v) length(unique(v[!is.na(v)])),0)
  switch(type,all=names(m),categorical=names(m)[cat & lv>=1 & lv<=max_levels],numeric=names(m)[!cat & vapply(m,is.numeric,TRUE)])
}
meta_default_columns <- function(s) {
  f <- meta_columns(s); pri <- c("seurat_clusters","identity",s$condition$design$condition_field,s$condition$design$replicate_field,
    s$playbook$context$condition_field,s$playbook$context$donor_field,"orig.ident","sample","condition","nCount_RNA","nFeature_RNA","percent.mt","Phase")
  head(unique(c(intersect(pri,f),head(setdiff(f,grep("_snn_res\\.",f,value=TRUE)),6))),10)
}

# Cells of the active analysis that belong to a saved subset, or all cells.
meta_cells <- function(s,subset="all") {
  if(identical(subset,"all")) return(colnames(s$object))
  g <- s$condition$groupings[[subset]]; if(is.null(g) || !identical(g$source,"subset")) stop("Unknown subset; save it in the Metadata tab first.")
  intersect(g$cells,colnames(s$object))
}

# Save cells (from the filtered table) as a named subset; stored as a grouping: name vs other.
meta_save_subset <- function(s,name,cells,description="",other="Other") {
  need(s,"loaded"); name <- trimws(name)
  if(!grepl("^[A-Za-z][A-Za-z0-9 _.-]{0,39}$",name)) stop("Choose a subset name of 1-40 letters, digits, spaces, '_', '.' or '-', starting with a letter.")
  cells <- intersect(unique(as.character(cells)),colnames(s$object))
  if(length(cells)<3) stop("The subset needs at least 3 cells; loosen the table filters.")
  s$condition$groupings[[name]] <- list(source="subset",cells=cells,label=name,other=if(nzchar(trimws(other))) trimws(other) else "Other",
    description=substr(description,1,500),n=length(cells),map=setNames(name,name),unmapped=ncol(s$object)-length(cells),created=format(Sys.time(),tz="UTC",usetz=TRUE))
  s$condition$composition <- NULL
  s
}
meta_subsets <- function(s) Filter(function(g) identical(g$source,"subset"),s$condition$groupings)

meta_summary <- function(s,column,by="none",subset="all") {
  m <- meta_frame(s); m <- m[rownames(m) %in% meta_cells(s,subset),,drop=FALSE]
  if(!column %in% names(m)) stop("Choose a metadata column.")
  if(!identical(by,"none") && !by %in% names(m)) stop("Choose a grouping column or none.")
  v <- m[[column]]; g <- if(identical(by,"none")) rep("All cells",nrow(m)) else as.character(m[[by]])
  if(meta_is_categorical(v)) {
    v <- as.character(v); v[is.na(v)] <- "(missing)"; tb <- table(group=g,value=v)
    d <- as.data.frame(tb,stringsAsFactors=FALSE); names(d)[3] <- "cells"; d <- d[d$cells>0 | identical(by,"none"),]
    d$pct_of_group <- round(100*d$cells/as.numeric(rowSums(tb)[d$group]),2); d$pct_of_value <- round(100*d$cells/as.numeric(colSums(tb)[d$value]),2)
    d <- d[order(d$group,-d$cells),]; names(d)[1:2] <- c(if(identical(by,"none")) "group" else by,column)
    list(type="categorical",column=column,by=by,table=d,n=nrow(m))
  } else {
    d <- do.call(rbind,lapply(split(v,g),function(x) {x<-x[!is.na(x)]; data.frame(cells=length(x),mean=signif(mean(x),4),sd=signif(stats::sd(x),4),
      min=signif(min(x),4),q25=signif(stats::quantile(x,.25),4),median=signif(stats::median(x),4),q75=signif(stats::quantile(x,.75),4),max=signif(max(x),4))}))
    d <- data.frame(group=rownames(d),d,row.names=NULL,check.names=FALSE); names(d)[1] <- if(identical(by,"none")) "group" else by
    list(type="numeric",column=column,by=by,table=d,n=nrow(m),values=v,groups=g)
  }
}
meta_summary_plot <- function(z) {
  if(z$type=="categorical") {d <- z$table; names(d)[1:2] <- c("g","v"); nv <- length(unique(d$v))
    p <- ggplot2::ggplot(d,ggplot2::aes(x=g,y=pct_of_group,fill=v))+ggplot2::geom_col(width=.8,colour="white",linewidth=.2)+
      ggplot2::scale_fill_manual(values=cmp_palette(nv))+ggplot2::labs(x=if(identical(z$by,"none")) NULL else z$by,y="% of cells",fill=z$column)
    if(nv>25) p <- p+ggplot2::theme(legend.position="none")
  } else {df <- data.frame(g=z$groups,v=z$values)
    p <- ggplot2::ggplot(df,ggplot2::aes(x=g,y=v,fill=g))+ggplot2::geom_violin(scale="width",colour=NA,alpha=.7)+ggplot2::geom_boxplot(width=.15,outlier.size=.3,fill="white")+
      ggplot2::scale_fill_manual(values=cmp_palette(length(unique(df$g))),guide="none")+ggplot2::labs(x=if(identical(z$by,"none")) NULL else z$by,y=z$column)}
  p+ggplot2::theme_classic(base_size=12)+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45,hjust=1))
}

meta_enrichment <- function(s,groups,feature,replicate="none",subset="all") {
  m <- meta_frame(s); m <- m[rownames(m) %in% meta_cells(s,subset),,drop=FALSE]
  for(k in c(groups,feature)) if(!k %in% names(m)) stop("Choose metadata columns for the groups and the feature.")
  if(identical(groups,feature)) stop("Choose two different columns for the groups and the feature.")
  g <- as.character(m[[groups]]); keep <- !is.na(g); v <- m[[feature]]
  if(!meta_is_categorical(m[[groups]]) || length(unique(g[keep]))<2 || length(unique(g[keep]))>60) stop("The groups column must be categorical with 2-60 groups.")
  out <- list(groups=groups,feature=feature,replicate=replicate,subset=subset,cells=sum(keep))
  if(meta_is_categorical(v)) {
    v <- as.character(v); keep <- keep & !is.na(v); g <- g[keep]; v <- v[keep]
    if(length(unique(v))>60) stop("The feature column has more than 60 categories; choose a coarser column.")
    tb <- table(g,v); N <- sum(tb); rs <- rowSums(tb); cs <- colSums(tb)
    rows <- expand.grid(group=rownames(tb),value=colnames(tb),stringsAsFactors=FALSE)
    rows$cells <- as.integer(tb[cbind(rows$group,rows$value)]); rows$expected <- round(as.numeric(rs[rows$group])*as.numeric(cs[rows$value])/N,1)
    rows$obs_over_expected <- round(rows$cells/pmax(rows$expected,1e-9),3)
    rows$pct_of_group <- round(100*rows$cells/as.numeric(rs[rows$group]),2)
    ft <- lapply(seq_len(nrow(rows)),function(i) {a<-rows$cells[i];b<-as.numeric(rs[rows$group[i]])-a;c<-as.numeric(cs[rows$value[i]])-a;d<-N-a-b-c
      f<-stats::fisher.test(matrix(c(a,b,c,d),2)); c(or=unname(f$estimate),p=f$p.value)})
    rows$odds_ratio <- signif(vapply(ft,function(x) x[["or"]],0),4); rows$p_value <- vapply(ft,function(x) x[["p"]],0)
    rows$fdr <- stats::p.adjust(rows$p_value,"BH"); rows <- rows[order(rows$p_value),]; names(rows)[1:2] <- c(groups,feature)
    chi <- suppressWarnings(stats::chisq.test(tb)); out$type <- "categorical"; out$cell_level <- rows
    out$chi_square <- list(statistic=round(unname(chi$statistic),2),df=unname(chi$parameter),p_value=chi$p.value)
    out$caveat <- "Cell-level tests treat cells as independent; cells from one animal or donor are not, so p-values are optimistic. Prefer the replicate-level test when replicates exist."
    if(!identical(replicate,"none")) {
      if(!replicate %in% names(m)) stop("Replicate column not found.")
      r <- as.character(m[[replicate]])[keep]
      const <- function(a) all(tapply(a,r,function(z) length(unique(z))==1))
      # The replicate-level variable is the one that is constant within each replicate (e.g. condition); the other is tested per replicate.
      if(const(g)) {rv <- g; cv <- v; rv_name <- groups; cv_name <- feature} else if(const(v)) {rv <- v; cv <- g; rv_name <- feature; cv_name <- groups}
      else stop("Neither column is constant within each replicate; a replicate-level test needs one (e.g. condition per mouse).")
      pr <- as.data.frame.matrix(table(r,cv)); pr <- pr/rowSums(pr); rg <- tapply(rv,r,function(z) z[1])[rownames(pr)]
      nrep <- table(rg)
      rep_tab <- do.call(rbind,lapply(colnames(pr),function(k) {p<-pr[[k]]; means<-tapply(p,rg,mean)
        pv <- if(length(nrep)>=2 && all(nrep>=2)) tryCatch(if(length(nrep)==2) stats::t.test(asin(sqrt(p))~rg)$p.value else stats::anova(stats::lm(asin(sqrt(p))~rg))[1,"Pr(>F)"],error=function(e) NA_real_) else NA_real_
        data.frame(category=k,t(round(means,4)),p_value=pv,check.names=FALSE,stringsAsFactors=FALSE)}))
      names(rep_tab)[1] <- cv_name; names(rep_tab)[2:(1+length(nrep))] <- paste0("mean_prop_",names(nrep))
      rep_tab$fdr <- stats::p.adjust(rep_tab$p_value,"BH"); rep_tab <- rep_tab[order(rep_tab$p_value,na.last=TRUE),]
      out$replicate_level <- rep_tab; out$replicates_per_group <- as.list(nrep)
      out$replicate_note <- paste0("Proportion of each '",cv_name,"' category per replicate, compared between '",rv_name,"' groups (",
        if(length(nrep)==2) "t-test" else "one-way ANOVA"," on arcsine-square-root proportions, BH).",if(any(nrep<2)) " Fewer than 2 replicates in a group: no test." else "")
    }
  } else {
    v <- suppressWarnings(as.numeric(v)); keep <- keep & !is.na(v); g <- g[keep]; v <- v[keep]
    rows <- do.call(rbind,lapply(sort(unique(g)),function(k) {a<-v[g==k];b<-v[g!=k]; w<-tryCatch(stats::wilcox.test(a,b,exact=FALSE)$p.value,error=function(e) NA_real_)
      data.frame(group=k,cells=length(a),median=signif(stats::median(a),4),median_rest=signif(stats::median(b),4),mean=signif(mean(a),4),
        difference_in_median=signif(stats::median(a)-stats::median(b),4),p_value=w,stringsAsFactors=FALSE)}))
    rows$fdr <- stats::p.adjust(rows$p_value,"BH"); rows <- rows[order(rows$p_value),]; names(rows)[1] <- groups
    out$type <- "numeric"; out$cell_level <- rows
    out$kruskal <- list(p_value=tryCatch(stats::kruskal.test(v,factor(g))$p.value,error=function(e) NA_real_))
    out$caveat <- "Wilcoxon each group vs the rest, cell level: cells from one animal or donor are not independent, so p-values are optimistic."
    out$values <- v; out$group_values <- g
  }
  out
}

meta_enrichment_plot <- function(z) {
  if(z$type=="categorical") {d <- z$cell_level; names(d)[1:2] <- c("g","v")
    d$l2 <- pmax(pmin(log2(pmax(d$obs_over_expected,1e-3)),3),-3); d$star <- ifelse(d$fdr<0.001,"***",ifelse(d$fdr<0.01,"**",ifelse(d$fdr<0.05,"*","")))
    lv <- unique(d$v); lv <- lv[order(suppressWarnings(as.numeric(lv)),lv)]; d$v <- factor(d$v,levels=lv)
    ggplot2::ggplot(d,ggplot2::aes(x=v,y=g,fill=l2))+ggplot2::geom_tile(colour="white")+
      ggplot2::geom_text(ggplot2::aes(label=paste0(cells,star)),size=3)+
      ggplot2::scale_fill_gradient2(low="#2E86C1",mid="#F7F7F7",high="#C0392B",midpoint=0,limits=c(-3,3),name="log2 obs / exp")+
      ggplot2::labs(x=z$feature,y=z$groups,caption="Numbers: cells; * FDR < 0.05, ** < 0.01, *** < 0.001 (cell-level Fisher, one vs rest).")+
      ggplot2::theme_minimal(base_size=12)+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45,hjust=1),panel.grid=ggplot2::element_blank())
  } else meta_summary_plot(list(type="numeric",values=z$values,groups=z$group_values,column=z$feature,by=z$groups))
}

# Aggregate-only result for the agent (no barcodes, no per-cell values).
meta_enrichment_agent <- function(z) {z$values <- NULL; z$group_values <- NULL; z$cell_level <- head(z$cell_level,60); z}
meta_agent_columns <- function(s) {m <- meta_frame(s)
  data.frame(column=names(m),type=ifelse(vapply(m,meta_is_categorical,TRUE),"categorical","numeric"),
    distinct_values=vapply(m,function(v) length(unique(v[!is.na(v)])),0L),missing=vapply(m,function(v) sum(is.na(v)),0L),stringsAsFactors=FALSE,row.names=NULL)}

metadata_ui <- function() tabPanel("Metadata",value="metadata",
  panel("1 · Browse and search cells",
    div(class="inline-inputs",uiOutput("meta_cols_ui"),uiOutput("meta_scope_ui")),
    tags$p(class="muted","Type in the search box, or use the filter under each column header (drop-down lists for categories, sliders for numbers). The count and summaries below follow the filtered rows."),
    uiOutput("meta_count"),DTOutput("meta_table"),
    div(class="inline-inputs",textInput("meta_subset_name","Save filtered cells as subset","My subset"),textInput("meta_subset_other","Label for all other cells","Other"),
      action("meta_subset_save","Save subset"),downloadButton("meta_filtered_csv","Filtered rows CSV"),downloadButton("meta_filtered_rds","Filtered cells RDS")),
    DTOutput("meta_subsets"),
    subtitle="Saved subsets can restrict the summaries and tests here, and are groupings (subset vs other) in the Condition comparison tab. Barcodes stay on this computer."),
  panel("2 · Summarize a column",
    div(class="inline-inputs",uiOutput("meta_sum_col_ui"),uiOutput("meta_sum_by_ui"),action("meta_sum_run","Summarize")),
    fig_output("meta_sum_plot",height=380),DTOutput("meta_sum_table"),downloadButton("meta_sum_csv","Summary CSV")),
  panel("3 · Test for enrichment",
    div(class="inline-inputs",uiOutput("meta_enr_groups_ui"),uiOutput("meta_enr_feature_ui"),uiOutput("meta_enr_rep_ui"),action("meta_enr_run","Test")),
    uiOutput("meta_enr_summary"),fig_output("meta_enr_plot",height=420),
    tags$h4("Replicate-level test"),uiOutput("meta_enr_rep_note"),DTOutput("meta_enr_rep_table"),
    tags$h4("Cell-level test"),DTOutput("meta_enr_table"),downloadButton("meta_enr_csv","Results CSV"),
    subtitle=paste("Categorical feature (e.g. cluster) across groups (e.g. condition): observed vs expected cells, Fisher's exact test one-vs-rest and a chi-square test.",
      "Numeric feature (e.g. a QC metric): each group vs the rest (Wilcoxon) and Kruskal-Wallis. Give the replicate column (mouse, donor, sample) for a test at replicate level, which is the one to report when replicates exist.")))

metadata_bind <- function(input,output,session,s,busy,notify_error,dt) {
  sel <- function(id,choices,default) {cur<-isolate(input[[id]]); if(!is.null(cur) && all(cur %in% choices)) cur else default}
  scope <- reactive(input$meta_scope %||% "all")
  output$meta_cols_ui <- renderUI({req(at_least(s(),"loaded")); f<-meta_columns(s())
    selectizeInput("meta_cols","Columns shown",choices=f,selected=sel("meta_cols",f,meta_default_columns(s())),multiple=TRUE,options=list(plugins=list("remove_button")))})
  output$meta_scope_ui <- renderUI({req(at_least(s(),"loaded")); sb<-names(meta_subsets(s())) %||% character()
    selectInput("meta_scope","Cells",choices=c("All cells"="all",labelled(sb,paste0("Subset: ",sb))),selected=sel("meta_scope",c("all",sb),"all"))})
  # The table data: chosen columns, categories as factors so DT offers drop-down filters.
  meta_view <- reactive({req(at_least(s(),"loaded"),length(input$meta_cols)); m<-meta_frame(s())
    m<-m[rownames(m) %in% meta_cells(s(),scope()),intersect(input$meta_cols,names(m)),drop=FALSE]
    for(k in names(m)) if(meta_is_categorical(m[[k]]) && length(unique(m[[k]]))<=200) m[[k]]<-factor(as.character(m[[k]])) else if(is.numeric(m[[k]])) m[[k]]<-signif(m[[k]],4)
    data.frame(cell=rownames(m),m,check.names=FALSE,stringsAsFactors=FALSE,row.names=NULL)})
  output$meta_table <- DT::renderDT(DT::datatable(meta_view(),rownames=FALSE,filter="top",escape=TRUE,
    options=list(pageLength=10,scrollX=TRUE,autoWidth=TRUE,search=list(regex=FALSE,caseInsensitive=TRUE))),server=TRUE)
  filtered_cells <- reactive({v<-meta_view(); i<-input$meta_table_rows_all; if(is.null(i)) v$cell else v$cell[i]})
  filter_text <- reactive({v<-meta_view(); f<-as.character(unlist(input$meta_table_search_columns)); g<-input$meta_table_search
    k<-which(!is.na(f) & nzchar(trimws(f)) & seq_along(f)<=ncol(v))
    pretty<-gsub('^\\[|\\]$|"','',f); pretty<-gsub(",",", ",gsub(" \\.\\.\\. ","–",pretty))
    parts<-c(if(length(k)) paste0(names(v)[k],": ",pretty[k]),if(length(g)==1 && !is.na(g) && nzchar(trimws(g))) paste0("search: ",g))
    if(length(parts)) paste(parts,collapse="; ") else "no filter"})
  output$meta_count <- renderUI({n<-length(filtered_cells()); tags$p(tags$strong(format(n,big.mark=","))," of ",format(nrow(meta_view()),big.mark=","),
    " cells match (",filter_text(),").")})
  observeEvent(input$meta_subset_save,{req(!busy())
    tryCatch({ns<-meta_save_subset(s(),input$meta_subset_name,filtered_cells(),filter_text(),input$meta_subset_other %||% "Other")
      ns$revision<-ns$revision+1L; s(audit_event(ns,"save_cell_subset",list(name=input$meta_subset_name,cells=length(filtered_cells()),filter=filter_text()),"OK","manual"))
      showNotification(paste0("Saved '",input$meta_subset_name,"' (",length(filtered_cells())," cells)."),type="message")},error=notify_error)})
  output$meta_subsets <- renderDT({g<-meta_subsets(s()); if(!length(g)) return(dt(data.frame()))
    dt(do.call(rbind,lapply(names(g),function(n) data.frame(subset=n,cells=sum(g[[n]]$cells %in% colnames(s()$object)),other_cells_labelled=g[[n]]$other,filter=g[[n]]$description,saved=g[[n]]$created))))})
  output$meta_filtered_csv <- downloadHandler(function() dl_name("metadata_filtered_cells",ext="csv"),function(file) {
    v<-meta_view(); m<-meta_frame(s()); write.csv(data.frame(cell=filtered_cells(),m[filtered_cells(),,drop=FALSE],check.names=FALSE),file,row.names=FALSE)})
  output$meta_filtered_rds <- downloadHandler(function() dl_name("Seurat_filtered_cells",ext="rds"),function(file) {
    cells<-filtered_cells(); if(length(cells)<3) stop("Too few cells."); saveRDS(subset(be_export(s()),cells=cells),file)})
  # Summaries
  output$meta_sum_col_ui <- renderUI({req(at_least(s(),"loaded")); f<-meta_columns(s()); selectInput("meta_sum_col","Column",choices=f,selected=sel("meta_sum_col",f,f[1]))})
  output$meta_sum_by_ui <- renderUI({req(at_least(s(),"loaded")); f<-meta_columns(s(),"categorical",60); selectInput("meta_sum_by","Split by",choices=c("None"="none",f),selected=sel("meta_sum_by",c("none",f),"none"))})
  meta_sum <- reactiveVal(NULL)
  observeEvent(input$meta_sum_run,{req(input$meta_sum_col); tryCatch(meta_sum(meta_summary(s(),input$meta_sum_col,input$meta_sum_by %||% "none",scope())),error=notify_error)})
  output$meta_sum_plot <- fig_render("meta_sum_plot",{z<-meta_sum();req(z);meta_summary_plot(z)},bg="white")
  output$meta_sum_table <- renderDT({z<-meta_sum();req(z);dt(z$table,12)})
  output$meta_sum_csv <- downloadHandler(function() dl_name("metadata_summary",ext="csv"),function(file) {z<-meta_sum();req(z);write.csv(z$table,file,row.names=FALSE)})
  # Enrichment
  output$meta_enr_groups_ui <- renderUI({req(at_least(s(),"loaded")); f<-meta_columns(s(),"categorical",60); d<-s()$condition$design
    selectInput("meta_enr_groups","Groups",choices=f,selected=sel("meta_enr_groups",f,if(!is.null(d) && d$condition_field %in% f) d$condition_field else f[1]))})
  output$meta_enr_feature_ui <- renderUI({req(at_least(s(),"loaded")); f<-meta_columns(s()); f<-f[f!=(input$meta_enr_groups %||% "")]
    selectInput("meta_enr_feature","Feature (category or number)",choices=f,selected=sel("meta_enr_feature",f,if("seurat_clusters" %in% f) "seurat_clusters" else f[1]))})
  output$meta_enr_rep_ui <- renderUI({req(at_least(s(),"loaded")); f<-meta_columns(s(),"categorical",200); d<-s()$condition$design
    selectInput("meta_enr_rep","Replicate (optional)",choices=c("None"="none",f),selected=sel("meta_enr_rep",c("none",f),if(!is.null(d) && !identical(d$replicate_field,"none")) d$replicate_field else "none"))})
  meta_enr <- reactiveVal(NULL)
  observeEvent(input$meta_enr_run,{req(input$meta_enr_groups,input$meta_enr_feature)
    tryCatch({z<-meta_enrichment(s(),input$meta_enr_groups,input$meta_enr_feature,input$meta_enr_rep %||% "none",scope()); meta_enr(z)
      s(audit_event(s(),"metadata_enrichment",list(groups=z$groups,feature=z$feature,replicate=z$replicate,subset=z$subset),"OK","manual"))},error=notify_error)})
  output$meta_enr_summary <- renderUI({z<-meta_enr();req(z)
    tagList(tags$p(paste0(z$feature," across ",z$groups,", ",format(z$cells,big.mark=",")," cells",if(!identical(z$subset,"all")) paste0(" in subset '",z$subset,"'") else "",". ",
      if(z$type=="categorical") paste0("Chi-square test of independence: p = ",signif(z$chi_square$p_value,3),".") else paste0("Kruskal-Wallis: p = ",signif(z$kruskal$p_value,3),"."))),
      tags$p(class="muted",z$caveat))})
  output$meta_enr_plot <- fig_render("meta_enr_plot",{z<-meta_enr();req(z);meta_enrichment_plot(z)},bg="white")
  output$meta_enr_rep_note <- renderUI({z<-meta_enr();req(z); if(is.null(z$replicate_level)) tags$p(class="muted",if(z$type=="numeric") "Not available for numeric features." else "Choose a replicate column for this test.") else tags$p(class="muted",z$replicate_note)})
  output$meta_enr_rep_table <- renderDT({z<-meta_enr();req(z,z$replicate_level);x<-z$replicate_level;x$p_value<-signif(x$p_value,3);x$fdr<-signif(x$fdr,3);dt(x,10)})
  output$meta_enr_table <- renderDT({z<-meta_enr();req(z);x<-z$cell_level;x$p_value<-signif(x$p_value,3);x$fdr<-signif(x$fdr,3);dt(x,10)})
  output$meta_enr_csv <- downloadHandler(function() dl_name("metadata_enrichment",ext="csv"),function(file) {z<-meta_enr();req(z);write.csv(z$cell_level,file,row.names=FALSE)})
}
