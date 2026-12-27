# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# GSEA tab: DE per cell type (all genes) -> ranked list -p x sign(log2FC) -> fgsea on chosen collections/pathways.

gsea_ui <- function() tabPanel("GSEA",value="gsea",
  uiOutput("gsea_install_note"),
  panel("1 \u00b7 Differential expression per cell type (input for GSEA)",
    tags$p("For every cell type, cells of the two conditions are compared with Seurat FindMarkers (Wilcoxon) on the log-normalized RNA data over",
      tags$b("all genes"),"(min.pct 0, no log2FC threshold, both directions). Each table also has CPM per condition from raw counts, a CPM-based log2FC,",
      "Benjamini\u2013Hochberg FDR over all genes, and the numbers of cells and samples. Cell types with fewer than the minimum cells in either condition are skipped."),
    div(class="inline-inputs",uiOutput("gsea_group_ui"),uiOutput("gsea_cond_ui"),uiOutput("gsea_test_ui"),uiOutput("gsea_ref_ui"),
      uiOutput("gsea_sample_ui"),numericInput("gsea_min_cells","Min cells per condition",3,2,100,step=1)),
    action("gsea_de_run","Run DE for every cell type"),
    DTOutput("gsea_de_summary"),
    div(class="inline-inputs",downloadButton("gsea_de_xlsx","Download all DE tables (Excel, one sheet per cell type)"),downloadButton("gsea_de_csv","Download all DE tables (CSV)")),
    subtitle="Matches the lab's DE script; a cell type's table keeps every gene (NA where no statistic could be computed)."),
  panel("2 \u00b7 Pre-ranked GSEA",
    tags$p("Genes are ranked by \u2212log10(p-value) \u00d7 sign(log2FC) (most significant up at the top, most significant down at the bottom).",
      "Choose whole collections, specific pathways, or both. Gene sets come from the lab's library (MSigDB and others) for the dataset's species."),
    div(class="inline-inputs",uiOutput("gsea_coll_ui"),radioButtons("gsea_fc","Sign of log2FC from",c("Seurat avg_log2FC"="avg_log2FC","CPM log2FC"="CPM_log2FC"),inline=TRUE)),
    selectizeInput("gsea_paths","Specific pathways (type to search the library)",choices=NULL,multiple=TRUE,width="100%",
      options=list(plugins=list("remove_button"),placeholder="e.g. HALLMARK.E2F.TARGETS, GOBP.T.CELL.ACTIVATION, REACTOME...",maxOptions=200)),
    uiOutput("gsea_ct_ui"),
    div(class="inline-inputs",numericInput("gsea_min_size","Min set size",10,1,500,step=1),
      numericInput("gsea_max_size","Max set size",500,10,10000,step=50),numericInput("gsea_seed","Seed",101,1,1e6,step=1)),
    action("gsea_run","Run GSEA"),uiOutput("gsea_status"),
    subtitle="fgsea (multilevel; the engine behind clusterProfiler::GSEA); BH FDR within each cell type. Positive NES = the set is higher in the test condition."),
  panel("3 \u00b7 Results",
    uiOutput("gsea_summary"),
    div(class="inline-inputs",uiOutput("gsea_dot_paths_ui"),numericInput("gsea_top","Or the top pathways by FDR",25,5,100,step=5)),
    uiOutput("gsea_dot_ui"),
    tags$h4("All results"),tags$p(class="muted","Click a row to draw its enrichment plot and list its leading-edge genes."),
    DTOutput("gsea_table"),downloadButton("gsea_csv","Download GSEA results (CSV)"),
    tags$h4("Enrichment plot"),uiOutput("gsea_pick_note"),
    fig_output("gsea_enrich",height="560px"),
    tags$h4("Leading-edge genes"),DTOutput("gsea_le"),
    tags$h4("Same pathway in every cell type"),fig_output("gsea_across",height="430px"),
    subtitle="Dot plot: colour = NES, size = \u2212log10 FDR, black ring = FDR < 0.05. Summary written from the results by fixed rules (no AI model)."))

gsea_server <- function(input,output,session,s,manual,dt) {
  m <- reactive({req(at_least(s(),"clustered")); s()$object[[]]})
  cat_fields <- reactive({f <- expr_group_fields(s()); f})
  output$gsea_install_note <- renderUI(if(!gsea_available()) div(class="empty-note",icon("info-circle"),span(gsea_install_hint())))
  output$gsea_group_ui <- renderUI({ch <- cc_group_choices(s()); cur <- isolate(input$gsea_group)
    selectInput("gsea_group","Cell types from",ch,selected=if(!is.null(cur)&&cur %in% ch) cur else cc_default_group(s()))})
  # Read the metadata once, before the loop: a req() that stops inside unique() would surface as an error instead of quietly waiting.
  output$gsea_cond_ui <- renderUI({req(at_least(s(),"clustered")); md <- m(); f <- cat_fields(); f <- f[f %in% names(md)]
    f <- f[vapply(f,function(k) length(unique(stats::na.omit(md[[k]])))>=2,TRUE)]
    d <- s()$condition$design$condition_field; cur <- isolate(input$gsea_cond)
    selectInput("gsea_cond","Condition column",f,selected=if(!is.null(cur)&&cur %in% f) cur else if(!is.null(d)&&d %in% f) d else f[1])})
  lv <- reactive({req(at_least(s(),"clustered")); md <- m(); req(input$gsea_cond,input$gsea_cond %in% names(md)); sort(unique(stats::na.omit(as.character(md[[input$gsea_cond]]))))})
  output$gsea_test_ui <- renderUI({l <- lv(); d <- s()$condition$design
    selectInput("gsea_test","Test (condition 1)",l,selected=if(!is.null(d)&&identical(d$condition_field,input$gsea_cond)&&d$test %in% l) d$test else l[min(2,length(l))])})
  output$gsea_ref_ui <- renderUI({l <- lv(); d <- s()$condition$design
    selectInput("gsea_ref","Reference (condition 2)",l,selected=if(!is.null(d)&&identical(d$condition_field,input$gsea_cond)&&d$reference %in% l) d$reference else l[1])})
  output$gsea_sample_ui <- renderUI({f <- cat_fields(); selectInput("gsea_sample","Samples (counted per condition)",c("Auto (replicate / sample)"="auto",f),selected=isolate(input$gsea_sample) %||% "auto")})
  observeEvent(input$gsea_de_run,{
    if(identical(input$gsea_test,input$gsea_ref)) {showNotification("Test and reference must differ.",type="warning"); return()}
    manual("run_gsea_de",list(group_by=input$gsea_group %||% "auto",condition_field=input$gsea_cond %||% "auto",test=input$gsea_test %||% "auto",
      reference=input$gsea_ref %||% "auto",sample_field=input$gsea_sample %||% "auto",min_cells=input$gsea_min_cells %||% 3),"gsea")})
  output$gsea_de_summary <- renderDT({validate(shiny::need(!is.null(s()$gsea$de),"Run DE first.")); dt(s()$gsea$de$summary,10)})
  output$gsea_de_xlsx <- downloadHandler(function() dl_name("GSEA_input_DE_per_cell_type",s()$gsea$de$test,"vs",s()$gsea$de$reference,ext="xlsx"),
    function(file) {req(s()$gsea$de); tryCatch(gsea_write_de_xlsx(s(),file),error=function(e) {showNotification(paste("Excel export failed:",conditionMessage(e)),type="error"); stop(e)})})
  output$gsea_de_csv <- downloadHandler(function() dl_name("GSEA_input_DE_per_cell_type",s()$gsea$de$test,"vs",s()$gsea$de$reference,ext="csv"),
    function(file) {req(s()$gsea$de); write.csv(do.call(rbind,s()$gsea$de$tables),file,row.names=FALSE)})

  # Gene-set library: collections table and a server-side pathway search.
  coll <- reactive({req(gsea_available(),at_least(s(),"clustered")); tryCatch(gsea_collections(s()),error=function(e) NULL)})
  output$gsea_coll_ui <- renderUI({a <- coll(); req(a)
    ch <- c(stats::setNames(unique(a$category),paste0(unique(a$category)," (all)")),stats::setNames(paste(a$category,a$sub_category,sep=" | "),
      paste0(a$category," \u203a ",a$sub_category," (",a$n_sets,")")))
    selectizeInput("gsea_coll","Collections",ch,selected=isolate(input$gsea_coll) %||% grep("^H: Hallmark",unique(a$category),value=TRUE)[1],multiple=TRUE,
      options=list(plugins=list("remove_button"),placeholder="none"))})
  observe({req(gsea_available(),at_least(s(),"clustered")); L <- tryCatch(gsea_library(gsea_org(s())),error=function(e) NULL); req(L)
    updateSelectizeInput(session,"gsea_paths",choices=names(L$sets),selected=isolate(input$gsea_paths),server=TRUE)})
  output$gsea_ct_ui <- renderUI({req(s()$gsea$de); sm <- s()$gsea$de$summary; sm <- sm[sm$status=="Completed",,drop=FALSE]; ct <- sm$cell_type
    cur <- isolate(input$gsea_ct); sel <- if(length(cur)) intersect(cur,ct) else ct
    tagList(tags$label(class="control-label",paste0("Cell types (cells: ",s()$gsea$de$test," vs ",s()$gsea$de$reference,")")),
      ct_picker("gsea_ct","Cell types",ct,sel,info=sprintf("(%s vs %s)",format(sm$nCells1,big.mark=","),format(sm$nCells2,big.mark=",")),n_min=pmin(sm$nCells1,sm$nCells2)))})
  observeEvent(input$gsea_run,{
    if(is.null(s()$gsea$de)) {showNotification("Run DE for every cell type first (step 1).",type="warning"); return()}
    if(!length(input$gsea_coll) && !length(input$gsea_paths)) {showNotification("Choose a collection or at least one pathway.",type="warning"); return()}
    if(!length(input$gsea_ct)) {showNotification("Choose at least one cell type.",type="warning"); return()}
    j <- function(x) if(length(x)) paste(x,collapse=";;") else "none"
    manual("run_gsea",list(collections=j(input$gsea_coll),pathways=j(input$gsea_paths),cell_types=j(input$gsea_ct),fc=input$gsea_fc %||% "avg_log2FC",min_size=input$gsea_min_size %||% 10,
      max_size=input$gsea_max_size %||% 500,seed=input$gsea_seed %||% 101),"gsea")})
  output$gsea_status <- renderUI({r <- s()$gsea$results; if(is.null(r)) return(NULL)
    tags$p(class="muted",sprintf("fgsea %s on %d gene sets (%s library, %s), %d cell types; set size %d\u2013%d; ranking \u2212log10(p) \u00d7 sign(%s); seed %d.",
      r$version,length(r$sets),r$org,r$library,length(r$tables),r$min_size,r$max_size,r$fc,r$seed))})

  have <- reactive({validate(shiny::need(!is.null(s()$gsea$results) && nrow(gsea_all(s()))>0,"Run GSEA first.")); TRUE})
  output$gsea_summary <- renderUI({have(); div(class="summary",lapply(tryCatch(gsea_summary_text(s()),error=function(e) conditionMessage(e)),tags$p))})
  output$gsea_dot_paths_ui <- renderUI({have(); p <- unique(gsea_all(s())$pathway)
    selectizeInput("gsea_dot_paths","Pathways in the dot plot",p,selected=isolate(input$gsea_dot_paths),multiple=TRUE,
      options=list(plugins=list("remove_button"),placeholder="Top pathways by FDR"))})
  top <- reactive({n <- suppressWarnings(as.integer(input$gsea_top)); if(length(n)!=1||is.na(n)) 25L else max(5L,min(100L,n))})
  output$gsea_dot_ui <- renderUI({have(); sz <- gsea_dot_size(s(),input$gsea_dot_paths,top()); fig_output("gsea_dot",height=paste0(round(96*sz[["height"]]),"px"))})
  output$gsea_dot <- fig_render("gsea_dot",{have(); gsea_fig_dot(s(),input$gsea_dot_paths,top())},size=function() gsea_dot_size(s(),input$gsea_dot_paths,top()))
  tab <- reactive({have(); x <- gsea_all(s()); x[order(x$FDR,-abs(x$NES)),,drop=FALSE]})
  output$gsea_table <- renderDT({x <- tab(); x$leading_edge <- substr(x$leading_edge,1,120)
    d <- DT::datatable(x,rownames=FALSE,selection=list(mode="single",selected=1),filter="top",options=list(pageLength=10,scrollX=TRUE,autoWidth=FALSE))
    DT::formatSignif(d,c("ES","NES","pval","FDR"),3)})
  output$gsea_csv <- downloadHandler(function() dl_name("GSEA_results",ext="csv"),function(file) write.csv(tab(),file,row.names=FALSE))
  pick <- reactive({x <- tab(); i <- input$gsea_table_rows_selected; if(!length(i)) i <- 1; x[i[1],,drop=FALSE]})
  output$gsea_pick_note <- renderUI({p <- pick(); tags$p(class="muted",paste0(p$pathway," in ",p$cell_type))})
  output$gsea_enrich <- fig_render("gsea_enrich",{p <- pick(); gsea_fig_enrich(s(),p$cell_type,p$pathway)},size=function() c(width=8,height=6.5))
  output$gsea_le <- renderDT({p <- pick(); dt(gsea_leading_edge(s(),p$cell_type,p$pathway),10)})
  output$gsea_across <- fig_render("gsea_across",{p <- pick(); gsea_fig_across(s(),p$pathway)},size=function() c(width=10,height=5))
}
