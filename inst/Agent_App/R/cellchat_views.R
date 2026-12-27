# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Connectivity tab: CellChat between annotated cell types, plus the small built-in quick screen.

cellchat_ui <- function() tabPanel("Connectivity",value="connectivity",
  panel("Cell–cell communication (CellChat)",
    tags$p("Senders and receivers are the annotated cell types (harmonized labels by default), not raw clusters. CellChat scores each ligand–receptor pair",
      "from the expression of the ligand, every receptor subunit and their cofactors (agonists, antagonists, co-stimulatory and co-inhibitory receptors),",
      "keeps links with permutation p < 0.05, and groups pairs into signaling pathways. Optionally it runs separately per condition (e.g. KO and WT) with the same cell-type groups and compares them."),
    uiOutput("cc_install_note"),
    div(class="inline-inputs",uiOutput("cc_group_ui"),numericInput("cc_min_cells","Min cells per cell type",10,3,200,step=1),uiOutput("cc_split_ui")),
    checkboxGroupInput("cc_cats","Signaling categories (CellChatDB)",cc_categories,selected=cc_categories[1:3],inline=TRUE),
    div(class="inline-inputs",
      radioButtons("cc_method","Average expression per cell type",c("Trimean (CellChat default; fewer, stronger links)"="triMean",
        "10% truncated mean (more sensitive to low-expressed signals)"="truncatedMean"),inline=TRUE),
      checkboxInput("cc_short","Short cell-type names (identity \u00b7 first program)",TRUE)),
    action("cc_run","Run CellChat"),uiOutput("cc_status"),uiOutput("cc_which_ui"),
    subtitle="Ligand and receptor expression from the log-normalized RNA assay. Inferred from expression; not protein, spatial or binding evidence."),
  tabsetPanel(id="cc_tabs",type="tabs",
    tabPanel("Key findings",value="findings",
      panel("Summary of significant ligand\u2013receptor links",uiOutput("cc_summary"),
        tags$h4("Who expresses the ligands and receptors"),
        div(class="inline-inputs",numericInput("cc_kf_n","Strongest L\u2013R pairs to show",25,5,80,step=5),uiOutput("cc_kf_pw_ui"),uiOutput("cc_kf_split_ui")),
        uiOutput("cc_lrdot_ui"),
        tags$h4("Significant links with ligand and receptor expression"),DTOutput("cc_kf_table"),downloadButton("cc_kf_csv","Download table CSV"),
        subtitle=paste("Summary written from the CellChat result by fixed rules (no AI model). Dot heatmap: ligands (rows, top) in each cell type and receptor subunits (bottom);",
          "size = % of cells detected, colour = mean expression z-scored per gene; black ring = the gene is used in a significant link of a shown pair",
          "(ligand in a sender, receptor in a receiver). Table: receptor % and mean are for the least-detected subunit of a complex; low_detection = ligand or receptor in < 10% of cells."))),
    tabPanel("Overview",value="overview",
      panel("Communication network",
        fig_output("cc_circle",height="520px"),fig_output("cc_heatmap",height="460px"),
        tags$h4("Sender \u2192 receiver pairs"),DTOutput("cc_pairs"),
        subtitle="Circle plots: edge width = number of significant L\u2013R pairs (left) or summed communication probability (right); node size = cells. Heatmap rows = senders, columns = receivers.")),
    tabPanel("Ligand\u2013receptor pairs",value="lr",
      panel("Ligand\u2013receptor pairs between cell types",
        div(class="inline-inputs",uiOutput("cc_src_ui"),uiOutput("cc_tgt_ui"),uiOutput("cc_pw_ui")),
        uiOutput("cc_bubble_ui"),
        tags$h4("Significant links"),DTOutput("cc_lr"),downloadButton("cc_lr_csv","Download links CSV"),
        subtitle="Bubble colour = communication probability, size = permutation p-value. Leave senders or receivers empty for all.")),
    tabPanel("Pathways",value="pathways",
      panel("Signaling pathway",
        div(class="inline-inputs",uiOutput("cc_pathway_ui"),radioButtons("cc_layout","Layout",c("Circle"="circle","Chord"="chord","Heatmap"="heatmap"),inline=TRUE)),
        fig_output("cc_pathway",height="520px"),
        fig_output("cc_contrib",height="320px"),
        fig_output("cc_genes",height="480px"),
        fig_output("cc_rolenet",height="260px"),
        tags$h4("All significant pathways"),DTOutput("cc_pathways"),
        subtitle="Contribution = share of each L\u2013R pair in the pathway; violins = expression of the pathway's ligands and receptors per cell type; roles = sender, receiver, mediator and influencer scores.")),
    tabPanel("Signaling roles",value="roles",
      panel("Which cell types send and receive",
        fig_output("cc_scatter",height="480px"),fig_output("cc_roleheat",height="620px"),DTOutput("cc_roles"),
        subtitle="Scatter: outgoing vs incoming strength summed over pathways (dot size = number of links). Heatmaps: relative strength of each pathway per cell type.")),
    tabPanel("Compare conditions",value="compare",
      panel("Condition comparison",uiOutput("cc_cmp_note"),
        fig_output("cc_cmp_bars",height="340px"),fig_output("cc_diff_circle",height="520px"),fig_output("cc_diff_heat",height="460px"),
        fig_output("cc_flow",height="560px"),DTOutput("cc_flow_table"),
        tags$h4("Ligand\u2013receptor pairs that change"),div(class="inline-inputs",uiOutput("cc_csrc_ui"),uiOutput("cc_ctgt_ui")),
        uiOutput("cc_cbubble_ui"),
        subtitle="Red edges / higher values = stronger in the second condition. Information flow = summed communication probability per pathway (paired Wilcoxon test across cell-type pairs).")))
  ,
  panel("Quick ligand\u2013receptor screen (no CellChat)",
    tags$p("A small built-in panel of 11 immune ligand\u2013receptor pairs, scored as the product of mean expression in sender and receiver. Descriptive only; no statistics. Uses the same cell-type grouping as above."),
    div(class="inline-inputs",numericInput("lr_pct","Min fraction detected",.1,.01,1,step=.05),
        numericInput("lr_max","Maximum returned links",100,1,1000),
        action("lr","Screen candidate links")),
    fig_output("network",height=380),DTOutput("lr_table"),downloadButton("download_lr","Download links CSV"),
    subtitle="Sender ligand \u00d7 receiver receptor, using mean log-normalized expression."))

cellchat_server <- function(input,output,session,s,manual,dt) {
  has <- reactive(!is.null(s()$cellchat))
  need_cc <- function() validate(shiny::need(has(),"Run CellChat first."))
  which <- reactive({w <- input$cc_which %||% "all"; if(!identical(w,"all") && !w %in% names(s()$cellchat$by)) "all" else w})
  cc_lev <- reactive({req(has()); s()$cellchat$levels})

  output$cc_install_note <- renderUI(if(!cc_available()) div(class="empty-note",icon("info-circle"),span(cc_install_hint)))
  output$cc_group_ui <- renderUI({req(at_least(s(),"clustered")); ch <- cc_group_choices(s()); cur <- isolate(input$cc_group)
    selectInput("cc_group","Cell types from",ch,selected=if(!is.null(cur)&&cur %in% ch) cur else cc_default_group(s()))})
  output$cc_split_ui <- renderUI({req(at_least(s(),"clustered")); f <- expr_group_fields(s()); f <- f[vapply(f,function(k) {n<-length(unique(stats::na.omit(s()$object[[k]][,1]))); n>=2&&n<=4},TRUE)]
    d <- s()$condition$design$condition_field; cur <- isolate(input$cc_split)
    selectInput("cc_split","Compare conditions by",c("None"="none",f),selected=if(!is.null(cur)&&cur %in% c("none",f)) cur else if(!is.null(d)&&d %in% f) d else "none")})
  observeEvent(input$cc_run,{
    if(!cc_available()) {showNotification(cc_install_hint,type="error",duration=15); return()}
    if(!length(input$cc_cats)) {showNotification("Choose at least one signaling category.",type="warning"); return()}
    manual("run_cellchat",list(group_by=input$cc_group %||% "auto",min_cells=input$cc_min_cells %||% 10,
      categories=paste(input$cc_cats,collapse=","),split_by=input$cc_split %||% "none",method=input$cc_method %||% "triMean",
      short_labels=if(isFALSE(input$cc_short)) "no" else "yes"),"connectivity")})
  output$cc_status <- renderUI({cc <- s()$cellchat; if(is.null(cc)) return(NULL)
    lr <- cc_lr_table(cc$all)
    div(class="muted",tags$p(sprintf("CellChat %s on %s cells in %d cell types from %s (%s database: %s; %s). %d significant links in %d pathways%s. %s",
      cc$version,format(cc$n_cells,big.mark=","),length(cc$levels),cc$group_by,cc$species,paste(cc$categories,collapse=", "),cc$method,
      nrow(lr),length(cc$all@netP$pathways),if(!is.null(cc$by)) paste0("; compared by ",cc$split_by," (",paste(names(cc$by),collapse=" vs "),")") else "",
      if(length(cc$dropped)) paste0("Left out (fewer than ",cc$min_cells," cells): ",paste(cc$dropped,collapse=", "),".") else "")))})
  output$cc_which_ui <- renderUI({req(has()); ch <- c("All cells"="all",setNames(names(s()$cellchat$by),names(s()$cellchat$by)))
    if(length(ch)<2) return(NULL); radioButtons("cc_which","Cells",ch,selected=isolate(input$cc_which) %||% "all",inline=TRUE)})

  output$cc_summary <- renderUI({need_cc(); p <- tryCatch(cc_summary_text(s()),error=function(e) paste("Summary not available:",conditionMessage(e)))
    div(class="summary",lapply(p,tags$p))})
  output$cc_kf_pw_ui <- renderUI({req(has()); p <- cc_pathway_table(cc_obj(s(),which()))$pathway
    selectizeInput("cc_kf_pw","Pathways",p,selected=isolate(input$cc_kf_pw),multiple=TRUE,options=list(plugins=list("remove_button"),placeholder="All"))})
  output$cc_kf_split_ui <- renderUI({req(has(),!is.null(s()$cellchat$by)); if(!identical(which(),"all")) return(NULL)
    checkboxInput("cc_kf_split",paste("Split columns by",s()$cellchat$split_by),isolate(input$cc_kf_split) %||% TRUE)})
  kf_split <- reactive(isTRUE(input$cc_kf_split) && !is.null(s()$cellchat$by) && identical(which(),"all"))
  kf_n <- reactive({n <- suppressWarnings(as.integer(input$cc_kf_n)); if(length(n)!=1||is.na(n)) 25L else max(5L,min(80L,n))})
  output$cc_lrdot_ui <- renderUI({req(has()); sz <- tryCatch(cc_lr_dot_size(s(),which(),kf_n(),input$cc_kf_pw,kf_split()),error=function(e) c(width=8,height=6))
    fig_output("cc_lrdot",height=paste0(round(96*sz[["height"]]),"px"))})
  output$cc_lrdot <- fig_render("cc_lrdot",{need_cc(); cc_fig_lr_dot(s(),which(),kf_n(),input$cc_kf_pw,kf_split())},
    size=function() cc_lr_dot_size(s(),which(),kf_n(),input$cc_kf_pw,kf_split()))
  kf_table <- reactive({need_cc(); cc_lr_expr_table(s(),which(),kf_n(),input$cc_kf_pw)})
  output$cc_kf_table <- renderDT(dt(kf_table(),10))
  output$cc_kf_csv <- downloadHandler(function() dl_name("CellChat_LR_expression",if(which()=="all") "all_cells" else which(),ext="csv"),function(file) write.csv(kf_table(),file,row.names=FALSE))
  output$cc_circle <- fig_render("cc_circle",{need_cc(); cc_fig_circle(s(),which())},size=function() cc_fig_size(s(),"circle"))
  output$cc_heatmap <- fig_render("cc_heatmap",{need_cc(); cc_fig_heatmap(s(),which())},size=function() cc_fig_size(s(),"heatmap"))
  output$cc_pairs <- renderDT({need_cc(); dt(cc_pair_table(cc_obj(s(),which())))})

  sel <- function(id,label,ch,cur) selectizeInput(id,label,ch,selected=cur,multiple=TRUE,options=list(plugins=list("remove_button"),placeholder="All"))
  output$cc_src_ui <- renderUI({lv <- cc_lev(); sel("cc_src","Senders",lv,isolate(input$cc_src) %||% lv[1:min(2,length(lv))])})
  output$cc_tgt_ui <- renderUI({lv <- cc_lev(); sel("cc_tgt","Receivers",lv,isolate(input$cc_tgt))})
  output$cc_pw_ui <- renderUI({req(has()); p <- cc_pathway_table(cc_obj(s(),which()))$pathway; sel("cc_pw","Pathways",p,isolate(input$cc_pw))})
  output$cc_bubble_ui <- renderUI({req(has()); sz <- cc_bubble_size(s(),input$cc_src,input$cc_tgt,input$cc_pw,which())
    fig_output("cc_bubble",height=paste0(round(96*sz[["height"]]),"px"))})
  output$cc_bubble <- fig_render("cc_bubble",{need_cc(); cc_fig_bubble(s(),input$cc_src,input$cc_tgt,input$cc_pw,which())},
    size=function() cc_bubble_size(s(),input$cc_src,input$cc_tgt,input$cc_pw,which()))
  lr_view <- reactive({need_cc(); d <- cc_lr_table(cc_obj(s(),which()))
    if(length(input$cc_src)) d <- d[d$source %in% input$cc_src,,drop=FALSE]; if(length(input$cc_tgt)) d <- d[d$target %in% input$cc_tgt,,drop=FALSE]
    if(length(input$cc_pw)) d <- d[d$pathway %in% input$cc_pw,,drop=FALSE]; d})
  output$cc_lr <- renderDT(dt(lr_view(),10))
  output$cc_lr_csv <- downloadHandler(function() dl_name("CellChat_significant_links",if(which()=="all") "all_cells" else which(),ext="csv"),function(file) write.csv(cc_lr_table(cc_obj(s(),which())),file,row.names=FALSE))

  output$cc_pathway_ui <- renderUI({req(has()); p <- cc_pathway_table(cc_obj(s(),which()))$pathway; cur <- isolate(input$cc_pathway)
    selectInput("cc_pathway","Pathway (by total strength)",p,selected=if(!is.null(cur)&&cur %in% p) cur else p[1])})
  pw <- reactive({need_cc(); p <- input$cc_pathway; validate(shiny::need(!is.null(p) && p %in% cc_obj(s(),which())@netP$pathways,"Choose a pathway.")); p})
  output$cc_pathway <- fig_render("cc_pathway",cc_fig_pathway(s(),pw(),input$cc_layout %||% "circle",which()),size=function() c(width=9,height=6.5))
  output$cc_contrib <- fig_render("cc_contrib",cc_fig_contribution(s(),pw(),which()),size=function() c(width=7,height=4))
  output$cc_genes <- fig_render("cc_genes",cc_fig_genes(s(),pw(),which()),size=function() c(width=9,height=6))
  output$cc_rolenet <- fig_render("cc_rolenet",cc_fig_role_network(s(),pw(),which()),size=function() c(width=9,height=3))
  output$cc_pathways <- renderDT({need_cc(); dt(cc_pathway_table(cc_obj(s(),which())),10)})

  output$cc_scatter <- fig_render("cc_scatter",{need_cc(); cc_fig_role_scatter(s(),which())},size=function() cc_fig_size(s(),"scatter"))
  output$cc_roleheat <- fig_render("cc_roleheat",{need_cc(); cc_fig_role_heatmap(s(),which())},size=function() cc_fig_size(s(),"role"))
  output$cc_roles <- renderDT({need_cc(); dt(cc_role_table(cc_obj(s(),which())) %||% data.frame())})

  merged <- reactive({need_cc(); validate(shiny::need(!is.null(s()$cellchat$merged),"Choose 'Compare conditions by' (e.g. condition) and run CellChat again to compare.")); TRUE})
  output$cc_cmp_note <- renderUI({cc <- s()$cellchat; if(is.null(cc$by)) return(empty_note("Set 'Compare conditions by' above and run CellChat to compare conditions."))
    t <- cc_compare_table(cc); tags$p(paste0(paste(sprintf("%s: %s cells, %d interactions, %d pathways",t$condition,format(t$cells,big.mark=","),t$n_interactions,t$n_pathways),collapse="; "),
      ". Differences shown as ",names(cc$by)[2]," vs ",names(cc$by)[1]," (reference)."))})
  output$cc_cmp_bars <- fig_render("cc_cmp_bars",{merged(); cc_fig_compare_bars(s())},size=function() c(width=6,height=3.5))
  output$cc_diff_circle <- fig_render("cc_diff_circle",{merged(); cc_fig_diff_circle(s())},size=function() cc_fig_size(s(),"diff"))
  output$cc_diff_heat <- fig_render("cc_diff_heat",{merged(); cc_fig_diff_heatmap(s())},size=function() c(width=10,height=5))
  output$cc_flow <- fig_render("cc_flow",{merged(); cc_fig_flow(s())},size=function() cc_fig_size(s(),"flow"))
  output$cc_flow_table <- renderDT({merged(); dt(cc_flow_table(s()$cellchat) %||% data.frame(),10)})
  output$cc_csrc_ui <- renderUI({lv <- cc_lev(); sel("cc_csrc","Senders",lv,isolate(input$cc_csrc) %||% lv[1:min(2,length(lv))])})
  output$cc_ctgt_ui <- renderUI({lv <- cc_lev(); sel("cc_ctgt","Receivers",lv,isolate(input$cc_ctgt))})
  output$cc_cbubble_ui <- renderUI({req(!is.null(s()$cellchat$merged)); sz <- cc_bubble_size(s(),input$cc_csrc,input$cc_ctgt,compare=TRUE)
    fig_output("cc_cbubble",height=paste0(round(96*sz[["height"]]),"px"))})
  output$cc_cbubble <- fig_render("cc_cbubble",{merged(); cc_fig_compare_bubble(s(),input$cc_csrc,input$cc_ctgt)},
    size=function() cc_bubble_size(s(),input$cc_csrc,input$cc_ctgt,compare=TRUE)*c(2,1))
}
