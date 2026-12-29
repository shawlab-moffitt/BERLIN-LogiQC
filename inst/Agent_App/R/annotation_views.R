# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
annotation_ui <- function() {
  lineage_ids<-sort(unique(vapply(ann_panels,function(p)p$lineage,character(1))))
  selection<-list("Broad lineages"=setNames(lineage_ids,paste(lineage_ids,"lineage")),
    "Specific identities"=setNames(names(ann_panels),vapply(ann_panels,function(p)p$label,character(1))))
  tabPanel("Annotation",value="annotation",
    tabsetPanel(id="ann_section",type="tabs",
    tabPanel("1 \u00b7 Context & reference mapping",value="methods",
    panel("1 · Confirm experimental context",
      tags$p("Rank identities from positive cluster markers, then explicitly verify that each candidate could occur in your experimental design. Enter non-identifying research context only; if you enable API sharing, these fields and aggregate evidence may be shared."),
      uiOutput("ann_study_context"),
      div(class="inline-inputs",
        selectInput("ann_organism","Species for marker panels",c("Use study context"="auto","Human"="human","Mouse"="mouse","Mixed / xenograft"="mixed","Other / unknown"="other","Synthetic demo"="synthetic")),
        selectInput("ann_specimen","Specimen",c("Unknown"="unknown","Blood / PBMC"="blood","Bone marrow"="marrow","Lymphoid tissue"="lymphoid","Tumor"="tumor","Other tissue"="tissue","Kidney"="kidney","Lung"="lung","Liver"="liver","Brain"="brain","Other nervous tissue"="nervous","Spleen"="spleen","Culture"="culture","Heart"="heart","Pancreas"="pancreas","Adipose"="adipose","Tonsil"="tonsil")),
        selectInput("ann_enrichment","Sorting / enrichment",c("Unknown"="unknown","Unselected"="unselected","Immune-enriched"="immune","T-cell sorted / enriched"="t_cell","CD8 T-cell sorted"="cd8_t","CD4 T-cell sorted"="cd4_t","B-cell sorted / enriched"="b_cell","Epithelial enriched"="epithelial","Myeloid enriched"="myeloid","Culture"="culture","Other"="other"))),
      textAreaInput("ann_model","Experimental model / treatment / sorting gates",placeholder="e.g. mouse melanoma, CD45+ sorted, STING agonist vs vehicle",rows=2),
      selectizeInput("ann_expected","Expected identities or lineages",choices=selection,multiple=TRUE),
      selectizeInput("ann_unexpected","Unexpected identities or lineages (not automatic exclusions)",choices=selection,multiple=TRUE),
      textAreaInput("ann_notes","Additional context",placeholder="Sampling site, treatment, enrichment, lineage restrictions or caveats",rows=2),
      action("ann_save","Confirm annotation context"),uiOutput("ann_context_status")),
    panel("2 · Reference mapping, then rank marker-supported identities",uiOutput("ann_ref_status"),
      div(class="inline-inputs",action("ann_run_sfg","Run scFlowGate"),action("ann_rank","Rank all clusters")),
      tags$p(class="muted","SingleR, scGate, Azimuth, Seurat transfer, functional programs and TAM subtypes are in the panels below."),
      subtitle="Starting labels come from scFlowGate (flow-style gating) and stay provisional until you review each cluster. Run reference mapping first so the ranking and agent see that evidence."),
    panel("Sex-gene check (Xist and Y-chromosome genes)",
      div(class="inline-inputs",selectInput("sex_host","Host sex",c("Unknown (use the dataset majority)"="unknown","Female"="female","Male"="male"),width="300px"),
        action("sex_run","Run sex-gene check")),
      uiOutput("sex_note"),fig_output("sex_plot",height="440px"),DTOutput("sex_table"),uiOutput("sex_sample_ui"),
      div(class="download-row",downloadButton("sex_csv","Per-cluster sex check CSV")),
      subtitle=paste("Each cell is called female-like (Xist or Tsix reads, no Y-gene reads), male-like (Y-chromosome genes such as Ddx3y, Kdm5d, Eif2s3y, Uty), both, or undetermined.",
        "When tumour cells come from the other sex than the host, they form a sex-mismatched cluster, a marker independent of expression programs. Clusters that mix both sexes",
        "can be doublets or host and tumour cells together. Flags go into the harmonized annotation; nothing is removed.")),
    reference_panels()),
    tabPanel("2 \u00b7 Harmonized annotation",value="harmonized",
    panel("Harmonized final annotation",
      div(class="inline-inputs",action("ann_harm_rules","Harmonize (rules only, no model)"),action("ann_harm_ai","Harmonize + AI review, stage for approval")),
      uiOutput("ann_harm_note"),DTOutput("ann_harm_table"),div(class="download-row",downloadButton("ann_harm_csv","Harmonized table CSV")),
      subtitle=paste("Identity = the lineage most methods agree on (finer label only if it separates clusters; a declared sort refines a generic T call);",
        "state = the functional program enriched in the cluster relative to the others. Labels are proposals until you approve them.")),
    panel("Harmonized annotation at every resolution",
      div(class="inline-inputs",radioButtons("harm_levels_mode","Mode",c("Full: markers + ranking per level (~30 s per level per 3,000 cells)"="full","Fast: reference calls + programs only (~1 s per level)"="fast"),selected="full"),
        checkboxInput("harm_levels_ai","AI review at each level (uses the model)",FALSE),action("harm_levels_run","Annotate all resolutions")),
      uiOutput("harm_levels_note"),uiOutput("harm_levels_plot_ui"),DTOutput("harm_levels_table"),div(class="download-row",downloadButton("harm_levels_csv","Per-resolution labels CSV")),
      subtitle=paste("Optional. Each kept resolution (e.g. 0.2, 0.5, 1.0, 2.0) is annotated on its own clusters with the same rules: markers, ranking, reference calls and program enrichment are recomputed per level.",
        "Results go into resolution-named columns (harmonized_label_res_1.0, ...). The active resolution keeps the annotation you reviewed; other levels are unreviewed proposals for comparison.")),
    panel("Genes supporting each cluster's label",
      div(class="inline-inputs",numericInput("harm_dot_n","Genes per program",3,1,6,step=1),uiOutput("harm_dot_split_ui"),action("harm_dot_run","Draw gene evidence dot heatmap")),
      div(class="inline-inputs",checkboxInput("harm_dot_flip","Genes as rows (easier to read)",TRUE),checkboxInput("harm_dot_compact","Fewer genes: the 2 most informative per identity and program",TRUE)),
      uiOutput("harm_dot_plot_ui"),uiOutput("harm_dot_split_plot_ui"),tags$h4("Support per cluster"),DTOutput("harm_dot_summary"),
      div(class="download-row",downloadButton("harm_dot_csv","Gene evidence table CSV")),
      subtitle=paste("Identity genes come from the lineage gene set of each cluster's identity; state genes are the genes of each enriched program that are most raised in the clusters carrying it;",
        "key markers come from the AI review. Black ring: the gene is expected for that cluster's label and supported; orange ring: expected but not supported.")),
    ),
    tabPanel("3 \u00b7 Cluster checks & approval",value="review",
    le_css(),le_ui(),
    div(class="ann-review-head",uiOutput("ann_review_head")),
    tabsetPanel(id="ann_subtab",type="pills",
    tabPanel("Candidates",value="cand",panel("Ranked candidates for this cluster",
      action("ann_agent","Ask agent to review selected cluster"),DTOutput("ann_candidates"),
      subtitle="Heuristic ranking, not classification probabilities. Context adjusts priority modestly but cannot establish molecular identity. Missing genes are unavailable, not zeros.")),
    tabPanel("3 · Evidence",value="evidence",panel("3 · Examine marker and state evidence",action("ann_open_ref","Open reference mapping"),DTOutput("ann_ref_comparison"),tags$h4("Positive cluster-versus-rest markers"),DTOutput("ann_markers"),
      tags$h4("Functional programs (separate from cell identity)"),DTOutput("ann_states"),
      uiOutput("ann_candidate_picker"),uiOutput("ann_state_picker"),uiOutput("ann_panel_note"),DTOutput("ann_panel_evidence"),DTOutput("ann_conflicts"),
      div(class="inline-inputs",textInput("ann_query","Additional gene symbols",placeholder="CD3D, CD8A, NKG7"),action("ann_inspect","Inspect genes")),DTOutput("ann_query_table"),
      subtitle="Positive DE is exploratory cell-level evidence. In/out detection is calculated on active counts. Check gene-specific evidence and independent biological validation.")),
    tabPanel("4 · Stage identity",value="stage",panel("4 · Stage a provisional identity",
      conditionalPanel("input.ann_candidate === 'custom'",textInput("ann_custom","Custom identity label"),textInput("ann_support","At least two qualifying positive DE genes, comma-separated")),
      textAreaInput("ann_rationale","Reasoning (optional for curated candidates)",rows=2,placeholder="Evidence, alternatives, biological context and validation"),
      action("ann_stage","Stage candidate for human review"),uiOutput("ann_review_controls"),
      subtitle="Every candidate requires a context question and an explicit researcher decision. The agent cannot approve or apply a cell label.")),
    tabPanel("5 · Decisions",value="decisions",panel("5 · Annotation decisions and visualization",DTOutput("ann_ledger"),fig_output("ann_umap",height=400),
      fig_output("ann_state_umap",height=350),div(class="download-row",downloadButton("ann_download","Annotation ledger CSV"),downloadButton("ann_download_evidence","Annotation evidence + review history JSON")),
      subtitle="Original graph cluster IDs are retained. Human-reviewed identities remain provisional; hold/reject does not silently replace a previously approved label."))))))
}
annotation_bind <- function(input,output,session,s,busy,manual,run_agent,notify_error,dt) {
  current <- reactive({a<-s()$cell_annotation$ranking;g<-input$ann_cluster
    if(is.null(a)||is.null(g)||!g %in% names(a$clusters)) return(NULL)
    a$clusters[[g]]})
  query_result<-reactiveVal(NULL)
  review_snapshot<-reactiveVal(NULL)
  observeEvent(input$open_annotation,updateTabsetPanel(session,"analysis_tab",selected="annotation"))
  output$ann_study_context<-renderUI({
    if(!at_least(s(),"loaded")) return(empty_note("Load a dataset and save the QC Playbook study context first."))
    x<-ann_context(s());tags$p(paste("Study context:",x$declared_species,"·",x$tissue,"·",x$preparation,"·",x$chemistry,
      if(nzchar(x$biological_question)) paste("· Question:",x$biological_question) else "",
      if(nzchar(x$expected_cell_types_text)) paste("· Expected:",x$expected_cell_types_text) else ""))
  })
  observeEvent(input$ann_save,{
    req(!busy(),at_least(s(),"loaded"))
    tryCatch({
      ns<-ann_configure(s(),input$ann_organism,input$ann_specimen,input$ann_enrichment,input$ann_model,
        paste(input$ann_expected,collapse=","),paste(input$ann_unexpected,collapse=","),input$ann_notes)
      ns$revision<-ns$revision+1L;ns$narrative<-NULL
      s(audit_event(ns,"confirm_annotation_context",list(),"OK","manual"))
      showNotification("Annotation context confirmed. Rank candidates after markers are available.")
    },error=notify_error)
  })
  output$ann_context_status<-renderUI({
    if(!isTRUE(s()$cell_annotation$context$confirmed)) return(empty_note("Context not confirmed. Save or reconfirm it before annotation."))
    tags$p(class="muted",paste("Confirmed context · panel species:",ann_species(s()),"·",s()$cell_annotation$context$specimen,"·",s()$cell_annotation$context$enrichment))
  })
  observeEvent(input$ann_rank,manual("rank_cell_identities",list(),"annotation"))
  # Cluster under review: picker, previous/next, highlighted UMAP and the cluster's current label, kept above sub-tabs 3-5.
  output$ann_review_head<-renderUI({
    ids<-ann_cluster_ids(s());if(!length(ids)) return(empty_note("Run graph clustering and marker discovery first."))
    old<-isolate(input$ann_cluster);sel<-if(length(old)&&old %in% ids)old else ids[1]
    lab<-setNames(ids,vapply(ids,function(k) paste0(k," · ",cl_identity(s(),k)),""))
    div(class="ann-head-grid",
      div(class="ann-head-left",tags$div(class="ann-head-kicker","Cluster under review"),
        div(class="inline-inputs",actionButton("ann_prev","\u2190",class="btn-default btn-sm"),
          selectInput("ann_cluster",NULL,choices=lab,selected=sel,width="260px"),actionButton("ann_next","\u2192",class="btn-default btn-sm")),
        uiOutput("ann_head_facts")),
      div(class="ann-head-plot",plotOutput("ann_focus_umap",height="210px",width="260px")))
  })
  output$ann_head_facts<-renderUI({k<-input$ann_cluster;req(k,at_least(s(),"clustered"))
    n<-sum(as.character(s()$object$seurat_clusters)==k);id<-de_cluster_identity(s(),k);g<-sfg_cluster_call(s(),k)
    tags$ul(class="ann-head-facts",tags$li(tags$b("Cells: "),format(n,big.mark=","),sprintf(" (%.1f%%)",100*n/ncol(s()$object))),
      tags$li(tags$b("Current label: "),if(nzchar(id$cell_type)) id$cell_type else "none",tags$span(class="muted",paste0(" \u2014 ",id$status))),
      {h<-tryCatch(harm_current(s()),error=function(e) NULL); hl<-if(!is.null(h) && k %in% h$cluster) h[h$cluster==k,][1,] else NULL
       tags$li(tags$b("Harmonized (section 2): "),if(is.null(hl)) tags$span(class="muted","not run") else paste0(hl$harmonized_label," (",hl$confidence,")"),
         if(!is.null(hl) && !identical(id$cell_type,hl$harmonized_label) && !grepl("^Human-reviewed|^Reviewed",id$status))
           tags$span(class="warn-note",style="display:inline-block;margin-left:6px","Differs from the current label: an earlier proposal is pending. Approve, edit or reject it in 5 \u00b7 Decisions, or re-run Harmonize in section 2."))},
      tags$li(tags$b("scFlowGate: "),g %||% tags$span(class="muted","not run, or no gate passed")))})
  ann_step<-function(d){ids<-ann_cluster_ids(s());req(length(ids));i<-match(input$ann_cluster,ids);if(is.na(i)) i<-1
    updateSelectInput(session,"ann_cluster",selected=ids[(i-1+d)%%length(ids)+1])}
  observeEvent(input$ann_prev,ann_step(-1)); observeEvent(input$ann_next,ann_step(1))
  output$ann_focus_umap<-renderPlot({k<-input$ann_cluster;req(k,at_least(s(),"clustered"));u<-Seurat::Embeddings(s()$object,"umap")
    on<-as.character(s()$object$seurat_clusters)==k;d<-data.frame(x=u[,1],y=u[,2],on=on)[order(on),]
    ggplot2::ggplot(d,ggplot2::aes(x,y,colour=on))+ggplot2::geom_point(size=if(nrow(d)>20000) .2 else .45,stroke=0)+
      ggplot2::scale_colour_manual(values=c(`FALSE`="#DDE2E5",`TRUE`="#C2410C"),guide="none")+
      ggplot2::annotate("text",x=stats::median(u[on,1]),y=stats::median(u[on,2]),label=k,fontface="bold",size=5,colour="#111827")+
      ggplot2::theme_void()+ggplot2::theme(aspect.ratio=1)+ggplot2::labs(caption=paste0("Embedding: umap · highlighted: seurat_clusters = ",k))+
      ggplot2::theme(plot.caption=ggplot2::element_text(size=8,colour="#5B6770",hjust=.5))},bg="white")
  output$ann_ref_status<-renderUI({if(!at_least(s(),"clustered")) return(NULL);r<-s()$reference$runs
    m<-vapply(r,function(x) x$method,"");sfg<-any(m=="scFlowGate")
    tags$p(class=if(sfg) "muted" else "warn-note",if(sfg) paste0("Reference mapping on file: ",paste(unique(m),collapse=", "),". Clusters without a review start from the scFlowGate call.")
      else "scFlowGate has not run yet: run it first so each cluster starts from a gating-based label.")})
  observe({req(at_least(s(),"loaded"));sp<-gene_species_from_names(rownames(s()$object))
    updateTextInput(session,"ann_query",placeholder=if(sp=="mouse") "Cd3e, Cd8a, Tcf7, Havcr2 (human symbols are converted)" else "CD3D, CD8A, NKG7 (mouse symbols are converted)")})
  observeEvent(input$ann_harm_rules,manual("harmonize_annotation",list(stage="no"),"annotation"))
  observeEvent(input$ann_harm_ai,{f<-session$userData$harmonize_step; if(is.function(f)) f() else manual("harmonize_annotation",list(stage="yes"),"annotation")})
  output$ann_harm_note<-renderUI({h<-s()$cell_annotation$harmonized;if(is.null(h)) return(empty_note("Not run yet. Run reference mapping, functional programs and ranking first for the best result."))
    tags$p(class="muted",paste0("Source: ",h$source,if(!is.null(h$staged)) paste0(" \u00b7 ",h$staged," staged for approval in section 3") else " \u00b7 not staged",
      if(length(h$stage_errors)) paste0(" \u00b7 not staged: cluster ",paste(sub(":.*","",h$stage_errors),collapse=", ")," (too few qualifying marker genes; section 3 shows the harmonized label until you review it)") else "",
      if(length(h$withdrawn)) paste0(" \u00b7 earlier pending proposals withdrawn: ",paste(h$withdrawn,collapse=", ")) else "",
      if(!"functional_program" %in% names(s()$object[[]])) " · functional programs not scored, so no states" else ""))})
  output$ann_harm_table<-renderDT({h<-harm_current(s());req(h);dt(h[,intersect(c("cluster","n_cells","harmonized_label","confidence","identity","state","identity_basis","state_basis","flags","ai_reason"),names(h))],12)})
  output$ann_harm_csv<-downloadHandler(function() dl_name("harmonized_annotation",ext="csv"),function(file) write.csv(harm_current(s()),file,row.names=FALSE))
  observeEvent(input$harm_levels_run,{if(isTRUE(input$harm_levels_ai)) {f<-session$userData$levels_ai_step; if(is.function(f)) f()} else manual("harmonize_all_levels",list(levels="all",mode=input$harm_levels_mode %||% "full"),"harmonized")})
  output$harm_levels_note<-renderUI({L<-s()$cell_annotation$harmonized_levels;if(!length(L)) return(empty_note("Not run yet."))
    tags$p(class="muted",paste0("Annotated: ",paste(vapply(L,function(x) paste0(cl_fmt(x$resolution)," (",x$n_clusters," clusters, ",x$source,if(isTRUE(x$active)) ", active" else "",")"),""),collapse="; "),"."))})
  output$harm_levels_plot_ui<-renderUI({req(length(s()$cell_annotation$harmonized_levels));n<-length(s()$cell_annotation$harmonized_levels);fig_output("harm_levels_plot",height=paste0(470*ceiling(n/2),"px"))})
  output$harm_levels_plot<-fig_render("harm_levels_plot",{req(length(s()$cell_annotation$harmonized_levels));level_umap_grid(s())},bg="white",
    size=function() c(width=16,height=6*ceiling(length(s()$cell_annotation$harmonized_levels)/2)))
  output$harm_levels_table<-renderDT({x<-level_summary(s());req(x);dt(x,15)})
  output$harm_levels_csv<-downloadHandler(function() dl_name("harmonized_labels_per_resolution",ext="csv"),function(file) write.csv(level_summary(s()),file,row.names=FALSE))
  observeEvent(input$harm_dot_run,manual("run_annotation_gene_evidence",list(n_per_program=input$harm_dot_n %||% 3,split=input$harm_dot_split %||% "none"),"harmonized"))
  output$harm_dot_split_ui<-renderUI({req(at_least(s(),"clustered"));f<-harm_split_choices(s());d<-s()$condition$design$condition_field
    selectInput("harm_dot_split","Also split by (genotype / treatment)",choices=c("No split"="none",f),selected={cur<-isolate(input$harm_dot_split); if(!is.null(cur) && cur %in% c("none",f)) cur else if(length(d) && d %in% f) d else "none"})})
  output$harm_dot_split_plot_ui<-renderUI({z<-s()$cell_annotation$harmonized$gene_evidence;req(z,!identical(z$split,"none"))
    tagList(tags$h4(paste("Split by",z$split)),fig_output("harm_dot_split_plot",height=paste0(round(96*harm_gene_dot_size(s(),TRUE,input$harm_dot_flip,input$harm_dot_compact)[["height"]]),"px")))})
  output$harm_dot_split_plot<-fig_render("harm_dot_split_plot",{z<-s()$cell_annotation$harmonized$gene_evidence;req(z,!identical(z$split,"none"));harm_gene_dotplot_split(s(),input$harm_dot_flip,input$harm_dot_compact)},
    bg="white",size=function() harm_gene_dot_size(s(),TRUE,input$harm_dot_flip,input$harm_dot_compact))
  output$harm_dot_plot_ui<-renderUI({z<-s()$cell_annotation$harmonized$gene_evidence;if(is.null(z)) return(empty_note("Harmonize the annotation, then draw the gene evidence."))
    fig_output("harm_dot_plot",height=paste0(round(96*harm_gene_dot_size(s(),FALSE,input$harm_dot_flip,input$harm_dot_compact)[["height"]]),"px"))})
  output$harm_dot_plot<-fig_render("harm_dot_plot",{req(s()$cell_annotation$harmonized$gene_evidence);harm_gene_dotplot(s(),input$harm_dot_flip,input$harm_dot_compact)},bg="white",size=function() harm_gene_dot_size(s(),FALSE,input$harm_dot_flip,input$harm_dot_compact))
  # Keep the chosen view with the evidence so reports, slides and Quarto draw the same layout.
  observeEvent(list(input$harm_dot_flip,input$harm_dot_compact,!is.null(s()$cell_annotation$harmonized$gene_evidence)),{x<-s();z<-x$cell_annotation$harmonized$gene_evidence;req(z)
    v<-list(flip=isTRUE(input$harm_dot_flip),compact=isTRUE(input$harm_dot_compact)); if(!identical(z$view,v)) {x$cell_annotation$harmonized$gene_evidence$view<-v; s(x)}},ignoreInit=TRUE)
  output$harm_dot_summary<-renderDT({z<-s()$cell_annotation$harmonized$gene_evidence;req(z);dt(z$summary,12)})
  output$harm_dot_csv<-downloadHandler(function() dl_name("annotation_gene_evidence",ext="csv"),function(file) {z<-s()$cell_annotation$harmonized$gene_evidence; d<-z$table; d$group<-"all (pooled)"; d$n_cells<-NA
    if(!identical(z$split,"none")) {sp<-z$split_table; cols<-intersect(names(d),names(sp)); d<-rbind(d[,cols],sp[,cols])}
    write.csv(d,file,row.names=FALSE)})
  observeEvent(input$sex_run,manual("run_sex_check",list(host_sex=input$sex_host %||% "unknown"),"annotation"))
  output$sex_note<-renderUI({z<-s()$sex_check;if(is.null(z)) return(tags$p(class="muted","Not run yet."))
    b<-z$by_cluster;fl<-b$cluster[nzchar(b$flag)&!startsWith(b$flag,"no ")]
    tags$p(class=if(length(fl)) "warn-note" else "muted",paste0("Overall: ",z$overall$pct_female_like,"% female-like, ",z$overall$pct_male_like,"% male-like, ",z$overall$pct_undetermined,
      "% undetermined. Reference sex: ",if(is.na(z$reference_sex)) "unclear" else z$reference_sex,". ",if(length(fl)) paste0("Flagged clusters: ",paste(fl,collapse=", "),".") else "No cluster differs from the reference sex.",
      if(length(z$caution)) paste0(" Caution: ",z$caution) else ""))})
  output$sex_plot<-fig_render("sex_plot",{req(s()$sex_check);sex_check_plot(s())},bg="white")
  output$sex_table<-renderDT({z<-s()$sex_check;req(z);dt(z$by_cluster,12)})
  output$sex_sample_ui<-renderUI({z<-s()$sex_check;req(z,z$by_sample);tagList(tags$h4("Per sample"),DTOutput("sex_sample_table"))})
  output$sex_sample_table<-renderDT({z<-s()$sex_check;req(z,z$by_sample);dt(z$by_sample,12)})
  output$sex_csv<-downloadHandler(function() dl_name("sex_check",ext="csv"),function(file) write.csv(s()$sex_check$by_cluster,file,row.names=FALSE))
  observeEvent(input$ann_run_sfg,manual("run_scflowgate",list(context="auto",restrict_to_sort="no",k=10),"annotation"))

  output$ann_candidates<-renderDT({x<-current();req(x);dt(x$ranking,8)})
  output$ann_markers<-renderDT({
    req(input$ann_cluster,at_least(s(),"clustered"),!is.null(s()$markers))
    dt(head(ann_marker_table(s(),input$ann_cluster),100),10)
  })
  output$ann_states<-renderDT({x<-current();req(x);dt(x$states,8)})
  output$ann_candidate_picker<-renderUI({
    x<-current();if(is.null(x)) return(NULL)
    r<-x$ranking;choices<-c("Unassigned"="unassigned",if(NROW(r)) setNames(r$candidate_id,paste(r$cell_type,"\u2014",r$evidence_tier)) else character(),"Custom identity hypothesis"="custom")
    old<-isolate(input$ann_candidate)
    # Default follows the selected cluster instead of reusing another cluster's hypothesis.
    selectInput("ann_candidate","Candidate identity",choices=choices,selected=x$suggested_candidate)
  })
  output$ann_state_picker<-renderUI({
    x<-current();if(is.null(x))return(NULL)
    z<-x$states[x$states$upregulated_markers>=2,,drop=FALSE]
    selectInput("ann_state","Optional functional program",choices=c("No assigned state"="none",setNames(z$state_id,z$state)),selected="none")
  })
  detail<-reactive({x<-current();id<-input$ann_candidate
    if(is.null(x)||is.null(id)||!id %in% names(x$details)) return(NULL)
    x$details[[id]]})
  output$ann_panel_note<-renderUI({
    d<-detail();if(is.null(d)) return(NULL)
    tags$div(class="empty-note",tags$p(paste(d$fit$status,"—",d$fit$reason)),tags$p(d$caution),
      tags$strong(ann_question(s(),d$panel$label,input$ann_cluster)))
  })
  output$ann_panel_evidence<-renderDT({d<-detail();req(d);dt(d$evidence,10)})
  output$ann_conflicts<-renderDT({d<-detail();req(d);dt(d$conflicts,8)})
  observeEvent(input$ann_open_ref,updateTabsetPanel(session,"ann_section",selected="methods"))
  output$ann_ref_comparison<-renderDT({req(input$ann_cluster,at_least(s(),"clustered"));dt(ref_compare(s(),input$ann_cluster),8)})
  observeEvent(input$ann_inspect,{
    req(!busy(),input$ann_cluster)
    tryCatch({ann_need(s());e<-ann_evidence(s(),input$ann_cluster,ann_token_genes(input$ann_query))
      query_result(list(revision=s()$revision,cluster=input$ann_cluster,evidence=e))
    },error=notify_error)
  })
  output$ann_query_table<-renderDT({q<-query_result();req(q,identical(q$revision,s()$revision),identical(q$cluster,input$ann_cluster));dt(q$evidence)})
  observeEvent(input$ann_stage,{
    req(!busy(),input$ann_cluster,input$ann_candidate,input$ann_state)
    custom<-input$ann_candidate=="custom"
    manual("propose_cell_identity",list(cluster=input$ann_cluster,candidate_id=input$ann_candidate,
      label=if(custom) input$ann_custom else "none",state_id=input$ann_state,
      support_genes=if(custom) input$ann_support else "auto",contrary_genes="auto",
      rationale=if(nzchar(trimws(input$ann_rationale))) input$ann_rationale else "Marker-panel suggestion for researcher review."),"annotation")
  })
  pending<-reactive({g<-input$ann_cluster; if(is.null(g))return(NULL)
    p<-s()$cell_annotation$proposals[[g]]
    if(is.null(p)||p$status!="pending_context_review")NULL else p})
  output$ann_review_controls<-renderUI({
    p<-pending()
    if(is.null(p)) return(empty_note("No pending proposal for this cluster. Stage a candidate or ask the agent to propose one."))
    div(class="narrative",tags$h4(paste("Human review ·",p$cell_type)),tags$strong(p$question),
      tags$p(paste("Evidence tier:",p$evidence_tier,"· Context:",p$context_fit$status,"· State:",p$state)),
      tags$p(paste("Supporting genes:",paste(p$panel_support$query,collapse=", "))),
      tags$p(paste("Conflicting marker genes:",paste(p$panel_conflicts$query,collapse=", "))),
      tags$p(paste("Alternatives:",paste(p$alternatives$cell_type,collapse="; "))),
      tags$p(p$rationale),
      if(nrow(p$reference_evidence$methods)) tags$p("Reference evidence used in this proposal is available in the tables below and in the evidence export."),
      if(!p$eligible) empty_note("Insufficient measured marker evidence; this candidate cannot be approved.") else NULL,
      if(p$requires_exception) empty_note("Weak, conflicting, custom or unexpected hypothesis: explicit exception review is required.") else NULL,
      radioButtons("ann_plausibility","Would this identity occur in your design?",choices=c("Explicitly expected"="expected","Plausible"="plausible","Unexpected but biologically possible"="unexpected","Uncertain"="uncertain","Not expected / implausible"="not_expected"),selected=character(0)),
      selectInput("ann_decision","Decision",choices=c("Choose decision"="","Approve provisional identity"="approve","Approve as explicit exception"="approve_exception","Hold for validation"="hold","Reject proposal"="reject","Leave unassigned"="unassigned"),selected=""),
      textAreaInput("ann_user_note","Your reasoning and validation plan",rows=3),
      action("ann_review","Review decision"))
  })
  observeEvent(input$ann_review,{
    req(!busy(),pending(),input$ann_plausibility,nzchar(input$ann_decision),nzchar(trimws(input$ann_user_note)))
    p<-pending();a<-list(cluster=p$cluster,proposal_id=p$proposal_id,plausibility=input$ann_plausibility,decision=input$ann_decision,user_note=input$ann_user_note)
    review_snapshot(a)
    showModal(modalDialog(title="Confirm human annotation review",tags$p(p$question),
      tags$p(paste("Your answer:",a$plausibility,"· Decision:",a$decision)),tags$p(a$user_note),
      footer=tagList(modalButton("Cancel"),actionButton("ann_confirm","Record decision",class="btn-primary"))))
  })
  observeEvent(input$ann_confirm,{
    req(!busy(),review_snapshot())
    a<-review_snapshot();review_snapshot(NULL);removeModal();manual("review_cell_identity",a,"annotation")
  })
  observeEvent(input$ann_agent,{
    req(!busy(),input$ann_cluster)
    run_agent(paste("Annotate graph cluster",input$ann_cluster,"only. Require confirmed context and markers, rank if needed, inspect measured marker and available reference mapping evidence, compare disagreements and plausible alternatives, propose one identity (or unassigned) and an independent state only if supported. Call propose_cell_identity and ask me the exact experimental-design plausibility question. Do not apply labels."))
  })
  output$ann_ledger<-renderDT({req(at_least(s(),"clustered"));dt(ann_ledger(s()),10)})
  output$ann_umap <- fig_render("ann_umap",{req(at_least(s(),"clustered"));umap_plot(s())})
  output$ann_state_umap <- fig_render("ann_state_umap",{req(at_least(s(),"clustered"),"annotation_state" %in% names(s()$object[[]]))
    fp_plot(Seurat::DimPlot(s()$object,reduction="umap",group.by="annotation_state",label=TRUE,repel=TRUE,pt.size=.65)+plot_style(),s(),group="annotation_state",reduction="umap")})
  output$ann_download<-downloadHandler(function() dl_name("annotation_ledger",ext="csv"),function(file)write.csv(ann_ledger(s()),file,row.names=FALSE))
  output$ann_download_evidence<-downloadHandler(function() dl_name("annotation_evidence",ext="json"),function(file)writeLines(json(s()$cell_annotation,TRUE),file))
  le_bind(input,output,session,s,busy,manual)
}
