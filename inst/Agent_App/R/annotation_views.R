annotation_ui <- function() {
  lineage_ids<-sort(unique(vapply(ann_panels,function(p)p$lineage,character(1))))
  selection<-list("Broad lineages"=setNames(lineage_ids,paste(lineage_ids,"lineage")),
    "Specific identities"=setNames(names(ann_panels),vapply(ann_panels,function(p)p$label,character(1))))
  tabPanel("Annotation",value="annotation",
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
    panel("2 · Rank marker-supported identities",action("ann_rank","Rank all clusters"),uiOutput("ann_cluster_picker"),
      action("ann_agent","Ask agent to review selected cluster"),DTOutput("ann_candidates"),
      subtitle="Heuristic ranking, not classification probabilities. Context adjusts priority modestly but cannot establish molecular identity. Missing genes are unavailable, not zeros."),
    panel("3 · Examine marker and state evidence",action("ann_open_ref","Open reference mapping"),DTOutput("ann_ref_comparison"),tags$h4("Positive cluster-versus-rest markers"),DTOutput("ann_markers"),
      tags$h4("Functional programs (separate from cell identity)"),DTOutput("ann_states"),
      uiOutput("ann_candidate_picker"),uiOutput("ann_state_picker"),uiOutput("ann_panel_note"),DTOutput("ann_panel_evidence"),DTOutput("ann_conflicts"),
      div(class="inline-inputs",textInput("ann_query","Additional gene symbols",placeholder="CD3D, CD8A, NKG7"),action("ann_inspect","Inspect genes")),DTOutput("ann_query_table"),
      subtitle="Positive DE is exploratory cell-level evidence. In/out detection is calculated on active counts. Check gene-specific evidence and independent biological validation."),
    panel("4 · Stage a provisional identity",
      conditionalPanel("input.ann_candidate === 'custom'",textInput("ann_custom","Custom identity label"),textInput("ann_support","At least two qualifying positive DE genes, comma-separated")),
      textAreaInput("ann_rationale","Reasoning (optional for curated candidates)",rows=2,placeholder="Evidence, alternatives, biological context and validation"),
      action("ann_stage","Stage candidate for human review"),uiOutput("ann_review_controls"),
      subtitle="Every candidate requires a context question and an explicit researcher decision. The agent cannot approve or apply a cell label."),
    panel("5 · Annotation decisions and visualization",DTOutput("ann_ledger"),plotOutput("ann_umap",height=400),
      plotOutput("ann_state_umap",height=350),div(class="download-row",downloadButton("ann_download","Annotation ledger CSV"),downloadButton("ann_download_evidence","Annotation evidence + review history JSON")),
      subtitle="Original graph cluster IDs are retained. Human-reviewed identities remain provisional; hold/reject does not silently replace a previously approved label."))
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
  output$ann_cluster_picker<-renderUI({
    ids<-ann_cluster_ids(s());if(!length(ids)) return(empty_note("Run graph clustering and marker discovery first."))
    old<-isolate(input$ann_cluster);selectInput("ann_cluster","Graph cluster",choices=ids,selected=if(length(old)&&old %in% ids)old else ids[1])
  })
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
  observeEvent(input$ann_open_ref,updateTabsetPanel(session,"analysis_tab",selected="reference"))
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
  output$ann_umap<-renderPlot({req(at_least(s(),"clustered"));umap_plot(s())})
  output$ann_state_umap<-renderPlot({req(at_least(s(),"clustered"),"annotation_state" %in% names(s()$object[[]]))
    Seurat::DimPlot(s()$object,reduction="umap",group.by="annotation_state",label=TRUE,repel=TRUE,pt.size=.65)+plot_style()})
  output$ann_download<-downloadHandler(function()"BERLIN_annotation_ledger.csv",function(file)write.csv(ann_ledger(s()),file,row.names=FALSE))
  output$ann_download_evidence<-downloadHandler(function()"BERLIN_annotation_evidence.json",function(file)writeLines(json(s()$cell_annotation,TRUE),file))
}
