reference_ui <- function() tabPanel("Reference mapping",value="reference",
  panel("1 · Reference selection and permissions",
    tags$p("Confirm study and annotation context first. Choose the same-species, most tissue- and disease-relevant reference. All query data are analyzed locally. Optional public model/atlas downloads may require internet, gigabytes of memory and additional packages."),
    checkboxInput("ref_allow_download","Authorize downloads of public references and scGate models (not upload of query data)",FALSE),
    action("ref_save_policy","Save download permission"),uiOutput("ref_context"),DTOutput("ref_catalog"),
    subtitle="The catalog shows documented methods and package availability; it does not guarantee the reference is already downloaded or compatible with the installed versions."),
  panel("2 · Register a local tissue-specific atlas",
    tags$p("Upload a trusted pre-annotated Seurat or SummarizedExperiment RDS with raw counts, one row per gene and a biological cell-type metadata field. Use a disease/tissue-specific atlas or an expert-annotated lab dataset. No reference expression matrix or cell barcodes are sent to the agent."),
    fileInput("ref_upload","Reference RDS",accept=".rds",multiple=FALSE),
    div(class="inline-inputs",textInput("ref_label_field","Cell type metadata column","cell_type"),
      selectInput("ref_species","Reference organism",c("Human"="human","Mouse"="mouse","Synthetic (test only)"="synthetic","Other"="other")),
      textInput("ref_tissue","Reference tissue","")),
    textAreaInput("ref_desc","Reference provenance (non-identifying atlas name, version, publication, disease or processing)",rows=2),
    checkboxInput("ref_trusted","I trust this RDS and confirm its label field contains only biological categories, not patient identifiers",FALSE),
    action("ref_register","Register local reference"),DTOutput("ref_local")),
  panel("3 · SingleR reference annotation",uiOutput("ref_single_choice"),
    div(class="inline-inputs",selectInput("ref_single_level","Label level",c("Main / registered"="main","Fine (celldex, if available)"="fine")),
        selectInput("ref_single_scope","Prediction resolution",c("Per cell (inspect cluster heterogeneity)"="cell","Per cluster (large datasets)"="cluster"))),
    action("ref_single_run","Run SingleR"),tags$p(class="muted","Pruned calls remain unresolved. Cluster-level calls cannot estimate within-cluster label fractions.")),
  panel("4 · scGate marker models",
    selectInput("ref_gate","Local panel gate",choices=setNames(names(ann_panels),vapply(ann_panels,function(p)p$label,character(1)))),
    div(class="inline-inputs",numericInput("ref_gate_pos","Positive UCell threshold",.2,.01,1,step=.05),
       numericInput("ref_gate_neg","Negative threshold (official model)",.2,.01,1,step=.05)),
    action("ref_gate_run","Run local scGate gate"),
    tags$hr(),action("ref_gate_load_db","Load official scGate database"),uiOutput("ref_gate_db_choice"),action("ref_gate_db_run","Run official model"),
    subtitle="Evaluate gate positivity without removing any cells. Local gates are positive-only. Official models may include hierarchical and negative signatures. Gates need not be mutually exclusive."),
  panel("5 · Seurat transfer to registered tissue atlas",uiOutput("ref_seurat_choice"),
    div(class="inline-inputs",numericInput("ref_seurat_dims","PCs",20,3,50,step=1),numericInput("ref_seurat_score","Min transfer score",.5,0,1,step=.05)),
    action("ref_seurat_run","Run Seurat label transfer"),
    subtitle="Reference and query copies are normalized locally; anchor transfer never replaces the original graph, counts or UMAP."),
  panel("6 · Azimuth organ mapping (optional)",uiOutput("ref_az_choice"),
    div(class="inline-inputs",textInput("ref_az_level","Annotation level (auto or exact field)","auto"),
      numericInput("ref_az_score","Min transfer score",.5,0,1,step=.05)),
    action("ref_az_run","Run Azimuth"),
    subtitle="Requires compatible Azimuth/SeuratData installation. Low-scoring predictions are retained locally but marked unresolved; healthy-organ atlases may lack malignant or treatment-specific states."),
  panel("7 · Evidence comparison and agent review",
    uiOutput("ref_cluster_choice"),action("ref_agent_review","Ask agent to compare this cluster"),
    DTOutput("ref_comparison"),tags$h4("Pairwise exact-label agreement / gate overlap (latest eight runs)"),DTOutput("ref_agreement"),uiOutput("ref_notes"),uiOutput("ref_run_picker"),plotOutput("ref_plot",height=400),
    tags$p("The prediction overlay is advisory. See Annotation for marker evidence, context question and human approval. New reference results invalidate pending proposals and flag previously reviewed labels for re-review."),
    div(class="download-row",downloadButton("ref_summary_csv","Aggregate evidence CSV"),downloadButton("ref_predictions_csv","Local predictions CSV"),downloadButton("ref_evidence_json","Provenance and aggregate evidence JSON"))))
reference_bind <- function(input,output,session,s,busy,manual,run_agent,notify_error,dt) {
  output$ref_context<-renderUI({
    req(at_least(s(),"loaded"))
    x<-ann_context(s())
    tagList(tags$p(paste("Confirmed annotation context:",if(x$context_confirmed) "yes" else "no","·",x$species,"·",x$tissue,"·",x$specimen)),
       tags$p(paste("Public reference downloads authorized:",if(s()$reference$allow_download)"yes" else "no")))
  })
  output$ref_catalog<-renderDT({req(at_least(s(),"loaded"));dt(ref_list(s())$catalog,10)})
  observeEvent(input$ref_save_policy,{
    req(!busy(),at_least(s(),"loaded"))
    ns<-s();ns$reference$allow_download<-isTRUE(input$ref_allow_download);ns$revision<-ns$revision+1L
    s(audit_event(ns,"reference_download_permission",list(allowed=ns$reference$allow_download),"OK","manual"))
    showNotification("Reference download permission saved.")
  })
  observeEvent(input$ref_register,{
    req(!busy(),at_least(s(),"loaded"),input$ref_upload)
    tryCatch({
      ns<-ref_register(s(),input$ref_upload$datapath,input$ref_label_field,input$ref_species,input$ref_tissue,input$ref_desc,isTRUE(input$ref_trusted))
      ns$revision<-ns$revision+1L
      s(audit_event(ns,"register_local_reference",list(id=tail(names(ns$reference$custom),1)),"OK","manual"))
      showNotification("Local labeled reference registered. Ready for SingleR or Seurat transfer.")
    },error=notify_error)
  })
  output$ref_local<-renderDT({
    req(at_least(s(),"loaded"))
    r<-s()$reference$custom
    x<-if(length(r)) do.call(rbind,lapply(r,function(z)data.frame(id=z$id,species=z$species,tissue=z$tissue,
      description=z$description,cells=z$n_cells,genes=z$n_genes,labels=nrow(z$label_counts)))) else data.frame()
    dt(x)
  })
  choices_for<-function(method) {
    z<-ref_list(s())$catalog
    z<-z[z$method==method&z$species_match,,drop=FALSE]
    setNames(z$id,paste(z$name,"—",z$context_fit,ifelse(z$installed,"","[package missing]")))
  }
  local_choices<-function() {
    r<-Filter(function(x)x$species==ann_species(s()),s()$reference$custom)
    setNames(names(r),vapply(r,function(z)paste(z$id,z$description,z$tissue,sep=" · "),character(1)))
  }
  output$ref_single_choice<-renderUI({
    req(at_least(s(),"loaded"))
    ch<-c(choices_for("SingleR"),local_choices())
    selectInput("ref_single_id","Reference (species matched)",choices=if(length(ch)) ch else c("No species-matched reference"=""))
  })
  output$ref_seurat_choice<-renderUI({
    req(at_least(s(),"loaded"));ch<-local_choices()
    selectInput("ref_seurat_id","Registered tissue atlas",choices=if(length(ch)) ch else c("Register a matched reference first"=""))
  })
  output$ref_az_choice<-renderUI({
    req(at_least(s(),"loaded"));ch<-choices_for("Azimuth")
    selectInput("ref_az_id","Organ reference (species matched)",choices=if(length(ch))ch else c("No matched reference in catalog"=""))
  })
  output$ref_gate_db_choice<-renderUI({
    req(at_least(s(),"loaded"))
    ids<-if(identical(s()$reference$gate_db_species,ann_species(s())))names(s()$reference$gate_db)else character()
    selectInput("ref_gate_db_id","Official model ID",choices=if(length(ids))ids else c("Load model DB first"=""))
  })
  observeEvent(input$ref_single_run,{
    req(input$ref_single_id)
    manual("run_singler",list(reference_id=input$ref_single_id,level=input$ref_single_level,scope=input$ref_single_scope),"reference")
  })
  observeEvent(input$ref_gate_run,manual("run_scgate",list(panel_id=input$ref_gate,pos_thr=input$ref_gate_pos,neg_thr=input$ref_gate_neg),"reference"))
  observeEvent(input$ref_gate_load_db,manual("load_scgate_database",list(),"reference"))
  observeEvent(input$ref_gate_db_run,{req(input$ref_gate_db_id);manual("run_scgate_database_model",list(model_id=input$ref_gate_db_id,pos_thr=input$ref_gate_pos,neg_thr=input$ref_gate_neg),"reference")})
  observeEvent(input$ref_seurat_run,{req(input$ref_seurat_id);manual("run_seurat_reference",list(reference_id=input$ref_seurat_id,dims=input$ref_seurat_dims,min_score=input$ref_seurat_score),"reference")})
  observeEvent(input$ref_az_run,{req(input$ref_az_id);manual("run_azimuth",list(reference_id=input$ref_az_id,level=input$ref_az_level,min_score=input$ref_az_score),"reference")})
  output$ref_cluster_choice<-renderUI({
    ids<-ann_cluster_ids(s());if(!length(ids))return(empty_note("Run clustering and markers first."))
    old<-isolate(input$ref_cluster)
    selectInput("ref_cluster","Compare original graph cluster",choices=c("All clusters"="all",ids),selected=if(length(old)&&old %in% c("all",ids))old else "all")
  })
  output$ref_comparison<-renderDT({req(input$ref_cluster,at_least(s(),"clustered"));dt(ref_compare(s(),input$ref_cluster),12)})
  output$ref_agreement<-renderDT({req(input$ref_cluster,at_least(s(),"clustered"));dt(ref_agreement(s(),input$ref_cluster),8)})
  output$ref_run_picker<-renderUI({
    runs<-s()$reference$runs;if(!length(runs))return(NULL)
    selectInput("ref_run","Overlay / prediction export run",choices=names(runs))
  })
  selected<-reactive({req(input$ref_run);s()$reference$runs[[input$ref_run]]})
  output$ref_notes<-renderUI({
    r<-selected();req(r)
    tags$div(class="narrative",tags$strong(paste(r$method,"·",r$reference)),
      tags$p(r$provenance$caution),tags$p(paste("Score:",r$provenance$score_type)),
      tags$p(paste("Reference context:",r$provenance$context_fit)),
      if(!is.null(r$provenance$shared_genes))tags$p(paste("Shared genes:",r$provenance$shared_genes))else NULL)
  })
  output$ref_plot<-renderPlot({
    req(at_least(s(),"clustered"));r<-selected();req(r)
    q<-s()$object;pred<-r$predictions
    lab<-if(r$scope=="cluster") pred$label[match(as.character(q$seurat_clusters),pred$cluster)] else pred$label[match(colnames(q),pred$unit)]
    lab[is.na(lab)]<-if(r$scope=="gate")"Not passing / unavailable"else"Unresolved"
    q$reference_preview<-lab
    Seurat::DimPlot(q,reduction="umap",group.by="reference_preview",label=TRUE,repel=TRUE,pt.size=.5)+plot_style()+ggplot2::labs(title=paste(r$method,"advisory overlay"))
  })
  observeEvent(input$ref_agent_review,{
    req(!busy(),input$ref_cluster)
    run_agent(paste("Review reference mapping and marker evidence for",if(input$ref_cluster=="all")"the clusters (start with one unresolved cluster)"else paste("graph cluster",input$ref_cluster),
      ". List accessible references and run only a suitable, available, authorized method if evidence is absent and context confirmed. Compare SingleR pruned labels, scGate positivity, Seurat/Azimuth scores, tissue match, alternatives, QC and within-cluster disagreement. Do not force consensus. Rank markers if needed and stage one provisional identity or unassigned. Ask me whether the candidate would occur within the experimental design and wait for manual approval."))
  })
  output$ref_summary_csv<-downloadHandler(function()"BERLIN_reference_comparison.csv",function(file)write.csv(ref_compare(s(),"all"),file,row.names=FALSE))
  output$ref_predictions_csv<-downloadHandler(function()"BERLIN_reference_predictions_local.csv",function(file){r<-selected();req(r);write.csv(r$predictions,file,row.names=FALSE)})
  output$ref_evidence_json<-downloadHandler(function()"BERLIN_reference_evidence.json",function(file){
    r<-s()$reference
    out<-list(custom=lapply(r$custom,ref_meta),runs=lapply(r$runs,function(x)x[setdiff(names(x),"predictions")]),history=r$history,epoch=r$epoch)
    writeLines(json(out,TRUE),file)
  })
}
