options(shiny.maxRequestSize=300*1024^2)
library(shiny)
library(Seurat)
library(Matrix)
library(ggplot2)
library(DT)
source("R/ui_helpers.R")
source("R/engine.R")
source("R/qc.R")
source("R/playbook.R")
source("R/annotation.R")
source("R/reference.R")
source("R/berlin_extensions.R")
source("R/registry.R")
source("R/agent.R")
source("R/agent_live.R")
source("R/agent_gate.R")
source("R/views.R")
source("R/qc_views.R")
source("R/annotation_views.R")
source("R/reference_views.R")
source("R/berlin_views.R")
source("R/report.R")
for(f in sort(list.files("plugins",pattern="\\.R$",full.names=TRUE))) source(f)

ui <- fluidPage(
  tags$head(tags$link(rel="stylesheet",type="text/css",href="styles.css"),tags$script(src="agent_live.js"),tags$meta(name="viewport",content="width=device-width, initial-scale=1")),
  div(class="topbar",div(class="brand",div(class="brand-mark",icon("project-diagram")),div(tags$strong("BERLIN"),tags$small("Agent-assisted single-cell analysis"))),
      div(class="header-right",uiOutput("stage_badge"),span(class="research-tag","Research use only"))),
  div(class="workspace",
      div(class="sidebar",
        tags$h5("WORKFLOW"),
        step("1","Load data",
          fileInput("upload",NULL,accept=c(".rds",".csv",".tsv",".txt",".gz",".h5"),buttonLabel="Choose file",placeholder="Counts / Seurat RDS / 10x H5"),
          action("load","Load uploaded data"),actionButton("demo","Load simulated demo",class="btn-default wide"),
          actionButton("qc_demo","Load QC challenge demo",class="btn-default wide"),
          tags$details(tags$summary("Attach optional metadata"),fileInput("metadata",NULL,accept=".csv",placeholder="CSV with cell column"),action("attach","Attach metadata")),
          textOutput("source_text")),
        step("2","Quality control",
          tags$p(class="muted","Diagnose → preview → approve before normalization."),
          action("open_playbook","Open QC playbook"),action("open_qc","Open QC workbench"),uiOutput("qc_sidebar")),
        step("3","Normalization",
          numericInput("hvg","Variable genes",2000,10,10000,step=100),
          numericInput("scale_factor","Scale factor",10000,100,1000000,step=1000),
          action("norm","Normalize & scale")),
        step("4","Dimensionality reduction",
          numericInput("npcs","PCA components",30,3,100),action("pca","Run PCA")),
        step("5","Clustering",
          numericInput("dims","PCs for clustering",20,2,100),
          numericInput("resolution","Resolution",0.5,0.05,3,step=.05),
          numericInput("k","Neighbors",20,5,100),
          action("cluster","Cluster & UMAP")),
        step("6","Markers",
          numericInput("min_pct","Min expression fraction",0.1,0,1,step=.05),
          numericInput("logfc","Min log-fold change",.25,0,5,step=.05),
          numericInput("max_test","Max cells per identity",1000,30,100000,step=100),
          action("markers","Find cluster markers")),
        step("7","Cell type annotation",tags$p(class="muted","Review marker evidence and experimental plausibility."),action("open_annotation","Open annotation")),
        tags$small(class="muted","Repeat upstream steps to replace downstream results. All successful actions are recorded.")),
      div(class="main-content",
          div(class="intro",div(tags$h1("Analysis workspace"),tags$p("Explore cell quality, transcriptional states, marker genes and candidate connectivity.")),
              actionButton("reset","New session dataset",class="btn-default")),
          uiOutput("metrics"),
          tabsetPanel(id="analysis_tab",type="tabs",
            tabPanel("Overview",value="overview",
              panel("Your workflow",uiOutput("roadmap"),subtitle="Start with a count matrix or the simulated demonstration dataset."),
              panel("Analysis summary",uiOutput("summary"),subtitle="Live evidence from the current workflow revision.")),
            tabPanel("Playbook",value="playbook",
              panel("Study context & design",tags$p("Document the independent donor, condition, technical capture and batch separately. Values entered here and anonymized aggregate design statistics may be shared with your configured API if you consent."),
                div(class="inline-inputs",textInput("pb_species","Species","unknown"),textInput("pb_tissue","Tissue / system","unknown"),
                  textInput("pb_chemistry","Chemistry / pipeline","unknown"),selectInput("pb_modality","Modality",c("RNA only","RNA + ADT","RNA + hashing","RNA + VDJ","RNA + ATAC","Other / unknown"))),
                uiOutput("pb_design_fields"),textAreaInput("pb_question","Biological question (no identifiers)","",rows=2),
                textInput("pb_expected","Expected cell types (optional)",""),action("pb_save_context","Save study context"),
                tags$p(class="muted","Set preparation and called-cell status in the QC tab. Context and metadata mappings are not guessed.")),
              panel("Upstream sequencing metrics",tags$p("Optional standardized CSV: one row per local capture. Upload measured pipeline metrics (0–100 percentages). Missing metrics remain unavailable; no sequencing metrics are inferred from UMI counts."),
                downloadButton("pb_upstream_template","Upstream CSV template"),fileInput("pb_upstream_file","Upload standardized CSV",accept=".csv"),
                action("pb_import_upstream","Import measured upstream metrics"),uiOutput("pb_upstream_status"),DTOutput("pb_upstream_table")),
              panel("Ordered audit",action("pb_run","Run / refresh all 68 checks"),
                uiOutput("pb_audit_status"),uiOutput("pb_step_summary"),DTOutput("pb_design_table"),
                uiOutput("pb_design_rank"),DTOutput("pb_design_combos"),DTOutput("pb_regressions"),uiOutput("pb_adapter_errors"),
                div(class="inline-inputs",selectInput("pb_step_filter","Stage filter",choices=c("All stages"="all",setNames(as.character(0:16),vapply(pb_kb$steps,function(x) paste(x$step,x$title,sep=" · "),character(1))))),
                   selectInput("pb_status_filter","Status filter",choices=c("All"="all","Flagged"="flagged","Review"="review","Screen clear"="screen_clear","Unavailable"="unavailable","Not yet"="not_yet","Not applicable"="not_applicable"))),
                DTOutput("pb_ledger"),div(class="download-row",downloadButton("pb_ledger_csv","Ledger CSV"),downloadButton("pb_ledger_json","Full audit JSON"),downloadButton("pb_kb_export","Knowledge base JSON")),
                subtitle="Every check is recorded in stage order. A screen-clear result applies only to the measured proxy; unmeasured tests are not passes."),
              panel("Check-level scientific review",uiOutput("pb_check_picker"),uiOutput("pb_check_details"),
                action("pb_review_check","Ask agent to review selected check"),actionButton("pb_review_next","Review next unresolved check",class="btn-default"),
                tags$p(class="muted","The agent records every KB cause, measured evidence references, all candidate alternatives and an advisory recommendation. Review is limited per request; no recommendation is applied automatically."),
                uiOutput("pb_saved_decision")),
              panel("Compare filtering candidates",div(class="inline-inputs",selectInput("pb_target","Target baseline flags",c("Low UMI / genes"="low_depth","High mitochondrial"="high_mito","Combined"="combined")),
                checkboxInput("pb_mt","Include MT removal in simulations",FALSE),checkboxInput("pb_doublets","Include existing predicted doublets",FALSE)),
                action("pb_compare","Simulate and rank filters"),uiOutput("pb_compare_summary"),DTOutput("pb_rank"),
                uiOutput("pb_candidate_picker"),action("pb_preview_candidate","Send selected plan to QC preview"),
                tags$p(class="muted","All candidate masks are on original counts. Scores are transparent heuristics, not biological success probabilities. High-loss candidates are ranked after others; human approval always required.")),
              panel("Approved QC versions & rollback previews",DTOutput("pb_versions"),uiOutput("pb_version_picker"),action("pb_restore","Restore selected version as preview"),
                div(class="download-row",downloadButton("pb_export_masks","Version masks CSV (local)"),downloadButton("pb_original_rds","Original RNA RDS")),
                tags$p(class="muted","Each approved mask, parameters and counts are retained for this session. Restore creates a preview only; use the manual QC confirmation to rebuild from raw counts. Downstream analysis must be rerun."))),
            tabPanel("QC",value="qc",
              panel("QC workbench",uiOutput("qc_warn"),
                tags$p("Run diagnostics on the original count matrix. Select true capture/library metadata, not cell-type assignments. Raw-droplet data require cell calling first."),
                div(class="inline-inputs",uiOutput("qc_capture_picker"),
                  selectInput("qc_prep","Preparation",c("Unknown"="unknown","Whole cells (scRNA)"="scRNA","Nuclei (snRNA)"="snRNA")),
                  selectInput("qc_kind","Input status",c("Unknown"="unknown","Called cells"="called_cells","Unfiltered droplets"="unfiltered_droplets")),
                  numericInput("qc_rate","Confirmed doublet fraction (0 = unknown)",0,0,.3,step=.005),
                  numericInput("qc_mad","Diagnostic MAD multiplier",3,1.5,6,step=.5)),
                action("qc_run","Run intensive QC diagnostics"),uiOutput("qc_run_status")),
              panel("Potential data problems",uiOutput("qc_findings"),DTOutput("qc_coverage"),
                action("qc_interpret","Generate agent QC interpretation"),uiOutput("qc_interpretation"),
                subtitle="Evidence-backed warnings, alternative explanations and recommended follow-up."),
              panel("Library depth & complexity",plotOutput("qc_depth",height=340),plotOutput("qc_mito_depth",height=340),
                plotOutput("qc_flag_plot",height=360),DTOutput("qc_flag_table")),
              panel("Capture-level review",DTOutput("qc_groups"),DTOutput("qc_group_map"),plotOutput("qc_captures",height=750),
                tags$details(tags$summary("Detailed distributions, top genes and adaptive cutoffs"),
                  DTOutput("qc_distributions"),DTOutput("qc_top_genes"),DTOutput("qc_thresholds")),
                subtitle="Capture labels are mapped to anonymous codes for the agent; actual mapping remains local."),
              panel("Identity and mixture consistency",DTOutput("qc_identity_coverage"),DTOutput("qc_identity_groups"),uiOutput("qc_identity_caveat"),
                subtitle="Optional sex-linked and cross-lineage expression clues; not donor-sex calls, biological labels or doublet calls."),
              panel("Threshold sensitivity",plotOutput("qc_sensitivity",height=280),DTOutput("qc_sensitivity_table"),
                subtitle="Compare pooled versus capture-specific MAD filtering; sensitivity shows candidate plans, not applied exclusions."),
              panel("Optional doublet scoring",tags$p("High depth is only a heuristic. scDblFinder estimates candidate multiplets using the confirmed fraction and capture grouping. Requires optional packages and at least 100 eligible cells per group. Run after creating a permissive QC preview if needed."),
                action("qc_doublet_run","Run scDblFinder"),uiOutput("qc_doublet_status"),plotOutput("qc_doublet_plot",height=290),DTOutput("qc_doublet_table")),
              panel("Preview an exclusion plan",
                radioButtons("qc_mode","Filtering strategy",choices=c("Capture-adaptive MAD"="adaptive","Global numeric thresholds"="global"),selected="adaptive",inline=TRUE),
                conditionalPanel("input.qc_mode === 'adaptive'",div(class="inline-inputs",
                  numericInput("qc_preview_mad","Preview MAD multiplier",3,1.5,6,step=.5),
                  checkboxInput("qc_per_capture","Use capture-specific thresholds",TRUE))),
                conditionalPanel("input.qc_mode === 'global'",div(class="inline-inputs",
                  numericInput("min_features","Min detected genes",200,0,50000,step=10),
                  numericInput("max_features","Max detected genes",100000,1,100000,step=100),
                  numericInput("qc_min_umi","Min UMI count",0,0,1e8,step=100),
                  numericInput("qc_max_umi","Max UMI count",1e8,1,1e8,step=100),
                  numericInput("max_mt","Max mitochondrial % (if enabled)",20,0,100,step=1))),
                checkboxInput("qc_use_mt","Enable mitochondrial exclusion (review preparation and gene coverage first)",FALSE),
                checkboxInput("qc_remove_doublets","Exclude existing predicted doublets",FALSE),
                action("filter","Preview proposed filters"),
                uiOutput("qc_preview_status"),plotOutput("qc_retention",height=300),DTOutput("qc_preview_groups"),
                DTOutput("qc_preview_reasons"),tags$details(tags$summary("Exact preview cutoffs"),DTOutput("qc_preview_cutoffs")),
                actionButton("qc_approve","Review & apply current preview",class="btn-primary"),
                tags$p(class="muted","Approval applies the exact cached preview and invalidates downstream analyses. The agent cannot approve a plan."),
                downloadButton("download_qc","QC cell metrics / flags CSV"),downloadButton("download_qc_report","QC HTML report")),
              panel("Before and after approved filtering",plotOutput("qc_plot",height=380),uiOutput("qc_stats")),
              panel("Post-cluster QC review",action("qc_post_run","Review cluster quality and PCs"),uiOutput("qc_post_status"),
                DTOutput("qc_post_clusters"),plotOutput("qc_pc_plot",height=300),DTOutput("qc_pc_table"),
                selectInput("qc_umap_metric","QC overlay",choices=c("Mitochondrial %"="mt_pct","UMIs"="umis","Genes"="features","Top 20 %"="top20_pct","Stress %"="stress_pct")),
                plotOutput("qc_umap_plot",height=350),
                subtitle="Evaluate capture dominance, low-quality clusters, and correlations between QC metrics and PCs; associations are not proof of a technical artifact.")),
            tabPanel("Embedding",value="embedding",
              panel("Principal components",plotOutput("pca_plot",height=275)),
              panel("UMAP",plotOutput("umap",height=440),subtitle="Cells grouped by graph cluster or provisional label."),
              panel("Cluster composition",DTOutput("clusters"),uiOutput("group_picker"),plotOutput("composition",height=290))),
            tabPanel("Markers",value="markers",
              panel("Cluster markers",DTOutput("marker_table"),downloadButton("download_markers","Download marker CSV"),
                    subtitle="Exploratory cell-level positive markers, not replicate-level DE."),
              panel("Gene expression",div(class="inline-inputs",textInput("gene","Exact gene symbol","CD3D"),action("inspect","Inspect gene")),
                    plotOutput("gene_plot",height=380),verbatimTextOutput("gene_summary")),
              panel("Cell identity review",action("open_annotation_markers","Open annotation"),DTOutput("labels"),
                    subtitle="Review context-aware identity suggestions in Annotation; original graph clusters are retained.")),
            annotation_ui(),
            reference_ui(),
            berlin_ui(),
            tabPanel("Connectivity",value="connectivity",
              panel("Ligand–receptor screen",
                    tags$p("Identify possible directed links from a small curated gene-pair panel. Scores are descriptive and not statistically validated."),
                    div(class="inline-inputs",numericInput("lr_pct","Min fraction detected",.1,.01,1,step=.05),
                        numericInput("lr_max","Maximum returned links",100,1,1000),
                        action("lr","Screen candidate links")),
                    plotOutput("network",height=380),DTOutput("lr_table"),downloadButton("download_lr","Download links CSV"),
                    subtitle="Sender ligand × receiver receptor, using mean log-normalized expression.")),
            tabPanel("Report",value="report",
              panel("Interpretation & export",tags$p("Generate a narrative using aggregate evidence, then download an independent HTML report with plots, methods, audit log and environment."),
                    action("interpret","Generate agent interpretation"),uiOutput("narrative"),div(class="download-row",
                    downloadButton("report","HTML report"),downloadButton("download_rds","Seurat RDS"),downloadButton("download_audit","Audit CSV")),
                    subtitle="No agent connection is required to export a report.")),
            tabPanel("History",value="history",panel("Executed analysis log",DTOutput("audit"),subtitle="All runs, validated arguments, errors and revision numbers."),
              panel("Agent decision trace",DTOutput("agent_trace"),div(class="download-row",
                    downloadButton("download_trace_csv","Trace CSV"),downloadButton("download_trace_json","Trace JSON")),
                    subtitle="Every agent request, reasoning summary, tool call with arguments, tool result and answer in this session. Earlier steps are replayed to the model on later requests.")))),
      div(class="agent-side",
          div(class="agent-heading",div(class="agent-avatar",icon("comment-dots")),div(tags$h3("Analysis agent"),tags$p("Tool calling · bounded execution"))),
          uiOutput("agent_status"),
          div(id="agent-live",class="agent-live"),
          uiOutput("agent_gate"),
          tags$details(tags$summary("API & data-sharing settings"),
            tags$p("Set BERLIN_API_STYLE, BERLIN_API_BASE, BERLIN_MODEL and BERLIN_API_KEY on the server. OpenAI Responses and compatible Chat Completions are supported."),
            tags$p("Prompts, aggregate QC, cluster counts, bounded marker/feature, annotation context, bounded reference-mapping and BERLIN gene-set/gate names, marker overlap, cell-cycle, embedding and clustering summaries, and connectivity summaries may be sent to that API. QC capture codes are anonymized; raw expression, cell barcodes, filenames, original capture labels and metadata tables are not intentionally transmitted."),
            checkboxInput("consent","Allow aggregate data and prompts to be sent to the configured API",FALSE)),
          tags$details(class="quick-prompts-box",tags$summary("Suggested requests"),div(class="quick-prompts",
              actionButton("suggest_playbook","Run ordered QC playbook",class="prompt-button"),
              actionButton("suggest_qc","Investigate potential QC problems",class="prompt-button"),
              actionButton("suggest_preview","Recommend & preview QC plan",class="prompt-button"),
              actionButton("suggest_post","Review cluster-specific QC",class="prompt-button"),
              actionButton("suggest_run","Run the basic analysis pipeline",class="prompt-button"),
              actionButton("suggest_interpret","Interpret clusters and markers",class="prompt-button"))),
          div(class="chat-scroll",uiOutput("conversation")),
          div(class="agent-compose",textAreaInput("prompt",NULL,placeholder="Ask to run a step, change parameters, inspect genes, or explain results…",rows=4),
             actionButton("send","Send to agent",icon=icon("paper-plane"),class="btn-primary wide"),
             checkboxInput("live_follow","Switch tabs to follow the agent",TRUE),
             textOutput("activity"),
             tags$small("Sending authorizes registered analysis calls for that request. Review results before drawing conclusions."))
      )
  )
)
server <- function(input,output,session) {
  s <- reactiveVal(new_state())
  chat <- reactiveVal(list())
  busy <- reactiveVal(FALSE)
  activity <- reactiveVal("")
  cfg <- agent_config()
  approval_id <- reactiveVal(NULL)
  add_chat <- function(role,msg) chat(append(chat(),list(list(role=role,content=as.character(msg)))))
  notify_error <- function(e) showNotification(conditionMessage(e),type="error",duration=8)
  commit_load <- function(counts,source,meta=NULL,origin="manual") {
    old <- s(); ns <- load_counts(old,counts,source,meta)
    if(grepl("simulated",source,fixed=TRUE)) ns<-qc_configure(ns,"sample_id","scRNA","called_cells",0)
    if(grepl("simulated",source,fixed=TRUE)) {
      pc<-ns$playbook$context;pc$species<-"synthetic";pc$tissue<-"PBMC-like simulation";pc$chemistry<-"simulated"
      if("donor_id" %in% names(ns$raw[[]])) {pc$donor_field<-"donor_id";pc$condition_field<-"condition";pc$batch_field<-"batch"}
      ns<-pb_configure(ns,pc)
      # The simulated demo has a known design, so its annotation context is filled in instead of asking.
      ns<-ann_configure(ns,"synthetic","blood","unselected",
        model="Simulated PBMC-like demo data with T, NK, B and monocyte-like expression programs (no real samples).",
        expected="T,NK,B,Myeloid")
    }
    ns$revision <- old$revision+1L
    ns <- audit_event(ns,"load_data",list(source=source),"OK",origin)
    s(ns); chat(list())
    lo <- if(grepl("simulated",source,fixed=TRUE)) 20 else 200
    updateNumericInput(session,"min_features",value=lo)
    updateNumericInput(session,"max_features",value=if(grepl("simulated",source,fixed=TRUE)) 500 else 100000)
    updateSelectInput(session,"qc_prep",selected=ns$qc_config$preparation)
    updateSelectInput(session,"qc_kind",selected=ns$qc_config$data_kind)
    updateNumericInput(session,"qc_rate",value=0)
    approval_id(NULL)
    updateTextInput(session,"pb_species",value=ns$playbook$context$species)
    updateTextInput(session,"pb_tissue",value=ns$playbook$context$tissue)
    updateTextInput(session,"pb_chemistry",value=ns$playbook$context$chemistry)
    updateTextAreaInput(session,"pb_question",value="")
    updateTextInput(session,"pb_expected",value="")
    updateSelectInput(session,"pb_modality",selected="RNA only")
    updateCheckboxInput(session,"ref_allow_download",value=FALSE)
    updateCheckboxInput(session,"ref_trusted",value=FALSE)
    updateSelectInput(session,"ann_organism",selected="auto")
    updateSelectInput(session,"ann_specimen",selected=if(grepl("simulated",source,fixed=TRUE)) "blood" else "unknown")
    updateSelectInput(session,"ann_enrichment",selected=if(grepl("simulated",source,fixed=TRUE)) "unselected" else "unknown")
    updateTextAreaInput(session,"ann_model",value="")
    updateTextAreaInput(session,"ann_notes",value="")
    updateSelectizeInput(session,"ann_expected",selected=character(0))
    updateSelectizeInput(session,"ann_unexpected",selected=character(0))
    updateTabsetPanel(session,"analysis_tab",selected="playbook")
    showNotification("Dataset loaded. Confirm study context and QC settings.",type="message")
  }
  observeEvent(input$load,{
    req(!busy(),input$upload)
    tryCatch({withProgress(message="Loading counts",value=.3,{
       z <- read_input(input$upload); commit_load(z$counts,"uploaded count data",z$meta)
    })},error=notify_error)
  })
  observeEvent(input$demo,{
    req(!busy()); tryCatch({d <- demo_data(); commit_load(d$counts,"simulated demo",d$meta)},error=notify_error)
  })
  observeEvent(input$qc_demo,{req(!busy());tryCatch({d<-pb_demo_data();commit_load(d$counts,"simulated QC challenge",d$meta)},error=notify_error)})
  observeEvent(input$open_playbook,updateTabsetPanel(session,"analysis_tab",selected="playbook"))
  observeEvent(input$open_qc,updateTabsetPanel(session,"analysis_tab",selected="qc"))
  observeEvent(input$attach,{
    req(!busy(),input$metadata)
    tryCatch({ns<-attach_metadata(s(),input$metadata$datapath); ns$revision<-ns$revision+1L; ns$narrative<-NULL;ns$qc_narrative<-NULL
      s(audit_event(ns,"attach_metadata",list(),"OK","manual")); showNotification("Metadata attached.")
    },error=notify_error)
  })
  observeEvent(input$reset,{
    showModal(modalDialog(title="Start a new dataset?", "This clears this session's data, history and agent messages. Download your results first.",
      footer=tagList(modalButton("Cancel"),actionButton("confirm_reset","Clear session",class="btn-danger"))))
  })
  observeEvent(input$confirm_reset,{req(!busy());removeModal();s(new_state());chat(list());activity("");updateTabsetPanel(session,"analysis_tab",selected="overview")})
  run <- function(name,args=list(),origin="manual") {
    z <- dispatch(s(),name,args,origin)
    s(z$state)
    if(!isTRUE(z$result$ok) && origin=="manual") showNotification(z$local_error,type="error",duration=8)
    if(isTRUE(z$result$ok) && origin=="manual") showNotification(paste(name,"completed"),type="message")
    if(isTRUE(z$result$ok) && origin=="agent") {
      tabs <- c(run_playbook_audit="playbook",record_playbook_decision="playbook",compare_qc_candidates="playbook",preview_ranked_candidate="qc",qc_diagnose="qc",preview_qc_global="qc",preview_qc_adaptive="qc",score_doublets="qc",review_cluster_qc="qc",normalize="embedding",pca="embedding",cluster_umap="embedding",
          find_markers="markers",inspect_gene="markers",rank_cell_identities="annotation",run_singler="reference",run_scgate="reference",load_scgate_database="reference",run_scgate_database_model="reference",run_seurat_reference="reference",run_azimuth="reference",propose_cell_identity="annotation",inspect_annotation_cluster="annotation",screen_connectivity="connectivity",run_berlin_sctype="berlin",run_berlin_marker_overlap="berlin",run_berlin_dotplot="berlin",score_berlin_cell_cycle="berlin",run_berlin_tsne="berlin",compare_berlin_resolutions="berlin",run_berlin_custom_scgate="reference",score_berlin_doubletfinder="berlin",run_berlin_signature_gate="reference",preview_berlin_regression="berlin")
      if(name %in% names(tabs)) {updateTabsetPanel(session,"analysis_tab",selected=unname(tabs[name]))
        if(isTRUE(input$live_follow)) session$sendCustomMessage("agent_switch_tab",list(tab=unname(tabs[name])))}
    }
    z$result
  }
  manual <- function(name,args,tab) {
    req(!busy())
    withProgress(message=paste("Running",name),value=.4,{
      z <- run(name,args)
      if(isTRUE(z$ok)) updateTabsetPanel(session,"analysis_tab",selected=tab)
    })
  }
  be_staged <- reactiveVal(list())
  be_set_catalog <- reactiveVal(data.frame())
  observeEvent(input$be_stage,{
    req(!busy(),input$be_mtx,input$be_barcodes,input$be_features)
    tryCatch({x<-be_read_mtx(input$be_mtx,input$be_barcodes,input$be_features,as.integer(input$be_feature_col))
      be_staged(c(be_staged(),list(x)));showNotification("Capture staged.",type="message")},error=notify_error)
  })
  observeEvent(input$be_reset_captures,be_staged(list()))
  output$be_captures<-renderText(paste(length(be_staged()),"capture(s) staged;",sum(vapply(be_staged(),ncol,integer(1))),"cells"))
  observeEvent(input$be_load_captures,{
    req(!busy());tryCatch({x<-be_merge_mtx(be_staged());commit_load(x$counts,"multi-capture 10x matrices",x$meta)
      ns<-qc_configure(s(),"capture_id","unknown","unknown",0)
      ns$revision<-ns$revision+1L;s(audit_event(ns,"configure_capture_group",list(),"OK","manual"))
      be_staged(list());showNotification("Confirm assay and cell-calling status in QC.",type="message")},error=notify_error)
  })
  observeEvent(input$be_sctype,manual("run_berlin_sctype",list(tissue=input$be_tissue,min_markers=input$be_min_markers,min_cluster_score=input$be_sctype_min),"berlin"))
  output$be_sctype_summary<-renderDT({req(at_least(s(),"clustered"));z<-ref_compare(s(),"all");if(!nrow(z)) return(dt(data.frame()));dt(z[grepl("ScType",z$method),,drop=FALSE])})
  observeEvent(input$be_list_sets,{
    req(!busy());tryCatch({z<-be_sets(s(),input$be_set_source,input$be_set_query);be_set_catalog(data.frame(set=names(z),genes=lengths(z)))},error=notify_error)
  })
  output$be_set_catalog<-renderDT(dt(be_set_catalog()))
  observeEvent(input$be_overlap_run,manual("run_berlin_marker_overlap",list(source=input$be_set_source,query=input$be_set_query,min_fc=input$be_overlap_fc,min_pct=input$be_overlap_pct,max_p=input$be_overlap_p),"berlin"))
  output$be_overlap_table<-renderDT({req(s()$berlin$overlap);dt(s()$berlin$overlap$table)})
  output$be_overlap_csv<-downloadHandler(function()"BERLIN_marker_overlap.csv",function(file){req(s()$berlin$overlap);write.csv(s()$berlin$overlap$table,file,row.names=FALSE)})
  observeEvent(input$be_custom_sets_save,{
    req(!busy(),input$be_custom_sets_file);tryCatch({ns<-be_custom_sets(s(),read.csv(input$be_custom_sets_file$datapath,stringsAsFactors=FALSE));ns$revision<-ns$revision+1L;ns$narrative<-NULL;s(audit_event(ns,"register_berlin_gene_sets",list(n=length(ns$berlin$custom_sets)),"OK","manual"))},error=notify_error)
  })
  observeEvent(input$be_dot_run,manual("run_berlin_dotplot",list(genes=input$be_dot_genes),"berlin"))
  output$be_dot_fig<-renderPlot({req(s()$berlin$dotplot);be_dot_fig(s())})
  output$be_dot_table<-renderDT({req(s()$berlin$dotplot);dt(s()$berlin$dotplot$table)})
  output$be_dot_missing<-renderText({req(s()$berlin$dotplot);paste("Unobserved:",paste(s()$berlin$dotplot$missing,collapse=", "))})
  observeEvent(input$be_cycle_run,manual("score_berlin_cell_cycle",list(),"berlin"))
  output$be_cycle_table<-renderDT({req(s()$berlin$cycle);dt(s()$berlin$cycle$table)})
  observeEvent(input$be_tsne_run,manual("run_berlin_tsne",list(dims=input$be_tsne_dims,perplexity=input$be_tsne_perp),"berlin"))
  output$be_tsne_fig<-renderPlot({req(s()$berlin$tsne);Seurat::DimPlot(s()$object,reduction="tsne",group.by=if(at_least(s(),"clustered")) "seurat_clusters" else "orig.ident")})
  observeEvent(input$be_res_run,manual("compare_berlin_resolutions",list(resolutions=input$be_res_values),"berlin"))
  observeEvent(input$be_reg_run,manual("preview_berlin_regression",list(covariate=input$be_reg_cov,dims=20),"berlin"))
  output$be_reg_table<-renderDT({req(s()$berlin$regression);dt(s()$berlin$regression$table)})
  output$be_res_table<-renderDT({req(s()$berlin$resolutions);dt(s()$berlin$resolutions$table)})
  observeEvent(input$be_gate_save,{
    req(!busy(),input$be_gate_file);tryCatch({ns<-be_register_gate(s(),read.csv(input$be_gate_file$datapath,stringsAsFactors=FALSE),input$be_gate_id,input$be_gate_label,input$be_gate_species);ns$revision<-ns$revision+1L;ns$narrative<-NULL;s(audit_event(ns,"register_berlin_gate",list(id=input$be_gate_id),"OK","manual"))},error=notify_error)
  })
  output$be_legacy_gate_select<-renderUI({selectInput("be_legacy_gate_selected","Original BERLIN signature",choices=names(be_original_signatures()))})
  observeEvent(input$be_legacy_gate_run,{req(input$be_legacy_gate_selected);manual("run_berlin_signature_gate",list(signature_id=input$be_legacy_gate_selected,pos_thr=input$be_gate_pos,neg_thr=input$be_gate_neg),"reference")})
  output$be_gate_select<-renderUI(selectInput("be_gate_selected","Registered model",choices=names(s()$berlin$custom_gates)))
  observeEvent(input$be_gate_run,{req(input$be_gate_selected);manual("run_berlin_custom_scgate",list(id=input$be_gate_selected,pos_thr=input$be_gate_pos,neg_thr=input$be_gate_neg),"reference")})
  observeEvent(input$be_df_run,manual("score_berlin_doubletfinder",list(expected_rate=input$be_df_rate,pK=input$be_df_pk,pcs=input$be_df_pcs),"berlin"))
  output$be_df_table<-renderDT({req(s()$berlin$df);dt(s()$berlin$df$table)})
  output$be_meta_csv<-downloadHandler(function()"BERLIN_extended_metadata.csv",function(file){need(s(),"loaded");q<-be_export(s());write.csv(data.frame(cell=colnames(q),q[[]],check.names=FALSE),file,row.names=FALSE)})
  output$be_full_rds<-downloadHandler(function()"BERLIN_extended_seurat.rds",function(file){need(s(),"loaded");saveRDS(be_export(s()),file)})
  output$be_h5<-downloadHandler(function()"BERLIN_extended.h5Seurat",function(file){need(s(),"loaded");ref_require("SeuratDisk");tmp<-tempfile(fileext=".h5Seurat");on.exit(unlink(tmp));SeuratDisk::SaveH5Seurat(be_export(s()),filename=tmp,overwrite=TRUE,verbose=FALSE);if(!file.copy(tmp,file,overwrite=TRUE))stop("H5Seurat export copy failed.")})
  output$be_subset_choice<-renderUI({req(at_least(s(),"clustered"));selectInput("be_subset","Graph cluster",choices=ann_cluster_ids(s()))})
  output$be_subset_rds<-downloadHandler(function()"BERLIN_cluster_subset.rds",function(file){req(input$be_subset);need(s(),"clustered");q<-be_export(s());cells<-colnames(q)[as.character(q$seurat_clusters)==input$be_subset];if(!length(cells))stop("Select a cluster.");saveRDS(subset(q,cells=cells),file)})
  observeEvent(input$pb_save_context,{
    req(!busy(),at_least(s(),"loaded"))
    tryCatch({c<-list(species=input$pb_species,tissue=input$pb_tissue,chemistry=input$pb_chemistry,modality=input$pb_modality,question=input$pb_question,expected_cell_types=input$pb_expected,
      donor_field=input$pb_donor,condition_field=input$pb_condition,batch_field=input$pb_batch)
      ns<-pb_configure(s(),c);ns$revision<-ns$revision+1L;ns$narrative<-ns$qc_narrative<-NULL
      s(audit_event(ns,"configure_playbook",list(),"OK","manual"));showNotification("Study context saved. Refresh audit.",type="message")
    },error=notify_error)
  })
  observeEvent(input$pb_import_upstream,{
    req(!busy(),input$pb_upstream_file,at_least(s(),"loaded"))
    tryCatch({ns<-pb_import_upstream(s(),input$pb_upstream_file$datapath);ns$revision<-ns$revision+1L;ns$narrative<-ns$qc_narrative<-NULL
      s(audit_event(ns,"import_upstream_metrics",list(rows=nrow(ns$playbook$upstream)),"OK","manual"));showNotification("Upstream metrics imported. Refresh audit.",type="message")
    },error=notify_error)
  })
  observeEvent(input$pb_run,manual("run_playbook_audit",list(detail=1),"playbook"))
  observeEvent(input$pb_compare,manual("compare_qc_candidates",list(target=input$pb_target,use_mt=as.integer(isTRUE(input$pb_mt)),remove_doublets=as.integer(isTRUE(input$pb_doublets))),"playbook"))
  observeEvent(input$pb_preview_candidate,{req(input$pb_candidate);manual("preview_ranked_candidate",list(candidate=input$pb_candidate),"qc")})
  observeEvent(input$pb_restore,{req(input$pb_version);manual("restore_qc_version_preview",list(version=input$pb_version),"qc")})
  output$pb_design_fields <- renderUI({
    req(at_least(s(),"loaded"));m<-s()$raw[[]];c<-s()$playbook$context
    good<-names(m)[vapply(m,function(x) is.atomic(x)&&length(unique(x[!is.na(x)]))<=1000,logical(1))]
    good<-setdiff(good,c("nCount_RNA","nFeature_RNA","percent.mt","simulated_truth","qc_truth","seurat_clusters","cluster_label","orig.ident"))
    ch<-c("Not selected"="",good)
    div(class="inline-inputs",selectInput("pb_donor","Biological donor",choices=ch,selected=c$donor_field),
      selectInput("pb_condition","Condition / group",choices=ch,selected=c$condition_field),
      selectInput("pb_batch","Technical batch",choices=ch,selected=c$batch_field))
  })
  output$pb_upstream_template <- downloadHandler(function() "BERLIN_upstream_metrics_template.csv",function(file) {
    write.csv(as.data.frame(setNames(lapply(c("capture",pb_upstream_fields,"reference","chemistry"),function(x) NA),c("capture",pb_upstream_fields,"reference","chemistry"))),file,row.names=FALSE,na="")
  })
  output$pb_upstream_status <- renderUI({z<-s()$playbook$upstream;if(is.null(z)) empty_note("No supplied sequencing metrics.") else div(class="info-strip",paste(nrow(z),"capture rows imported; reported values are user-supplied, not independently verified."))})
  output$pb_upstream_table <- renderDT({validate(need_ui(!is.null(s()$playbook$upstream),"Upload metrics to inspect."));dt(pb_upstream(s()))})
  output$pb_audit_status <- renderUI({
    r<-s()$playbook$run
    if(is.null(r)) return(empty_note("Run the playbook audit to enumerate all checks."))
    tagList(div(class=if(pb_is_current(s())) "info-strip" else "warning",paste("Audit",r$audit_id,"· KB",r$kb_version,"· revision",r$revision,"·",if(pb_is_current(s())) "current" else "stale — refresh before agent decision")),
       div(class="pb-summary",lapply(names(r$status_counts),function(k) div(class=paste("pb-stat",k),tags$strong(r$status_counts[[k]]),tags$small(gsub("_"," ",k))))))
  })
  output$pb_step_summary <- renderUI({
    r<-s()$playbook$run;if(is.null(r)) return(NULL)
    div(class="pb-steps",lapply(pb_kb$steps,function(st) {
      x<-Filter(function(y)y$step==st$step,r$records)
      bad<-sum(vapply(x,function(y)y$status=="flagged",logical(1)))
      pending<-sum(vapply(x,function(y)y$status %in% c("unavailable","not_yet","review"),logical(1)))
      div(class=paste("pb-step",if(bad>0) "flagged" else if(pending>0) "pending" else "clear"),tags$strong(paste0(st$step,". ",st$title)),tags$small(paste(length(x),"checks ·",bad,"flagged ·",pending,"review/pending")))
    }))
  })
  pb_ready<-function() validate(need_ui(!is.null(s()$playbook$run),"Run the ordered audit first."))
  output$pb_design_table <- renderDT({pb_ready();x<-s()$playbook$run$design$donor_counts;validate(need_ui(!is.null(x),"Select biological donor and condition metadata."));dt(x)})
  output$pb_design_rank <- renderUI({r<-s()$playbook$run;if(is.null(r)) return(NULL);x<-r$design$confounding
    if(is.null(x)) return(empty_note("Condition estimability unavailable. Set condition and batch metadata."))
    div(class=if(x$rank_deficiency) "warning" else "info-strip",paste("Estimable condition degrees of freedom:",x$estimable_condition_df,"/",x$required_condition_df,"·",if(x$rank_deficiency) "rank deficient — descriptive work only" else "rank screen clear; validate replication and model design."))
  })
  output$pb_design_combos <- renderDT({pb_ready();x<-s()$playbook$run$design$confounding;validate(need_ui(!is.null(x),"No estimability table."));dt(x$observed_combinations)})
  output$pb_adapter_errors <- renderUI({r<-s()$playbook$run;if(is.null(r)||!length(r$local_errors)) return(NULL);tags$details(tags$summary("Local evidence adapter errors (not sent to agent)"),tags$pre(json(r$local_errors,TRUE)))})
  output$pb_regressions <- renderDT({pb_ready();x<-s()$playbook$run$regressions;if(!length(x)) return(dt(data.frame(Status="No screen-clear → flagged/unavailable transitions since prior audit.")));dt(do.call(rbind,lapply(x,as.data.frame)))})
  output$pb_ledger <- renderDT({pb_ready();x<-pb_ledger(s());if(!identical(input$pb_step_filter,"all")) x<-x[x$step==as.integer(input$pb_step_filter),,drop=FALSE]
    if(!identical(input$pb_status_filter,"all")) x<-x[x$status==input$pb_status_filter,,drop=FALSE];dt(x,12)})
  output$pb_check_picker <- renderUI({
    choices<-lapply(pb_kb$steps,function(st) {r<-Filter(function(x)x$step==st$step,pb_kb$records);setNames(vapply(r,function(x)x$check_id,character(1)),vapply(r,function(x)x$title,character(1)))})
    names(choices)<-vapply(pb_kb$steps,function(st) paste(st$step,st$title,sep=" · "),character(1))
    selectInput("pb_check","Audit check",choices=choices,selected=if(is.null(isolate(input$pb_check))) "design_confounding" else isolate(input$pb_check))
  })
  output$pb_check_details <- renderUI({
    req(input$pb_check);x<-pb_get_check(s(),input$pb_check);k<-x$kb;e<-x$evidence
    tagList(tags$h4(k$title),tags$p(k$metric),if(!is.null(e)) div(class=if(e$status=="flagged") "warning" else "info-strip",paste(e$status,"·",e$note)) else empty_note("No measured evidence yet."),
      if(!is.null(e)&&length(e$observed)) tags$details(tags$summary("Measured evidence (JSON)"),tags$pre(json(e$observed,TRUE))) else NULL,
      tags$h5("Plausible causes"),tags$ul(lapply(k$causes,function(c) tags$li(c$label))),
      tags$h5("Discriminating diagnostics"),tags$ul(lapply(k$discriminating_diagnostics,function(d) tags$li(d$description))),
      tags$h5("Candidate fixes (triage order; efficacy not measured)"),tags$ul(lapply(if(is.null(e)) k$fixes else e$candidates,function(f) tags$li(paste(if(!is.null(f$triage_priority)) paste0(f$triage_priority,". ") else "",f$label,"—",f$execution)))),
      div(class="warning",k$risk))
  })
  output$pb_saved_decision <- renderUI({
    r<-s()$playbook$run;req(input$pb_check)
    if(is.null(r)||is.null(r$records[[input$pb_check]]$decision)) return(empty_note("No structured recommendation logged for this check."))
    d<-r$records[[input$pb_check]]$decision;div(class="narrative",tags$strong(paste(d$recommendation,"· confidence",d$confidence)),tags$p(d$rationale),tags$small("Human review required; recommendation not applied."),tags$details(tags$summary("Structured decision JSON"),tags$pre(json(d,TRUE))))
  })
  output$pb_compare_summary <- renderUI({x<-s()$playbook$comparison;if(is.null(x)) return(empty_note("Simulate candidate filters first."));tagList(div(class=if(x$revision==s()$revision) "info-strip" else "warning",paste("Current:",x$revision==s()$revision,"· top-score margin:",round(x$top_score_margin,3))),tags$p(x$caveat))})
  output$pb_rank <- renderDT({x<-s()$playbook$comparison;validate(need_ui(!is.null(x),"Run candidate comparison."));dt(x$ranking,10)})
  output$pb_candidate_picker <- renderUI({x<-s()$playbook$comparison;if(is.null(x)) return(NULL);selectInput("pb_candidate","Filter candidate for manual preview",choices=setdiff(x$ranking$candidate,"flag_only"))})
  output$pb_versions <- renderDT({dt(pb_versions_table(s()))})
  output$pb_version_picker <- renderUI({if(!length(s()$playbook$versions)) return(NULL);selectInput("pb_version","Approved mask version",choices=names(s()$playbook$versions))})
  output$pb_export_masks <- downloadHandler(function() "BERLIN_QC_approved_version_masks_local.csv",function(file) {
    st<-s();need(st,"loaded");cells<-colnames(st$raw)
    z<-data.frame(cell=cells)
    for(n in names(st$playbook$versions)) z[[n]]<-unname(st$playbook$versions[[n]]$applied$keep[cells])
    write.csv(z,file,row.names=FALSE)
  })
  output$pb_original_rds <- downloadHandler(function() "BERLIN_original_RNA_object.rds",function(file) {need(s(),"loaded");saveRDS(s()$raw,file)})
  output$pb_ledger_csv <- downloadHandler(function() "BERLIN_playbook_ledger.csv",function(file) write.csv(pb_ledger(s()),file,row.names=FALSE))
  output$pb_ledger_json <- downloadHandler(function() "BERLIN_playbook_audit.json",function(file) {
    p<-s()$playbook
    # local structured audit export; excludes stored per-cell masks and original donor/capture identifiers.
    obj<-list(kb_version=pb_kb$version,current=pb_is_current(s()),run=p$run,history=p$history,decisions=p$decisions,
      versions=pb_versions_table(s()),comparison=if(is.null(p$comparison)) NULL else list(ranking=p$comparison$ranking,target=p$comparison$target,caveat=p$comparison$caveat))
    writeLines(json(obj,TRUE),file,useBytes=TRUE)
  })
  output$pb_kb_export <- downloadHandler(function() "BERLIN_qc_playbook.json",function(file) file.copy("knowledge/qc_playbook.json",file,overwrite=TRUE))
  observeEvent(input$qc_run,{
    req(!busy(),at_least(s(),"loaded"),!is.null(input$qc_capture))
    tryCatch({
      ns<-s();config<-list(group_field=input$qc_capture,preparation=input$qc_prep,data_kind=input$qc_kind,doublet_rate=input$qc_rate)
      if(!identical(ns$qc_config,config)) {
        ns<-do.call(qc_configure,c(list(ns),config));ns$revision<-ns$revision+1L
        s(audit_event(ns,"configure_qc",config,"OK","manual"))
      }
      manual("qc_diagnose",list(mad_k=input$qc_mad),"qc")
    },error=notify_error)
  })
  observeEvent(input$filter,{
    req(!busy())
    common<-list(use_mt=as.integer(isTRUE(input$qc_use_mt)),remove_doublets=as.integer(isTRUE(input$qc_remove_doublets)))
    if(identical(input$qc_mode,"adaptive")) manual("preview_qc_adaptive",c(list(mad_k=input$qc_preview_mad,by_group=as.integer(isTRUE(input$qc_per_capture))),common),"qc")
    else manual("preview_qc_global",c(list(min_features=input$min_features,max_features=input$max_features,
      min_umis=input$qc_min_umi,max_umis=input$qc_max_umi,max_mt=input$max_mt),common),"qc")
  })
  observeEvent(input$qc_approve,{
    req(!busy())
    p<-s()$qc_preview
    if(is.null(p)) {showNotification("Generate a preview first.",type="warning");return()}
    if(s()$qc_config$data_kind!="called_cells") {showNotification("Confirm called cells in settings, rerun diagnostics and rebuild the preview.",type="warning");return()}
    if(p$summary$retained<30) {showNotification("This preview retains fewer than 30 cells.",type="error");return()}
    approval_id(p$id)
    showModal(modalDialog(title="Approve this exact QC plan?",
      tags$p(paste0("Retain ",p$summary$retained," / ",p$summary$before," columns (",p$summary$retained_pct,"%). Remove ",p$summary$removed,".")),
      lapply(p$summary$warnings,tags$p),tags$p("This replaces current filtered data and invalidates downstream results."),
      footer=tagList(modalButton("Cancel"),actionButton("qc_confirm_apply","Apply reviewed plan",class="btn-primary"))))
  })
  observeEvent(input$qc_confirm_apply,{
    req(!busy(),approval_id());removeModal()
    if(is.null(s()$qc_preview)||s()$qc_preview$id!=approval_id()) {showNotification("The preview changed. Review the new plan first.",type="warning");approval_id(NULL);return()}
    id<-approval_id();approval_id(NULL);manual("apply_qc_preview",list(preview_id=id),"qc")
  })
  observeEvent(input$qc_doublet_run,{
    req(!busy());r<-s()$qc_config$doublet_rate
    if(is.null(r)||r<=0) {showNotification("Confirm the expected doublet rate in settings and rerun diagnostics first.",type="warning");return()}
    manual("score_doublets",list(expected_rate=r),"qc")
  })
  observeEvent(input$qc_post_run,manual("review_cluster_qc",list(detail=1),"qc"))
  observeEvent(input$norm,manual("normalize",list(nfeatures=input$hvg,scale_factor=input$scale_factor),"embedding"))
  observeEvent(input$pca,manual("pca",list(npcs=input$npcs),"embedding"))
  observeEvent(input$cluster,manual("cluster_umap",list(dims=input$dims,resolution=input$resolution,k=input$k),"embedding"))
  observeEvent(input$markers,manual("find_markers",list(min_pct=input$min_pct,logfc=input$logfc,max_cells=input$max_test),"markers"))
  observeEvent(input$inspect,manual("inspect_gene",list(gene=trimws(input$gene)),"markers"))
  observeEvent(input$open_annotation_markers,updateTabsetPanel(session,"analysis_tab",selected="annotation"))
  observeEvent(input$lr,manual("screen_connectivity",list(min_pct=input$lr_pct,top_n=input$lr_max),"connectivity"))
  output$stage_badge <- renderUI(span(class="stage-pill",icon("circle"),toupper(s()$stage)))
  output$source_text <- renderText(if(is.null(s()$source)) "No dataset loaded." else paste("Active:",s()$source))
  output$metrics <- renderUI({
    st <- s(); q <- if(st$stage=="empty") NULL else qc_summary(st$object)
    card <- function(title,value,sub) div(class="metric",span(class="metric-label",title),tags$strong(value),tags$small(sub))
    div(class="metrics",
        card("Cells",if(is.null(q)) "—" else format(q$cells,big.mark=","),"Current dataset"),
        card("Genes",if(is.null(q)) "—" else format(q$genes,big.mark=","),"RNA assay"),
        card("Median genes / cell",if(is.null(q)) "—" else format(q$median_features,big.mark=","),"Detected features"),
        card("Clusters",if(at_least(st,"clustered")) length(unique(st$object$seurat_clusters)) else "—","Graph communities"))
  })
  output$roadmap <- renderUI({
    idx <- match(s()$stage,stages)
    div(class="roadmap",lapply(seq_along(stages[-1]),function(i)
      div(class=paste("road",if(i+1<=idx) "done" else if(i+1==idx+1) "active" else ""),
          icon(if(i+1<=idx) "check-circle" else "circle"),span(c("Data loaded","QC filter","Normalize","PCA","Cluster / UMAP")[i]))))
  })
  output$summary <- renderUI({
    st <- s()
    if(st$stage=="empty") return(empty_note("No dataset yet. Load a trusted local RDS, count matrix or 10x H5, or try the simulated demo."))
    q <- qc_summary(st$object)
    tagList(tags$p(paste("The active dataset contains",format(q$cells,big.mark=","),"cells and",format(q$genes,big.mark=","),"features.")),
      if(!is.null(st$qc)) tags$p(paste("QC retained",st$qc$after,"of",st$qc$before,"cells.")),
      if(at_least(st,"clustered")) tags$p(paste("Detected",length(unique(st$object$seurat_clusters)),"graph-based clusters. Marker evidence is required for biological annotation.")),
      if(!is.null(st$markers)) tags$p(paste("Marker search returned",nrow(st$markers),"positive cluster-associated genes/rows.")),
      if(!is.null(st$connectivity)) tags$p(paste(nrow(st$connectivity$table),"candidate ligand–receptor links passed the expression filter.")))
  })
  output$qc_warn <- renderUI({if(at_least(s(),"loaded") && !length(mt_genes(s()$object))) div(class="warning","No MT-/mt- mitochondrial genes detected. Mitochondrial percentage is unavailable, not zero.")})
  available <- function(stage) validate(need_ui(at_least(s(),stage),paste("Complete",stage,"stage first.")))
  need_ui <- shiny::need
  output$qc_plot <- renderPlot({available("loaded");qc_plot(s())})
  output$qc_stats <- renderUI({if(!is.null(s()$qc)) div(class="info-strip",paste("Retained",s()$qc$after,"of",s()$qc$before,"cells | removed",s()$qc$removed))})
  output$qc_sidebar <- renderUI({
    st<-s();if(st$stage=="empty") return(tags$small("Load a count matrix first."))
    if(is.null(st$qc_diagnostics)) return(tags$small("Diagnostics pending."))
    if(!is.null(st$qc_preview)) return(div(class="qc-state-badge pending",paste(st$qc_preview$summary$retained_pct,"% retained in preview; review required")))
    if(!is.null(st$qc_applied)) return(div(class="qc-state-badge approved","QC plan approved"))
    div(class="qc-state-badge pending","Diagnostics ready; preview a plan")
  })
  output$qc_capture_picker <- renderUI({
    if(!at_least(s(),"loaded")) return(NULL)
    m<-s()$raw[[]];good<-names(m)[vapply(m,function(x) is.atomic(x) && length(unique(x[!is.na(x)]))>=1 && length(unique(x[!is.na(x)]))<=100,logical(1))]
    good<-setdiff(good,c("nCount_RNA","nFeature_RNA","percent.mt","orig.ident","seurat_clusters","cluster_label","simulated_truth","qc_truth"))
    selectInput("qc_capture","Capture / library metadata",choices=c("None (pooled)"="",good),selected=s()$qc_config$group_field)
  })
  output$qc_run_status <- renderUI({
    st<-s();if(is.null(st$qc_diagnostics)) return(empty_note("Run diagnostics to generate evidence and recommendations."))
    d<-st$qc_diagnostics
    div(class="info-strip",paste("Completed diagnostics ·",nrow(d$cells),"columns ·",nrow(d$groups),"capture group(s) ·",nrow(d$findings),"findings"))
  })
  output$qc_findings <- renderUI({
    d<-s()$qc_diagnostics;if(is.null(d)) return(empty_note("No findings yet."))
    tagList(lapply(seq_len(nrow(d$findings)),function(i) {f<-d$findings[i,];div(class=paste("qc-finding",tolower(f$level)),div(class="qc-finding-head",span(class="qc-severity",f$level),tags$strong(f$issue)),tags$p(f$evidence),tags$p(class="qc-recommendation",f$action))}))
  })
  qc_ready <- function() validate(need_ui(!is.null(s()$qc_diagnostics),"Run intensive QC diagnostics first."))
  output$qc_coverage <- renderDT({qc_ready();dt(s()$qc_diagnostics$coverage)})
  output$qc_depth <- renderPlot({qc_ready();qc_depth_plot(s())})
  output$qc_mito_depth <- renderPlot({qc_ready();validate(need_ui(any(is.finite(s()$qc_diagnostics$cells$mt_pct)),"Mitochondrial metric unavailable."));qc_mito_depth_plot(s())})
  output$qc_flag_plot <- renderPlot({qc_ready();qc_flag_plot(s())})
  output$qc_flag_table <- renderDT({qc_ready();dt(s()$qc_diagnostics$flag_counts)})
  output$qc_groups <- renderDT({qc_ready();dt(s()$qc_diagnostics$groups)})
  output$qc_group_map <- renderDT({qc_ready();dt(s()$qc_diagnostics$map)})
  output$qc_captures <- renderPlot({qc_ready();qc_capture_plot(s())})
  output$qc_distributions <- renderDT({qc_ready();dt(s()$qc_diagnostics$distributions)})
  output$qc_top_genes <- renderDT({qc_ready();dt(s()$qc_diagnostics$dataset$top_genes)})
  output$qc_thresholds <- renderDT({qc_ready();dt(s()$qc_diagnostics$thresholds)})
  output$qc_identity_coverage <- renderDT({qc_ready();dt(s()$qc_diagnostics$identity$coverage)})
  output$qc_identity_groups <- renderDT({qc_ready();dt(s()$qc_diagnostics$identity$groups)})
  output$qc_identity_caveat <- renderUI({if(!is.null(s()$qc_diagnostics)) div(class="info-strip",s()$qc_diagnostics$identity$caveat)})
  output$qc_sensitivity <- renderPlot({qc_ready();qc_sensitivity_plot(s())})
  output$qc_sensitivity_table <- renderDT({qc_ready();dt(s()$qc_diagnostics$sensitivity)})
  output$qc_doublet_status <- renderUI({
    st<-s();if(is.null(st$qc_doublets)) return(empty_note("Not scored. High complexity alone cannot establish a doublet."))
    z<-st$qc_doublets$summary;div(class="info-strip",paste(z$scored,"scored;",z$not_scored,"not scored.",z$caveat))
  })
  output$qc_doublet_plot <- renderPlot({validate(need_ui(!is.null(s()$qc_doublets),"No scDblFinder scores."));qc_doublet_plot(s())})
  output$qc_doublet_table <- renderDT({validate(need_ui(!is.null(s()$qc_doublets),"No scDblFinder scores."));dt(s()$qc_doublets$summary$groups)})
  output$qc_preview_status <- renderUI({
    st<-s();if(is.null(st$qc_preview)) return(empty_note(if(is.null(st$qc_applied)) "No active exclusion plan; generate a preview." else "A plan was approved. Generate a new preview to refilter."))
    z<-st$qc_preview$summary
    tagList(div(class="qc-preview-total",tags$strong(paste0(z$retained_pct,"% retained")),tags$p(paste(z$retained,"retained ·",z$removed,"would be removed ·",z$overlap_multiple,"meet multiple exclusions"))),
      lapply(z$warnings,function(w) div(class="warning",w)))
  })
  preview_or_applied <- function() {p<-s()$qc_preview;if(is.null(p)) p<-s()$qc_applied;validate(need_ui(!is.null(p),"No preview or approved plan."));p}
  output$qc_retention <- renderPlot({preview_or_applied();qc_retention_plot(s())})
  output$qc_preview_groups <- renderDT({p<-preview_or_applied();dt(p$summary$groups)})
  output$qc_preview_reasons <- renderDT({p<-preview_or_applied();dt(p$summary$reasons)})
  output$qc_preview_cutoffs <- renderDT({p<-preview_or_applied();dt(p$cutoffs)})
  output$qc_post_status <- renderUI({if(is.null(s()$qc_post)) empty_note("Complete clustering and run review.") else div(class="info-strip",s()$qc_post$caveat)})
  output$qc_post_clusters <- renderDT({validate(need_ui(!is.null(s()$qc_post),"Run post-cluster review."));dt(s()$qc_post$clusters)})
  output$qc_pc_plot <- renderPlot({validate(need_ui(!is.null(s()$qc_post),"Run post-cluster review."));qc_pc_plot(s())})
  output$qc_pc_table <- renderDT({validate(need_ui(!is.null(s()$qc_post),"Run post-cluster review."));dt(s()$qc_post$correlations)})
  output$qc_umap_plot <- renderPlot({available("clustered");qc_ready();validate(need_ui(any(is.finite(s()$qc_diagnostics$cells[[input$qc_umap_metric]])),"Metric unavailable."));qc_umap_plot(s(),input$qc_umap_metric)})
  output$download_qc <- downloadHandler(function() "BERLIN_QC_cell_metrics_local.csv",function(file) {
    d<-qc_require(s());z<-cbind(d$cells,as.data.frame(d$flags))
    if(!is.null(s()$qc_preview)) z$preview_retained<-unname(s()$qc_preview$keep[z$cell])
    if(!is.null(s()$qc_applied)) z$approved_retained<-unname(s()$qc_applied$keep[z$cell])
    if(!is.null(s()$qc_doublets)) {i<-match(z$cell,s()$qc_doublets$calls$cell);z$doublet_score<-s()$qc_doublets$calls$score[i];z$doublet_class<-s()$qc_doublets$calls$class[i]}
    write.csv(z,file,row.names=FALSE)
  })
  output$download_qc_report <- downloadHandler(function() paste0("BERLIN_QC_report_",Sys.Date(),".html"),function(file) write_report(s(),file,qc_only=TRUE))
  output$pca_plot <- renderPlot({available("embedded");pca_plot(s())})
  output$umap <- renderPlot({available("clustered");umap_plot(s())})
  dt <- function(x,n=8) {
    if(!ncol(x)) x <- data.frame(Status="No results yet.")
    DT::datatable(x,rownames=FALSE,escape=TRUE,options=list(pageLength=n,scrollX=TRUE,autoWidth=TRUE))
  }
  output$clusters <- renderDT({available("clustered");dt(cluster_table(s()))})
  output$labels <- renderDT({available("clustered");dt(cluster_table(s()))})
  output$group_picker <- renderUI({
    if(!at_least(s(),"clustered")) return(NULL)
    m <- s()$object[[]]
    good <- names(m)[vapply(m,function(x) (is.character(x)||is.factor(x)||is.logical(x)) && length(unique(x))>=2 && length(unique(x))<=50,logical(1))]
    good <- setdiff(good,c("seurat_clusters","cluster_label","simulated_truth",grep("_snn_res\\.",good,value=TRUE)))
    selectInput("group_field","Group by metadata",choices=c("Choose a field"="",good))
  })
  output$composition <- renderPlot({available("clustered");validate(need_ui(!is.null(input$group_field) && nzchar(input$group_field),"Attach metadata and choose a categorical field."));composition_plot(s(),input$group_field)})
  output$marker_table <- renderDT({validate(need_ui(!is.null(s()$markers),"Run marker discovery first."));dt(s()$markers,10)})
  output$gene_plot <- renderPlot({validate(need_ui(!is.null(s()$feature),"Inspect a gene to visualize expression."));feature_plot(s())})
  output$gene_summary <- renderText({if(!is.null(s()$feature)) json(s()$feature$summary,TRUE)})
  output$network <- renderPlot({validate(need_ui(!is.null(s()$connectivity) && nrow(s()$connectivity$table)>0,"No candidate links to plot."));connectivity_plot(s())})
  output$lr_table <- renderDT({validate(need_ui(!is.null(s()$connectivity),"Run ligand–receptor screening first."));dt(s()$connectivity$table)})
  output$audit <- renderDT({dt(audit_table(s()),15)})
  # Connection check after the page first renders: the data-sharing box starts ticked only if the API works.
  api_state <- reactiveVal(list(ok=NA,message="Checking the API connection..."))
  check_api <- function(set_consent=TRUE) {
    st <- tryCatch(api_check(cfg),error=function(e) list(ok=FALSE,message="Connection check failed."))
    api_state(st)
    if(set_consent) updateCheckboxInput(session,"consent",value=isTRUE(st$ok))
    st
  }
  session$onFlushed(function() isolate(check_api()),once=TRUE)
  observeEvent(input$api_recheck,{st<-check_api()
    showNotification(st$message,type=if(isTRUE(st$ok)) "message" else "warning",duration=6)})
  output$agent_status <- renderUI({
    st <- api_state()
    div(class=paste("agent-state",if(isTRUE(st$ok)) "connected" else if(is.na(st$ok)) "" else "offline"),
        icon(if(isTRUE(st$ok)) "plug" else if(is.na(st$ok)) "spinner" else "exclamation-circle"),
        span(if(isTRUE(st$ok)) st$message else if(is.na(st$ok)) st$message else paste("Agent unavailable:",st$message,"Manual tools still work.")),
        if(!is.na(st$ok)) actionLink("api_recheck","Re-check",class="api-recheck") else NULL)
  })
  observeEvent(input$consent,{
    if(isTRUE(input$consent) && isFALSE(api_state()$ok)) showNotification(paste("The API check failed:",api_state()$message),type="warning",duration=8)
  },ignoreInit=TRUE)
  output$conversation <- renderUI({
    msgs <- chat()
    if(!length(msgs)) return(div(class="bubble assistant",tags$p("I can inspect this dataset, call analysis tools, and explain the resulting evidence. Load a dataset, configure your API and enable data sharing to begin.")))
    tagList(lapply(msgs,function(m) div(class=paste("bubble",m$role),span(class="bubble-role",if(m$role=="user") "You" else "Agent"),tags$p(m$content))))
  })
  output$activity <- renderText(activity())
  observeEvent(input$suggest_playbook,{updateTextAreaInput(session,"prompt",value="Run the ordered playbook audit across all 17 stages. Report coverage, confounding/replication blockers and flagged issues. Review the first unresolved check with KB evidence and record a structured advisory decision. Do not apply fixes.")})
  observeEvent(input$suggest_qc,{updateTextAreaInput(session,"prompt",value="Investigate the original dataset: run intensive QC diagnostics, identify evidence-backed potential problems by capture, assess gene-panel availability, distinguish technical problems from real biology, and propose follow-up checks. Do not create an exclusion plan yet.")})
  observeEvent(input$suggest_preview,{updateTextAreaInput(session,"prompt",value="Review QC diagnostics and sensitivity, propose conservative data-aware cutoffs, preview a specific plan with total and per-capture retention and overlapping reasons. Discuss alternate cutoffs and ask me to review the final preview in QC. Do not apply filters.")})
  observeEvent(input$suggest_post,{updateTextAreaInput(session,"prompt",value="Run post-cluster QC review. Identify QC-associated PCs, capture-dominated clusters and depth/stress/mitochondrial differences. Explain biological alternatives and propose follow-up without removing clusters.")})
  observeEvent(input$suggest_run,{updateTextAreaInput(session,"prompt",value="Run the basic pipeline from the current stage. If QC is not approved, run diagnostics and preview conservative thresholds, then stop for my manual approval. After approval run normalization, PCA, clustering/UMAP, markers, and post-cluster QC review. Explain parameters and limitations.")})
  observeEvent(input$suggest_interpret,{updateTextAreaInput(session,"prompt",value="Use the Annotation tools to rank marker-supported cell identities in the confirmed experimental context. Propose a provisional identity for a selected cluster, separate functional state, compare alternatives and contradictory markers, and explicitly ask whether this identity could occur in my experimental design. Never apply labels; wait for manual review.")})
  run_agent <- function(prompt,interpret=FALSE,qc_interpret=FALSE) {
    if(busy()) return()
    if(!isTRUE(input$consent)) {showNotification(if(isFALSE(api_state()$ok)) paste("The agent is unavailable:",api_state()$message) else "Enable aggregate data sharing in API settings before contacting the model.",type="warning",duration=8);return()}
    if(!nzchar(cfg$key) && !identical(Sys.getenv("BERLIN_ALLOW_NO_KEY"),"true")) {showNotification("Configure the API on the server first.",type="warning");return()}
    if(!nzchar(trimws(prompt))) return()
    # An explicit Send authorizes registered tools for that request. Report interpretation is read-only.
    busy(TRUE); on.exit({busy(FALSE);activity("")},add=TRUE)
    before_proposals <- vapply(s()$cell_annotation$proposals,function(p)p$proposal_id,character(1))
    add_chat("user",prompt)
    kind <- if(qc_interpret) "qc_interpretation" else if(interpret) "interpretation" else "chat"
    live_seen <- length(s()$agent$steps); live_call <- NULL; live_n <- 0L
    session$sendCustomMessage("agent_live_reset",list(status="Starting"))
    live_push <- function(tr) {
      new <- if(length(tr$steps)>live_seen) tr$steps[(live_seen+1):length(tr$steps)] else list()
      live_seen <<- length(tr$steps)
      for(st in new) {
        if(identical(st$kind,"tool_call")) {live_call <<- st; next}
        it <- tryCatch(agent_live_item(st,s(),live_call),error=function(e)
          if(identical(st$kind,"tool_result")) list(kind=if(identical(st$ok,"TRUE")) "done" else "failed",title=agent_live_label(st$tool)) else NULL)
        if(!is.null(it)) {if(identical(st$kind,"tool_result")) live_n <<- live_n+1L; session$sendCustomMessage("agent_live_step",it)}
      }
    }
    tryCatch({
      answer <- withProgress(message="Agent is working",value=.1,{
        agent_plan(prompt,s(),cfg,
          execute=function(name,args) {
            if((interpret||qc_interpret) && !name %in% c("inspect_dataset","get_playbook_check","get_playbook_step","next_playbook_check","inspect_annotation_cluster","inspect_annotation_genes","list_annotation_references","compare_annotation_methods"))
              return(list(ok=FALSE,error="Report interpretation is read-only."))
            run(name,args,origin="agent")
          },
          on_update=function(m) {activity(m);incProgress(.045,detail=m)
            session$sendCustomMessage("agent_live_status",list(status=sub("^Contacting model, round","Waiting for the model, round",m)))},
          trace=s()$agent, request_kind=kind,
          on_trace=function(tr) {ns<-s(); ns$agent<-tr; s(ns); live_push(tr)})
      })
      paused <- startsWith(as.character(answer),"[PAUSED] ")
      if(paused) answer <- sub("^\\[PAUSED\\] ","",answer)
      ns<-s(); ns$agent$paused<-paused; s(ns)
      add_chat("assistant",answer)
      session$sendCustomMessage("agent_live_status",list(status=paste0("Finished: ",live_n," step",if(live_n==1) "" else "s"),done=TRUE))
      pending<-Filter(function(p)p$status=="pending_context_review"&&!p$proposal_id %in% before_proposals,s()$cell_annotation$proposals)
      if(length(pending)) {
        add_chat("assistant",paste0(length(pending)," cell identit",if(length(pending)==1) "y is" else "ies are"," waiting for your review. Use the approval card above, or the Annotation tab for details; no label has been applied yet."))
        updateTabsetPanel(session,"analysis_tab",selected="annotation")
      }
      if(qc_interpret) {
        ns<-s();ns$qc_narrative<-list(text=answer,revision=ns$revision)
        s(audit_event(ns,"generate_qc_interpretation",list(model=cfg$model),"OK","agent"))
        updateTabsetPanel(session,"analysis_tab",selected="qc")
      }
      if(interpret) {
        ns <- s();ns$narrative <- list(text=answer,revision=ns$revision)
        s(audit_event(ns,"generate_interpretation",list(model=cfg$model),"OK","agent"))
        updateTabsetPanel(session,"analysis_tab",selected="report")
      }
    },error=function(e){
      session$sendCustomMessage("agent_live_status",list(status="Stopped with an error",done=TRUE,failed=TRUE))
      if(grepl("^Request blocked before sending",conditionMessage(e))) {
        add_chat("assistant",paste("Nothing was sent to the model.",conditionMessage(e),"Cell barcodes, count matrices, per-cell values and R objects are never sent to the model provider."))
        showNotification("Blocked: the request would have sent cell-level data to the model.",type="warning")
      } else {
        add_chat("assistant","The agent could not complete the request. Check server configuration and the executed analysis log; completed tools remain available.")
        showNotification("Agent request failed. Check API settings, model support and connectivity.",type="error")
      }})
  }
  observeEvent(input$pb_review_check,{
    req(input$pb_check)
    run_agent(paste("Review only playbook check",input$pb_check,". If audit stale, refresh it. Fetch check evidence and KB, enumerate all causes, assess measured evidence keys or mark unmeasured, compare candidate fixes including flag only. Record a structured decision using record_playbook_decision. Do not modify analysis or approve filtering."))
  })
  observeEvent(input$pb_review_next,{
    run_agent("Review the next unresolved flagged/review/unavailable playbook check in step order. Refresh audit if stale, call next_playbook_check, review all causes and alternatives and save a structured decision. No analysis changes.")
  })
  observeEvent(input$send,{p <- input$prompt;req(!is.null(p));updateTextAreaInput(session,"prompt",value="");run_agent(p)})
  observeEvent(input$qc_interpret,{
    req(!is.null(s()$qc_diagnostics))
    run_agent("Write a structured, evidence-based QC evaluation of this dataset. Prioritize: (1) critical blockers and missing metadata; (2) dataset and capture-specific findings with measured values; (3) likely technical explanations and plausible biological alternatives; (4) candidate thresholds and sensitivity, clearly distinguish preview from applied filtering; (5) doublet/ambient RNA/upstream QC and post-cluster investigations that are still needed; (6) concrete recommended next steps. Do not execute any analysis or invent results. Treat missing metrics as unavailable rather than zero.",qc_interpret=TRUE)
  })
  output$qc_interpretation <- renderUI({if(is.null(s()$qc_narrative)) empty_note("No saved AI QC evaluation for this revision.") else div(class="narrative",tags$strong(paste("Agent QC evaluation · revision",s()$qc_narrative$revision)),tags$p(s()$qc_narrative$text))})
  observeEvent(input$interpret,{req(at_least(s(),"loaded"));run_agent("Create a final exploratory scientific report interpretation based exclusively on the current aggregate evidence. Discuss playbook coverage and unavailable checks, design and replication risks, evidence-backed QC findings, ranked previews, group-specific exclusions, filter approval, potential technical artifacts and alternatives, remaining QC checks, clustering, top markers, identity ranking, reference method agreement or disagreements, unassigned/pruned and gate-positive fractions, tissue/reference coverage, reference review flags, experimental-context answers, pending versus human-reviewed provisional labels, functional states, connectivity (if present), limitations and appropriate validation. Do not execute analysis or make clinical recommendations.",TRUE)})
  output$narrative <- renderUI({if(is.null(s()$narrative)) empty_note("No interpretation saved for the current revision.") else
    div(class="narrative",tags$strong(paste("AI-assisted interpretation · revision",s()$narrative$revision)),tags$p(s()$narrative$text))})
  output$report <- downloadHandler(function() paste0("BERLIN_report_",Sys.Date(),".html"),function(file){write_report(s(),file)})
  output$download_rds <- downloadHandler(function() "BERLIN_analyzed.rds",function(file){need(s(),"loaded");saveRDS(s()$object,file)})
  output$download_markers <- downloadHandler(function() "BERLIN_markers.csv",function(file){if(is.null(s()$markers)) stop("No markers");write.csv(s()$markers,file,row.names=FALSE)})
  output$download_lr <- downloadHandler(function() "BERLIN_connectivity.csv",function(file){if(is.null(s()$connectivity)) stop("No links");write.csv(s()$connectivity$table,file,row.names=FALSE)})
  annotation_bind(input,output,session,s,busy,manual,run_agent,notify_error,dt)
  agent_gate_bind(input,output,session,s,busy,manual,run_agent)
  reference_bind(input,output,session,s,busy,manual,run_agent,notify_error,dt)
  output$agent_trace <- renderDT({dt(trace_steps_table(s()$agent,400),15)})
  output$download_trace_csv <- downloadHandler(function() "BERLIN_agent_trace.csv",function(file) write.csv(trace_steps_table(s()$agent),file,row.names=FALSE))
  output$download_trace_json <- downloadHandler(function() "BERLIN_agent_trace.json",function(file) {
    tr<-s()$agent
    # Encrypted reasoning blobs are opaque provider data; export readable steps and model-facing items without them.
    reqs<-lapply(tr$requests,function(r) {r$items<-lapply(r$items,function(i) {if(!is.null(i$encrypted_content)) i$encrypted_content<-"[encrypted reasoning omitted]";i});r})
    writeLines(json(list(exported=format(Sys.time(),tz="UTC",usetz=TRUE),steps=tr$steps,requests=reqs),TRUE),file)})
  output$download_audit <- downloadHandler(function() "BERLIN_audit.csv",function(file){write.csv(audit_table(s()),file,row.names=FALSE)})
}
shinyApp(ui,server)
