# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Uploads up to 100 GB by default (processed Seurat objects can be large); set BERLIN_MAX_UPLOAD_GB in ~/.Renviron to change.
# For very large files, "Open a file on this computer" reads the file in place instead of uploading a copy.
options(shiny.maxRequestSize=as.numeric(Sys.getenv("BERLIN_MAX_UPLOAD_GB","100"))*1024^3)
library(shiny)
library(Seurat)
library(Matrix)
library(ggplot2)
library(DT)
source("R/ui_helpers.R")
source("R/plot_pretty.R")
source("R/sex_check.R")
source("R/label_editor.R")
source("R/fig_provenance.R")
source("R/ai_trust.R")
source("R/engine.R")
source("R/cell_cycle.R")
source("R/gene_symbols.R")
source("R/harmonize.R")
source("R/harmonize_levels.R")
source("R/cellchat.R")
source("R/cellchat_views.R")
source("R/gsea.R")
source("R/gsea_views.R")
source("R/figure_explain.R")
source("R/flowchart.R")
source("R/pptx_report.R")
source("R/bio_findings.R")
source("R/feature_explorer.R")
source("R/trajectory.R")
source("R/subset.R")
source("R/import_existing.R")
source("R/umap_styles.R")
source("R/report_figures.R")
source("R/supp_methods.R")
source("R/manuscript_reports.R")
source("R/quarto_export.R")
source("R/figure_export.R")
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
source("R/de_export.R")
source("R/integration.R")
source("R/context_extract.R")
source("R/scflowgate.R")
source("R/survey.R")
source("R/autopilot.R")
source("R/session_log.R")
source("R/live_log.R")
source("R/consensus.R")
source("R/expression_plots.R")
source("R/condition.R")
source("R/cluster_levels.R")
source("R/annotation_agents.R")
source("R/metadata_explorer.R")
source("R/programs.R")
source("R/fig_provenance_wrap.R")  # after every figure file
for(f in sort(list.files("plugins",pattern="\\.R$",full.names=TRUE))) source(f)

ui <- fluidPage(
  tags$head(tags$title("BERLIN-LogiQC"),tags$link(rel="stylesheet",type="text/css",href=www_versioned("styles.css")),tags$script(src=www_versioned("agent_live.js")),tags$meta(name="viewport",content="width=device-width, initial-scale=1")),
  div(class="topbar",div(class="brand",div(class="brand-mark",icon("project-diagram")),div(tags$strong("BERLIN-LogiQC"),tags$small("Agent-assisted single-cell analysis"),tags$small(class="brand-license","\u00a9 2026 Moffitt Cancer Center \u00b7 BSD-3-Clause license"))),
      div(class="header-right",uiOutput("stage_badge"),span(class="research-tag","Research use only"))),
  div(class="workspace",
      div(class="sidebar",
        tags$h5("WORKFLOW"),
        step("1","Load data",
          fileInput("upload",NULL,accept=c(".rds",".csv",".tsv",".txt",".gz",".h5"),buttonLabel="Choose file",placeholder="Counts / Seurat RDS / 10x H5"),
          tags$small(class="muted","A Seurat .rds or 10x .h5 loads automatically when the upload finishes."),
          checkboxInput("clear_prev",tags$span("Fresh analysis: remove earlier clustering, embedding, integration (Harmony) and annotation columns",
            tags$br(),tags$small(class="muted","For subsets of a processed object. Sample, condition and other design columns are kept; the removed columns are listed after loading.")),TRUE),
          uiOutput("prev_cleared_note"),
          tags$details(class="local-path",tags$summary("Open a file on this computer (large files)"),
            tags$small(class="muted","Reads the file where it is, with no upload copy: fastest for multi-GB objects. Paste the full path, e.g. /Users/you/data/object.rds."),
            textInput("local_path",NULL,placeholder="/path/to/file.rds"),action("local_load","Open file")),
          action("load","Load uploaded data"),actionButton("demo","Load simulated demo",class="btn-default wide"),
          actionButton("qc_demo","Load QC challenge demo",class="btn-default wide"),
          tags$details(tags$summary("Attach optional metadata"),fileInput("metadata",NULL,accept=".csv",placeholder="CSV with cell column"),action("attach","Attach metadata")),
          be_capture_import_ui(),
          import_ui(),
          subset_ui(),
          textOutput("source_text")),
        step("2","Quality control",
          tags$p(class="muted","Diagnose → preview → approve before normalization."),
          action("open_playbook","Open QC playbook"),action("open_qc","Open QC workbench"),uiOutput("qc_sidebar")),
        step("3","Normalization & integration",
          radioButtons("norm_method","Method",c("SCTransform (v2)"="sct","LogNormalize"="lognorm"),selected="sct"),
          conditionalPanel("input.norm_method === 'sct'",uiOutput("norm_batch_ui"),
            conditionalPanel("input.norm_batch && input.norm_batch !== 'none'",selectInput("norm_integration","Integration method",choices=setNames(names(integration_methods()),integration_methods()),selected=if(requireNamespace("harmony",quietly=TRUE)) "harmony" else "cca"),
              conditionalPanel("input.norm_integration === 'harmony'",uiOutput("norm_harmony_ui")))),
          radioButtons("norm_cc","Cell-cycle correction",choices=c("None"="none","Regress CC.Difference (S - G2M): keeps cycling vs resting cells apart"="diff",
            "Regress S and G2M scores: removes all cell-cycle signal"="full"),selected="none"),uiOutput("norm_cc_hint"),
          uiOutput("norm_regress_ui"),uiOutput("norm_cov_warn"),
          numericInput("hvg","Variable genes",2000,10,10000,step=100),
          numericInput("scale_factor","Scale factor (log-normalized RNA)",10000,100,1000000,step=1000),
          tags$p(class="muted","PCA, clustering and UMAP use this space for the rest of the analysis; markers and expression plots use log-normalized RNA."),
          action("norm","Normalize & scale")),
        step("4","Dimensionality reduction",
          numericInput("npcs","PCA components",30,3,100),action("pca","Run PCA")),
        step("5","Clustering",
          numericInput("dims","PCs for clustering",20,2,100),
          textInput("res_levels","Resolutions to keep","0.2, 0.5, 1.0, 2.0"),
          numericInput("resolution","Active resolution",0.5,0.01,5,step=.05),
          numericInput("k","Neighbors",20,5,100),
          tags$p(class="muted","All levels are kept (Embedding → Clustering levels); the active one drives markers and annotation."),
          action("cluster","Cluster & UMAP")),
        step("6","Markers",
          numericInput("min_pct","Min expression fraction",0.1,0,1,step=.05),
          numericInput("logfc","Min log-fold change",.25,0,5,step=.05),
          numericInput("max_test","Max cells per identity",1000,30,100000,step=100),
          radioButtons("expr_values","Expression values for markers and plots",c("RNA assay (log-normalized)"="RNA","SCT assay (VST-corrected)"="SCT"),selected="RNA"),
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
                tags$details(class="ctx-methods",open=NA,tags$summary("Fill from a paper's methods text"),
                  textAreaInput("ctx_methods",NULL,"",rows=6,width="100%",placeholder="Paste the methods section (species, tissue, sorting, platform, genotype/treatment). Do not paste patient identifiers."),
                  action("ctx_fill","Draft context from methods"),
                  tags$p(class="muted","Fills this form and the Annotation context form as a draft for you to check, then save. With API sharing on, the pasted text and metadata column names (no data values) go to the model; otherwise a local keyword extraction is used. You can also paste methods into the agent chat and ask it to fill the context."),
                  uiOutput("ctx_draft_ui")),
                div(class="inline-inputs",textInput("pb_species","Species","unknown"),textInput("pb_tissue","Tissue / system","unknown"),
                  textInput("pb_chemistry","Chemistry / pipeline","unknown"),selectInput("pb_modality","Modality",c("RNA only","RNA + ADT","RNA + hashing","RNA + VDJ","RNA + ATAC","Other / unknown"))),
                uiOutput("pb_design_fields"),uiOutput("pb_cmp_note"),textAreaInput("pb_question","Biological question (no identifiers)","",rows=2),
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
              uiOutput("imp_qc_panel"),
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
              panel("Library depth & complexity",fig_output("qc_depth",height=340),fig_output("qc_mito_depth",height=340),
                fig_output("qc_flag_plot",height=360),DTOutput("qc_flag_table")),
              panel("Cell cycle",uiOutput("qc_cc_note"),fig_output("qc_cell_cycle",height=360),DTOutput("qc_cc_table"),
                subtitle="Estimated with every QC run: log-normalization, then Seurat CellCycleScoring with the updated 2019 S and G2M gene lists (mouse genes matched automatically). Adds S.Score, G2M.Score, Phase, Proliferation.Score = (S + G2M)/2 and CC.Difference = S - G2M. To correct for it, choose the cell-cycle option in step 3 (SCTransform)."),
              panel("Capture-level review",DTOutput("qc_groups"),DTOutput("qc_group_map"),fig_output("qc_captures",height=750),
                tags$details(tags$summary("Detailed distributions, top genes and adaptive cutoffs"),
                  DTOutput("qc_distributions"),DTOutput("qc_top_genes"),DTOutput("qc_thresholds")),
                subtitle="Capture labels are mapped to anonymous codes for the agent; actual mapping remains local."),
              panel("Identity and mixture consistency",DTOutput("qc_identity_coverage"),DTOutput("qc_identity_groups"),uiOutput("qc_identity_caveat"),
                subtitle="Optional sex-linked and cross-lineage expression clues; not donor-sex calls, biological labels or doublet calls."),
              panel("Threshold sensitivity",fig_output("qc_sensitivity",height=280),DTOutput("qc_sensitivity_table"),
                subtitle="Compare pooled versus capture-specific MAD filtering; sensitivity shows candidate plans, not applied exclusions."),
              panel("Optional doublet scoring",tags$p("High depth is only a heuristic. scDblFinder estimates candidate multiplets using the confirmed fraction and capture grouping. Requires optional packages and at least 100 eligible cells per group. Run after creating a permissive QC preview if needed."),
                action("qc_doublet_run","Run scDblFinder"),uiOutput("qc_doublet_status"),fig_output("qc_doublet_plot",height=290),DTOutput("qc_doublet_table")),
              be_doubletfinder_panel(),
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
                uiOutput("qc_preview_status"),fig_output("qc_retention",height=300),DTOutput("qc_preview_groups"),
                DTOutput("qc_preview_reasons"),tags$details(tags$summary("Exact preview cutoffs"),DTOutput("qc_preview_cutoffs")),
                actionButton("qc_approve","Review & apply current preview",class="btn-primary"),
                tags$p(class="muted","Approval applies the exact cached preview and invalidates downstream analyses. The agent cannot approve a plan."),
                downloadButton("download_qc","QC cell metrics / flags CSV"),downloadButton("download_qc_report","QC HTML report")),
              panel("Before and after approved filtering",fig_output("qc_plot",height=380),uiOutput("qc_stats")),
              panel("Post-cluster QC review",action("qc_post_run","Review cluster quality and PCs"),uiOutput("qc_post_status"),
                DTOutput("qc_post_clusters"),fig_output("qc_pc_plot",height=300),DTOutput("qc_pc_table"),
                selectInput("qc_umap_metric","QC overlay",choices=c("Mitochondrial %"="mt_pct","UMIs"="umis","Genes"="features","Top 20 %"="top20_pct","Stress %"="stress_pct")),
                fig_output("qc_umap_plot",height=350),
                subtitle="Evaluate capture dominance, low-quality clusters, and correlations between QC metrics and PCs; associations are not proof of a technical artifact."),
              be_cycle_panel()),
            tabPanel("Embedding",value="embedding",
              panel("Principal components",fig_output("pca_plot",height=275)),
              panel("UMAP",uiOutput("norm_status"),fig_output("umap",height=440),subtitle="Embedding: umap. Colour: metadata column cluster_label once labels are saved, otherwise seurat_clusters (the caption under the plot says which)."),
              us_panel(),ug_panel(),
              panel("Cluster composition",DTOutput("clusters"),uiOutput("group_picker"),fig_output("composition",height=290)),
              panel("Batch integration check",uiOutput("int_summary"),
                radioButtons("int_color","Colour UMAPs by",c("Batch"="batch","Cluster"="cluster"),inline=TRUE),
                fig_output("int_umaps",height=420),
                tags$h4("Unintegrated (rows) vs integrated clusters (columns), cells"),DTOutput("int_cluster_tab"),
                downloadButton("download_int_xlsx","Integration check (Excel)"),
                subtitle="Shown when step 3 integrates a batch column: the active, integrated clustering against an unintegrated clustering of the same SCTransform PCA."),
              cl_levels_panel(),
              be_tsne_panel()),
            tabPanel("Markers",value="markers",
              panel("Cluster markers",DTOutput("marker_table"),downloadButton("download_markers","Download marker CSV"),downloadButton("download_de_xlsx","All genes per cluster (Excel)"),
                    subtitle="Exploratory cell-level positive markers, not replicate-level DE."),
              be_overlap_panel(),
              panel("Cell identity review",action("open_annotation_markers","Open annotation"),DTOutput("labels"),
                    subtitle="Review context-aware identity suggestions in Annotation; original graph clusters are retained.")),
            expression_ui(),
            annotation_ui(),
            trajectory_ui(),
            condition_ui(),
            gsea_ui(),
            metadata_ui(),
            cellchat_ui(),
            tabPanel("Report",value="report",
              panel("Reports and Methods for a manuscript",
                tags$p("Three outputs, with figures drawn at their own sizes: a QC report and an analysis report, each opening with summary paragraphs, and a Methods section built from the parameters you used, with references cited by PMID."),
                div(class="inline-inputs",action("rep_ai","Write summary paragraphs with AI"),uiOutput("rep_ai_status")),
                div(class="download-row",downloadButton("rep_qc","1 \u00b7 QC report (HTML)"),downloadButton("rep_analysis","2 \u00b7 Analysis report (HTML)"),
                  downloadButton("rep_methods_md","3 \u00b7 Methods (Markdown)"),downloadButton("rep_methods_html","Methods (HTML, opens in Word)"),
                  downloadButton("rep_supp","Supplementary methods: gene lists (Excel)"),
                  downloadButton("rep_quarto","4 \u00b7 Quarto document + source code (ZIP)"),downloadButton("rep_pptx","6 \u00b7 Slide deck (PowerPoint)")),
                tags$p(class="muted","The Supplementary methods workbook lists every gene list used in this session's analyses (QC gene patterns, cell-cycle genes, reference gates and identity panels, functional programs, TAM subtypes, UCell pathways, annotation evidence, marker dot plots, condition themes, GSEA gene sets and leading edges, CellChat pairs, cluster markers, genes in figures added to the report), with the genes measured in this dataset and each step's settings. It holds gene lists only, no expression values or barcodes."),
                tags$p(class="muted","The analysis report and slide deck lead with the biological findings between the test and reference condition when a comparison design is set. The slide deck (16:9) has an introduction (dataset, design, aims), the analytical pipeline and your inputs, the Methods with references, one results slide per analysis (figure with key points), key findings and an appendix (full flowchart, software). Write the AI summary first if you want it used for the results overview."),
                tags$p(class="muted","The ZIP holds an executable Quarto document that re-runs this session's steps from your data file with the exact BERLIN-LogiQC code used, plus the decisions that cannot be recomputed (your settings and model outputs). Your data is not included."),
                tags$h4("Methods preview"),uiOutput("rep_methods_preview"),
                tags$h4("Figures added to the report"),
                tags$p(class="muted","Every 'Add to report' click under a figure saves that figure as drawn at that moment, so one panel can add several figures (e.g. different genes or styles). Analysis figures go into the analysis report and QC figures into the QC report; all of them go into the slide deck and the Quarto ZIP."),
                uiOutput("rf_list"),
                tags$h4("Analysis flowchart"),
                tags$p(class="muted","Every step run in this session, in order, with the program and version, key parameters, who ran it and when, and your inputs and decisions (orange boxes). Dated, with a figure legend."),
                div(class="download-row",action("rep_flow_draw","Draw analysis flowchart"),downloadButton("rep_flow_html","5 \u00b7 Analysis flowchart (HTML)")),
                uiOutput("rep_flow_ui"),
                subtitle=paste("Without the AI step, each report opens with computed key numbers only. The AI summary uses aggregate statistics only (no matrix, barcodes or sample names)",
                  "and is labelled as AI-written. Methods text and references are not written by the model; PMIDs were checked against PubMed.")),
              panel("Interpretation & export",tags$p("Generate a narrative using aggregate evidence, then download an independent HTML report with plots, methods, audit log and environment."),
                    action("interpret","Generate agent interpretation"),uiOutput("narrative"),be_export_ui(),
                    subtitle="No agent connection is required to export a report.")),
            ai_trust_ui(),
            tabPanel("History",value="history",panel("Executed analysis log",downloadButton("session_log_history","Download session log"),DTOutput("audit"),subtitle="All runs, validated arguments, errors and revision numbers. The session log adds the survey/Autopilot record, agent steps, settings and package versions."),
              panel("Agent decision trace",DTOutput("agent_trace"),div(class="download-row",
                    downloadButton("download_trace_csv","Trace CSV"),downloadButton("download_trace_json","Trace JSON")),
                    subtitle="Every agent request, reasoning summary, tool call with arguments, tool result and answer in this session. Earlier steps are replayed to the model on later requests.")))),
      div(class="agent-side",
          div(class="agent-heading",div(class="agent-avatar",icon("comment-dots")),div(tags$h3("Analysis agent"),tags$p("Tool calling · bounded execution"))),
          uiOutput("agent_status"),
          uiOutput("workflow_next"),
          div(id="agent-live",class="agent-live"),
          uiOutput("agent_gate"),
          tags$details(tags$summary("API & data-sharing settings"),
            uiOutput("api_conn_ui"),
            tags$p(class="muted","Or set BERLIN_API_STYLE (responses, chat or anthropic), BERLIN_API_BASE, BERLIN_MODEL and BERLIN_API_KEY on the server (~/.Renviron)."),
            tags$p("Prompts, aggregate QC, cluster counts, bounded marker/feature, annotation context, bounded reference-mapping and BERLIN gene-set/gate names, marker overlap, cell-cycle, embedding and clustering summaries, and connectivity summaries may be sent to that API. QC capture codes are anonymized; raw expression, cell barcodes, filenames, original capture labels and metadata tables are not intentionally transmitted."),
            checkboxInput("consent","Allow aggregate data and prompts to be sent to the configured API",FALSE)),
          tags$details(class="quick-prompts-box",tags$summary("Suggested requests"),div(class="quick-prompts",
              actionButton("suggest_playbook","Run ordered QC playbook",class="prompt-button"),
              actionButton("suggest_qc","Investigate potential QC problems",class="prompt-button"),
              actionButton("suggest_preview","Recommend & preview QC plan",class="prompt-button"),
              actionButton("suggest_post","Review cluster-specific QC",class="prompt-button"),
              actionButton("suggest_run","Run the basic analysis pipeline",class="prompt-button"),
              actionButton("suggest_interpret","Interpret clusters and markers",class="prompt-button"))),
          div(class="survey-box",
            actionButton("survey_run","Survey all methods",icon=icon("list-check"),class="btn-default wide"),
            radioButtons("survey_mode",NULL,inline=FALSE,selected="auto",choices=c(
              "Autopilot: run everything without stopping"="auto",
              "Evaluate after (stops for your QC approval)"="after",
              "Evaluate each step (stops for QC approval; low-quality data)"="each",
              "No model evaluation (stops for QC approval)"="none")),
            radioButtons("consolidation_mode","Final annotation consolidation",inline=FALSE,selected="single",choices=c(
              "Harmonized: methods + functional programs merged by rules, then 1 agent reviews"="single","3 agents debate (marker biologist, reference analyst, skeptic), a chair decides"="debate")),
            tags$small("Autopilot applies the recommended QC plan and confirms a default annotation context for you (choosing it is your approval), runs everything to the end, then lists each decision and how to undo it. Other modes run every applicable method locally, stopping at your QC approval. Evaluate after: one model pass reads all results at the end. Evaluate each step: a short model check after QC, clustering and annotation that can stop the survey before later steps build on a problem.")),
          div(class="session-log-link",downloadLink("session_log","\u2b07 Download session log"),
            tags$small(" \u2014 what ran, what was skipped or failed and why; send it when something gets stuck. No data, barcodes or API key.")),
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
  # Activity-panel messages carry the server time (date, hour, minute; seconds for ordering within a minute).
  live_send <- function(type,msg) {msg$time <- format(Sys.time(),"%Y-%m-%d %H:%M"); msg$time_full <- format(Sys.time(),"%Y-%m-%d %H:%M:%S %Z"); session$sendCustomMessage(type,msg)}
  fig_export_server(input,output,session)
  s <- reactiveVal(new_state())
  chat <- reactiveVal(list())
  busy <- reactiveVal(FALSE)
  activity <- reactiveVal("")
  cfg <- agent_config()        # replaced for this session only by 'Connect a model' (key kept in memory, never logged)
  server_cfg <- cfg
  approval_id <- reactiveVal(NULL)
  add_chat <- function(role,msg) chat(append(chat(),list(list(role=role,content=as.character(msg)))))
  notify_error <- function(e) showNotification(conditionMessage(e),type="error",duration=8)
  commit_load <- function(counts,source,meta=NULL,origin="manual") {
    old <- s(); ns <- load_counts(old,counts,source,meta); ns$loaded_at <- format(Sys.time(),tz="UTC",usetz=TRUE)
    if(grepl("simulated",source,fixed=TRUE)) ns<-qc_configure(ns,"sample_id","scRNA","called_cells",0)
    if(grepl("simulated",source,fixed=TRUE)) {
      pc<-ns$playbook$context;pc$species<-"synthetic";pc$tissue<-"PBMC-like simulation";pc$chemistry<-"simulated"
      if("donor_id" %in% names(ns$raw[[]])) {pc$donor_field<-"donor_id";pc$condition_field<-"condition";pc$batch_field<-"batch"}
      ns<-pb_configure(ns,pc)
      # The simulated demo has a known design, so its annotation context is filled in instead of asking.
      ns<-ann_configure(ns,"human","blood","unselected",
        model="Simulated PBMC-like demo data (human gene symbols) with T, NK, B and monocyte-like expression programs (no real samples).",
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
  # The file being loaded: an upload, or a file opened in place from this computer (same shape: name + datapath).
  src_file <- reactiveVal(NULL); session$userData$src_file <- src_file
  observeEvent(input$upload,src_file(input$upload),priority=10)
  load_upload <- function() {
    f <- src_file(); req(!busy(),f)
    tryCatch({withProgress(message=paste("Loading",f$name),value=.3,{
       z <- read_input(f); cleared <- character()
       if(isTRUE(input$clear_prev %||% TRUE)) {cleared <- prev_analysis_cols(z$meta); if(length(cleared)) z$meta <- z$meta[,setdiff(names(z$meta),cleared),drop=FALSE]}
       commit_load(z$counts,if(isTRUE(f$local)) "data file on this computer" else "uploaded count data",z$meta)
       st <- s(); st$upload_name <- f$name
       st$prev_cleared <- if(length(cleared)) list(cols=cleared,groups=lapply(prev_analysis_groups(cleared),unname),time=format(Sys.time(),tz="UTC",usetz=TRUE)) else NULL
       if(length(cleared)) st <- audit_event(st,"clear_previous_analysis_columns",list(n=length(cleared)),"OK","manual")
       s(st)
       if(length(cleared)) showNotification(sprintf("Fresh analysis: removed %d columns from an earlier analysis (listed in step 1).",length(cleared)),type="message",duration=8)
    })},error=notify_error)
  }
  ask_replace_or_load <- function(f) {
    if(at_least(s(),"loaded")) showModal(modalDialog(title="Replace the current dataset?",
      paste0("Loading ",f$name," replaces the current dataset and its analysis in this session",
        if(!is.null(s()$upload_name)) paste0(" (",s()$upload_name,")") else "",". Save or download anything you need first."),
      footer=tagList(modalButton("Keep current"),actionButton("load_replace","Load new file",class="btn-primary")),easyClose=TRUE))
    else load_upload()
  }
  observeEvent(input$local_load,{
    f <- tryCatch(local_file_spec(input$local_path),error=function(e) {showNotification(conditionMessage(e),type="error",duration=10); NULL}); req(f)
    src_file(f); showNotification(sprintf("Opening %s (%s) from this computer.",f$name,format_bytes(file.size(f$datapath))),type="message",duration=5)
    if(grepl("\\.(rds|h5)$",tolower(f$name))) ask_replace_or_load(f) else showNotification("Text table selected: press 'Load uploaded data' to load it.",type="message")
  })
  observeEvent(input$load,load_upload())
  output$prev_cleared_note <- renderUI({p <- s()$prev_cleared; req(p)
    tags$details(class="muted-box",tags$summary(sprintf("Removed %d columns from an earlier analysis",length(p$cols))),
      tags$ul(lapply(names(p$groups),function(g) tags$li(tags$b(paste0(sub("_"," ",g),": ")),paste(p$groups[[g]],collapse=", ")))),
      tags$small(class="muted","To keep them, untick the box above and load the file again."))})
  # A Seurat .rds or 10x .h5 loads as soon as its upload finishes (text tables still use the button, since a CSV may be
  # metadata chosen by mistake). If an analysis is already loaded, ask first instead of replacing it.
  observeEvent(input$upload,{
    if(!grepl("\\.(rds|h5)$",tolower(input$upload$name %||% ""))) {
      showNotification(paste0(input$upload$name," uploaded. Press 'Load uploaded data' to load it."),type="message",duration=6); return()}
    ask_replace_or_load(input$upload)
  },ignoreInit=TRUE)
  observeEvent(input$load_replace,{removeModal(); load_upload()})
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
    if(!isTRUE(z$result$ok) && origin=="manual") showNotification(friendly_error(z$local_error,s()),type="error",duration=10)
    if(isTRUE(z$result$ok) && origin=="manual") showNotification(paste(name,"completed"),type="message")
    if(isTRUE(z$result$ok) && origin=="agent") {
      tab <- agent_tab_for(name)
      if(!is.null(tab)) {show_tab(session,tab)
        if(isTRUE(input$live_follow)) session$sendCustomMessage("agent_switch_tab",list(tab=tab))}
    }
    z$result
  }
  manual <- function(name,args,tab) {
    req(!busy())
    withProgress(message=paste("Running",name),value=.4,{
      z <- run(name,args)
      if(isTRUE(z$ok)) show_tab(session,tab)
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
  observeEvent(input$be_sctype,manual("run_berlin_sctype",list(tissue=input$be_tissue,min_markers=input$be_min_markers,min_cluster_score=input$be_sctype_min),"reference"))
  output$be_sctype_summary<-renderDT({req(at_least(s(),"clustered"));z<-ref_compare(s(),"all");if(!nrow(z)) return(dt(data.frame()));dt(z[grepl("ScType",z$method),,drop=FALSE])})
  observeEvent(input$be_list_sets,{
    req(!busy());tryCatch({z<-be_sets(s(),input$be_set_source,input$be_set_query);be_set_catalog(data.frame(set=names(z),genes=lengths(z)))},error=notify_error)
  })
  output$be_set_catalog<-renderDT(dt(be_set_catalog()))
  observeEvent(input$be_overlap_run,manual("run_berlin_marker_overlap",list(source=input$be_set_source,query=input$be_set_query,min_fc=input$be_overlap_fc,min_pct=input$be_overlap_pct,max_p=input$be_overlap_p),"markers"))
  output$be_overlap_table<-renderDT({req(s()$berlin$overlap);dt(s()$berlin$overlap$table)})
  output$be_overlap_csv<-downloadHandler(function() dl_name("marker_overlap",ext="csv"),function(file){req(s()$berlin$overlap);write.csv(s()$berlin$overlap$table,file,row.names=FALSE)})
  observeEvent(input$be_custom_sets_save,{
    req(!busy(),input$be_custom_sets_file);tryCatch({ns<-be_custom_sets(s(),read.csv(input$be_custom_sets_file$datapath,stringsAsFactors=FALSE));ns$revision<-ns$revision+1L;ns$narrative<-NULL;s(audit_event(ns,"register_berlin_gene_sets",list(n=length(ns$berlin$custom_sets)),"OK","manual"))},error=notify_error)
  })
  observeEvent(input$be_dot_run,{mode<-input$be_dot_mode %||% "lineage"
    if(identical(mode,"list")) manual("run_berlin_dotplot",list(genes=input$be_dot_genes),"expression")
    else if(identical(mode,"lineage")) {if(!length(input$expr_lineage)) {showNotification("Choose at least one lineage gene set.",type="warning");return()}
      manual("run_lineage_dotplot",list(groups=paste(input$expr_lineage,collapse=",")),"expression")}
    else manual("run_marker_dotplot",list(top_n=input$be_dot_top %||% 3),"expression")})
  output$expr_species<-renderText({req(at_least(s(),"loaded"));paste0("Gene symbols: ",lineage_species(s())," (from the annotation context, or symbol case when not confirmed).")})
  # Violin plots: gene list follows the latest dot heatmap; plot drawn on request.
  expr_last<-reactiveVal(list(universe="",genes=NULL))
  observe({st<-s();if(is.null(st$object)) return()
    uni<-paste(nrow(st$object),head(rownames(st$object),1));g<-st$berlin$dotplot$genes;last<-isolate(expr_last())
    if(!identical(uni,last$universe)||!identical(g,last$genes)) {
      updateSelectizeInput(session,"expr_vln_genes",choices=rownames(st$object),selected=if(length(g)) head(g,6) else isolate(input$expr_vln_genes),server=TRUE)
      if(!identical(uni,last$universe)) updateSelectizeInput(session,"feature_genes",choices=rownames(st$object),selected=isolate(input$feature_genes),server=TRUE)
      expr_last(list(universe=uni,genes=g))}})
  output$expr_vln_group_ui<-renderUI({req(at_least(s(),"clustered"));f<-expr_group_fields(s());cur<-isolate(input$expr_vln_group)
    selectInput("expr_vln_group","Group by",choices=c("Cluster (with identity)"="cluster",f),selected=if(!is.null(cur)&&cur %in% c("cluster",f)) cur else "cluster")})
  output$expr_vln_split_ui<-renderUI({req(at_least(s(),"clustered"));f<-expr_group_fields(s());f<-f[vapply(f,function(k) length(unique(s()$object[[k]][,1]))<=6,TRUE)]
    cur<-isolate(input$expr_vln_split);selectInput("expr_vln_split","Split by (e.g. condition)",choices=c("None"="none",f),selected=if(!is.null(cur)&&cur %in% c("none",f)) cur else "none")})
  expr_vln<-reactiveVal(NULL)
  observeEvent(input$expr_vln_run,{req(at_least(s(),"clustered"))
    if(!length(input$expr_vln_genes)) {showNotification("Choose genes for the violin plots.",type="warning");return()}
    expr_vln(list(genes=input$expr_vln_genes,group=input$expr_vln_group %||% "cluster",split=input$expr_vln_split %||% "none",style=input$expr_vln_style %||% "dots"))
    live_log("violin",genes=length(input$expr_vln_genes),group=input$expr_vln_group,split=input$expr_vln_split)})
  expr_vln_fig<-reactive({v<-expr_vln();req(v,at_least(s(),"clustered"));expr_violin(s(),v$genes,v$group,v$split,v$style)})
  expr_vln_dims<-reactive({v<-expr_vln();req(v);ng<-if(identical(v$group,"cluster")) length(unique(s()$object$seurat_clusters)) else length(unique(s()$object[[v$group]][,1]))
    expr_violin_size(length(v$genes),ng*(if(identical(v$split,"none")) 1 else 1.6))})
  output$expr_vln_plot_ui<-renderUI({req(expr_vln());fig_output("expr_vln_fig",height=paste0(round(96*expr_vln_dims()[["height"]]),"px"))})
  output$expr_vln_fig <- fig_render("expr_vln_fig",expr_vln_fig(),bg="white",size=function() expr_vln_dims())
  output$be_dot_group_ui<-renderUI({req(at_least(s(),"clustered"));f<-expr_group_fields(s());cur<-isolate(input$be_dot_group)
    selectInput("be_dot_group","Rows: group by",choices=c("Cluster (with identity)"="cluster",f),selected=if(!is.null(cur)&&cur %in% c("cluster",f)) cur else "cluster")})
  output$be_dot_split_ui<-renderUI({req(at_least(s(),"clustered"));f<-expr_group_fields(s());f<-f[vapply(f,function(k) length(unique(s()$object[[k]][,1]))<=6,TRUE)]
    d<-s()$condition$design$condition_field;cur<-isolate(input$be_dot_split)
    selectInput("be_dot_split","Then split by (e.g. genotype / treatment)",choices=c("None"="none",f),selected=if(!is.null(cur)&&cur %in% c("none",f)) cur else if(!is.null(d)&&d %in% f) d else "none")})
  output$be_dot_plot_ui<-renderUI({req(s()$berlin$dotplot);fig_output("be_dot_fig",height=paste0(round(96*be_dot_size(s(),input$be_dot_group,input$be_dot_split,identical(input$be_dot_orient,"rows"))[["height"]]),"px"))})
  output$be_dot_fig <- fig_render("be_dot_fig",{req(s()$berlin$dotplot);be_dot_fig(s(),input$be_dot_color %||% "scaled",style=input$be_dot_style %||% "scpubr",
    group_by=input$be_dot_group %||% "cluster",split_by=input$be_dot_split %||% "none",flip=identical(input$be_dot_orient,"rows"))},bg="white",
    size=function() be_dot_size(s(),input$be_dot_group,input$be_dot_split,identical(input$be_dot_orient,"rows")))
  be_dot_view_table<-reactive({d<-s()$berlin$dotplot;req(d);g<-input$be_dot_group %||% "cluster";sp<-input$be_dot_split %||% "none"
    if(identical(g,"cluster") && identical(sp,"none")) return(NULL)
    be_dot_rows_table(s(),d$genes %||% unique(d$table$gene),be_dot_rows(s(),g,sp))})
  output$be_dot_csv<-downloadHandler(function() dl_name("dot_heatmap_table",ext="csv"),function(file) {req(s()$berlin$dotplot);v<-be_dot_view_table()
    write.csv(if(is.null(v)) s()$berlin$dotplot$table else {names(v)[names(v)=="cluster"]<-"row";v},file,row.names=FALSE)})
  output$be_dot_table<-renderDT({req(s()$berlin$dotplot);v<-be_dot_view_table();if(!is.null(v)) {names(v)[names(v)=="cluster"]<-"row";return(dt(v))}
    x<-s()$berlin$dotplot$table;ids<-unique(x$cluster)
    idn<-setNames(vapply(ids,function(k) cl_identity(s(),k),""),ids); dt(cbind(cluster=x$cluster,identity=unname(idn[x$cluster]),x[,setdiff(names(x),"cluster"),drop=FALSE]))})
  output$be_dot_missing<-renderText({req(s()$berlin$dotplot);d<-s()$berlin$dotplot;m<-d$missing;n<-d$note %||% ""
    paste(c(if(length(m)&&!grepl("not measured",n)) paste("Not measured in this dataset:",paste(m,collapse=", ")),if(nzchar(n)) paste0("Gene symbols ",n,".")),collapse="  ")})
  observeEvent(input$be_cycle_run,manual("score_berlin_cell_cycle",list(),"qc"))
  output$be_cycle_table<-renderDT({req(s()$berlin$cycle);dt(s()$berlin$cycle$table)})
  observeEvent(input$be_tsne_run,manual("run_berlin_tsne",list(dims=input$be_tsne_dims,perplexity=input$be_tsne_perp),"embedding"))
  output$be_tsne_fig <- fig_render("be_tsne_fig",{req(s()$berlin$tsne);Seurat::DimPlot(s()$object,reduction="tsne",group.by=if(at_least(s(),"clustered")) "seurat_clusters" else "orig.ident")})
  observeEvent(input$be_res_run,manual("compare_berlin_resolutions",list(resolutions=input$be_res_values),"embedding"))
  observeEvent(input$be_reg_run,manual("preview_berlin_regression",list(covariate=input$be_reg_cov,dims=20),"qc"))
  output$be_reg_table<-renderDT({req(s()$berlin$regression);dt(s()$berlin$regression$table)})
  output$be_res_table<-renderDT({req(s()$berlin$resolutions);dt(s()$berlin$resolutions$table)})
  observeEvent(input$be_gate_save,{
    req(!busy(),input$be_gate_file);tryCatch({ns<-be_register_gate(s(),read.csv(input$be_gate_file$datapath,stringsAsFactors=FALSE),input$be_gate_id,input$be_gate_label,input$be_gate_species);ns$revision<-ns$revision+1L;ns$narrative<-NULL;s(audit_event(ns,"register_berlin_gate",list(id=input$be_gate_id),"OK","manual"))},error=notify_error)
  })
  output$be_legacy_gate_select<-renderUI({selectInput("be_legacy_gate_selected","Original BERLIN signature",choices=names(be_original_signatures()))})
  observeEvent(input$be_legacy_gate_run,{req(input$be_legacy_gate_selected);manual("run_berlin_signature_gate",list(signature_id=input$be_legacy_gate_selected,pos_thr=input$be_gate_pos,neg_thr=input$be_gate_neg),"reference")})
  output$be_gate_select<-renderUI(selectInput("be_gate_selected","Registered model",choices=names(s()$berlin$custom_gates)))
  observeEvent(input$be_gate_run,{req(input$be_gate_selected);manual("run_berlin_custom_scgate",list(id=input$be_gate_selected,pos_thr=input$be_gate_pos,neg_thr=input$be_gate_neg),"reference")})
  observeEvent(input$be_df_run,manual("score_berlin_doubletfinder",list(expected_rate=input$be_df_rate,pK=input$be_df_pk,pcs=input$be_df_pcs),"qc"))
  output$be_df_table<-renderDT({req(s()$berlin$df);dt(s()$berlin$df$table)})
  output$be_meta_csv<-downloadHandler(function() dl_name("extended_metadata",ext="csv"),function(file){need(s(),"loaded");q<-be_export(s());write.csv(data.frame(cell=colnames(q),q[[]],check.names=FALSE),file,row.names=FALSE)})
  output$be_full_rds<-downloadHandler(function() dl_name("extended_seurat",ext="rds"),function(file){need(s(),"loaded");saveRDS(be_export(s()),file)})
  output$be_h5<-downloadHandler(function() dl_name("extended",ext="h5Seurat"),function(file){need(s(),"loaded");ref_require("SeuratDisk");tmp<-tempfile(fileext=".h5Seurat");on.exit(unlink(tmp));SeuratDisk::SaveH5Seurat(be_export(s()),filename=tmp,overwrite=TRUE,verbose=FALSE);if(!file.copy(tmp,file,overwrite=TRUE))stop("H5Seurat export copy failed.")})
  output$be_subset_choice<-renderUI({req(at_least(s(),"clustered"));selectInput("be_subset","Graph cluster",choices=ann_cluster_ids(s()))})
  output$be_subset_rds<-downloadHandler(function() dl_name("cluster_subset",ext="rds"),function(file){req(input$be_subset);need(s(),"clustered");q<-be_export(s());cells<-colnames(q)[as.character(q$seurat_clusters)==input$be_subset];if(!length(cells))stop("Select a cluster.");saveRDS(subset(q,cells=cells),file)})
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
    d<-s()$context_draft$fields;sel<-function(f) if(!is.null(d[[f]])&&d[[f]] %in% good) d[[f]] else c[[f]]
    div(class="inline-inputs",selectInput("pb_donor","Biological donor",choices=ch,selected=sel("donor_field")),
      selectInput("pb_condition","Condition / group",choices=ch,selected=sel("condition_field")),
      selectInput("pb_batch","Technical batch",choices=ch,selected=sel("batch_field")))
  })
  # ---- Draft context from methods text (filled into the forms; the researcher saves) ----
  observeEvent(input$ctx_fill,{
    req(!busy(),at_least(s(),"loaded"))
    use_model<-isTRUE(input$consent)&&!isFALSE(api_state()$ok)
    tryCatch({
      id<-showNotification(if(use_model) "Reading the methods text with the model..." else "Reading the methods text (offline keyword extraction)...",duration=NULL)
      on.exit(removeNotification(id),add=TRUE)
      ns<-ctx_draft_from_methods(s(),input$ctx_methods,use_model=use_model)
      s(audit_event(ns,"draft_context_from_methods",list(characters=nchar(input$ctx_methods)),"OK","manual",ns$context_draft$source))
    },error=notify_error)
  })
  ctx_filled<-reactiveVal("")
  observeEvent(s()$context_draft$id,{
    d<-s()$context_draft;req(!is.null(d),!identical(ctx_filled(),d$id));ctx_filled(d$id);f<-d$fields
    if(!is.null(f$species)) updateTextInput(session,"pb_species",value=f$species)
    if(!is.null(f$tissue)) updateTextInput(session,"pb_tissue",value=f$tissue)
    if(!is.null(f$chemistry)) updateTextInput(session,"pb_chemistry",value=f$chemistry)
    if(!is.null(f$modality)) updateSelectInput(session,"pb_modality",selected=f$modality)
    if(!is.null(f$question)) updateTextAreaInput(session,"pb_question",value=f$question)
    if(!is.null(f$expected_cell_types)) updateTextInput(session,"pb_expected",value=f$expected_cell_types)
    if(!is.null(f$donor_field)) updateSelectInput(session,"pb_donor",selected=f$donor_field)
    if(!is.null(f$condition_field)) updateSelectInput(session,"pb_condition",selected=f$condition_field)
    if(!is.null(f$batch_field)) updateSelectInput(session,"pb_batch",selected=f$batch_field)
    if(!is.null(f$organism)) updateSelectInput(session,"ann_organism",selected=f$organism)
    if(!is.null(f$specimen)) updateSelectInput(session,"ann_specimen",selected=f$specimen)
    if(!is.null(f$enrichment)) updateSelectInput(session,"ann_enrichment",selected=f$enrichment)
    if(!is.null(f$model)) updateTextAreaInput(session,"ann_model",value=f$model)
    if(!is.null(f$expected)) updateSelectizeInput(session,"ann_expected",selected=f$expected)
    if(!is.null(f$unexpected)) updateSelectizeInput(session,"ann_unexpected",selected=f$unexpected)
    if(!is.null(f$notes)) updateTextAreaInput(session,"ann_notes",value=f$notes)
    showNotification("Context draft filled in. Check the fields, then Save study context (Playbook) and Confirm annotation context (Annotation).",type="message",duration=10)
  })
  output$ctx_draft_ui<-renderUI({
    d<-s()$context_draft;if(is.null(d)) return(NULL);z<-ctx_draft_table(d)
    div(class="ctx-draft",tags$p(tags$strong("Draft filled in \u2014 not saved yet. "),paste0(d$source," \u00b7 ",d$time,". Check each field below against the text, edit if needed, then click Save study context here and Confirm annotation context in the Annotation tab.")),
      tags$table(class="int-table",tags$thead(tags$tr(tags$th("Field"),tags$th("Drafted value"),tags$th("Supporting text"))),
        tags$tbody(lapply(seq_len(nrow(z)),function(i) tags$tr(tags$td(z$field[i]),tags$td(z$value[i]),tags$td(class="muted",z$evidence[i]))))),
      if(any(!c("species","specimen","enrichment") %in% names(d$fields))) tags$p(class="int-warn",paste("Not found in the text:",paste(c(species="species",specimen="specimen",enrichment="sorting/enrichment")[setdiff(c("species","specimen","enrichment"),names(d$fields))],collapse=", "),"\u2014 fill these in yourself.")))
  })
  output$pb_upstream_template <- downloadHandler(function() dl_name("upstream_metrics_template",ext="csv"),function(file) {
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
  output$pb_export_masks <- downloadHandler(function() dl_name("QC_approved_version_masks_local",ext="csv"),function(file) {
    st<-s();need(st,"loaded");cells<-colnames(st$raw)
    z<-data.frame(cell=cells)
    for(n in names(st$playbook$versions)) z[[n]]<-unname(st$playbook$versions[[n]]$applied$keep[cells])
    write.csv(z,file,row.names=FALSE)
  })
  output$pb_original_rds <- downloadHandler(function() dl_name("original_RNA_object",ext="rds"),function(file) {need(s(),"loaded");saveRDS(s()$raw,file)})
  output$pb_ledger_csv <- downloadHandler(function() dl_name("playbook_ledger",ext="csv"),function(file) write.csv(pb_ledger(s()),file,row.names=FALSE))
  output$pb_ledger_json <- downloadHandler(function() dl_name("playbook_audit",ext="json"),function(file) {
    p<-s()$playbook
    # local structured audit export; excludes stored per-cell masks and original donor/capture identifiers.
    obj<-list(kb_version=pb_kb$version,current=pb_is_current(s()),run=p$run,history=p$history,decisions=p$decisions,
      versions=pb_versions_table(s()),comparison=if(is.null(p$comparison)) NULL else list(ranking=p$comparison$ranking,target=p$comparison$target,caveat=p$comparison$caveat))
    writeLines(json(obj,TRUE),file,useBytes=TRUE)
  })
  output$pb_kb_export <- downloadHandler(function() dl_name("qc_playbook",ext="json"),function(file) file.copy("knowledge/qc_playbook.json",file,overwrite=TRUE))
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
  norm_form <- function() {m<-input$norm_method %||% "sct";b<-if(identical(m,"sct")) input$norm_batch %||% "none" else "none"
    integ<-input$norm_integration %||% "cca"
    list(nfeatures=input$hvg,scale_factor=input$scale_factor,method=m,batch_field=b,integration=integ,
      regress={r<-unique(c(switch(input$norm_cc %||% "none",diff="CC.Difference",full=c("S.Score","G2M.Score"),character()),setdiff(input$norm_regress,norm_cc_terms)))
        if(length(r)) paste(r,collapse=",") else "none"},
      harmony_vars=if(identical(integ,"harmony") && !identical(b,"none") && length(setdiff(input$norm_harmony_vars,b))) paste(setdiff(input$norm_harmony_vars,b),collapse=",") else "none")}
  output$norm_cc_hint <- renderUI({cc<-s()$qc_diagnostics$cell_cycle; if(is.null(cc)) return(tags$small(class="muted","Run QC diagnostics to see how many cells are cycling."))
    tags$small(class="muted",paste0("QC estimate: ",cc$overall$cycling_pct,"% of cells in S or G2M",if(nrow(cc$by_group)>1) paste0(" (",min(cc$by_group$cycling_pct),"-",max(cc$by_group$cycling_pct),"% across captures)") else "",
      ". With SCTransform the terms are passed as vars.to.regress (vst.flavor v2); with log-normalization they are regressed in ScaleData."))})
  output$qc_cc_note <- renderUI({cc<-s()$qc_diagnostics$cell_cycle; if(is.null(cc)) return(empty_note("Run QC diagnostics to estimate the cell cycle.")); o<-cc$overall
    tags$p(paste0(o$cycling_pct,"% of ",format(o$cells,big.mark=",")," cells are in S or G2M (G1 ",o$G1_pct,"%, S ",o$S_pct,"%, G2M ",o$G2M_pct,"%). Genes measured: ",
      cc$genes$s_used,"/",cc$genes$s_total," S and ",cc$genes$g2m_used,"/",cc$genes$g2m_total," G2M."))})
  output$qc_cell_cycle <- fig_render("qc_cell_cycle",{req(s()$qc_diagnostics$cell_cycle);qc_cell_cycle_plot(s())},bg="white",size=function() c(width=11,height=4.8))
  output$qc_cc_table <- renderDT({cc<-s()$qc_diagnostics$cell_cycle;req(cc);dt(cc$by_group,12)})
  output$norm_regress_ui <- renderUI({req(at_least(s(),"loaded"));ch<-setdiff(norm_regress_choices(s()),norm_cc_terms);cur<-isolate(input$norm_regress)
    lab<-setNames(ch,ifelse(ch=="CC.Difference","Cell cycle: S - G2M difference (keeps cycling cells)",ifelse(ch=="S.Score","Cell cycle: S score",ifelse(ch=="G2M.Score","Cell cycle: G2M score",ch))))
    tagList(selectizeInput("norm_regress","Regress out (optional)",choices=lab,selected=intersect(cur,ch),multiple=TRUE,options=list(plugins=list("remove_button"),placeholder="e.g. cell cycle, percent.mt")),
      tags$small(class="muted","Removed from SCTransform residuals (or scaled data) before PCA. Use the cell-cycle option above for S / G2M terms."))})
  output$norm_harmony_ui <- renderUI({req(at_least(s(),"loaded"));f<-norm_correction_choices(s(),input$norm_batch);cur<-isolate(input$norm_harmony_vars)
    selectizeInput("norm_harmony_vars","Harmony: also correct for",choices=f,selected=intersect(cur,f),multiple=TRUE,options=list(plugins=list("remove_button"),placeholder="e.g. sex"))})
  output$norm_cov_warn <- renderUI({req(at_least(s(),"loaded"));f<-norm_form()
    w<-tryCatch(norm_covariate_warnings(s(),norm_parse_vars(f$regress),norm_parse_vars(f$harmony_vars)),error=function(e) character())
    b<-if(!identical(f$batch_field,"none") && f$batch_field %in% norm_protected(s())) paste0("'",f$batch_field,"' is the condition you compare: integrating over it removes the differences you want to test.") else character()
    w<-c(b,w); if(!length(w)) return(NULL); tagList(lapply(w,function(x) tags$p(class="int-warn",x)))})
  observeEvent(input$norm,manual("normalize",norm_form(),"embedding"))
  # ---- Expression values (RNA or SCT) for markers, dot heatmaps, violins, per-cluster FindMarkers ----
  observeEvent(input$expr_values,{if(identical(input$expr_values,s()$expr_values %||% "RNA")) return()
    tryCatch({ns<-set_expression_values(s(),input$expr_values);s(audit_event(ns,"set_expression_values",list(values=input$expr_values),"OK","manual"))},
      error=function(e) {notify_error(e);updateRadioButtons(session,"expr_values",selected="RNA")})},ignoreInit=TRUE)
  # ---- Functional programs ----
  observeEvent(input$prog_run,withProgress(message="Scoring functional programs",value=.3,
    manual("score_functional_programs",list(groups=if(length(input$prog_groups)) paste(input$prog_groups,collapse=",") else "default",
      custom=if(nzchar(trimws(input$prog_custom %||% ""))) input$prog_custom else "none"),"reference")))
  output$prog_status <- renderUI({z<-s()$programs; if(is.null(z)) return(empty_note("Not scored yet (the survey and Autopilot score the default programs)."))
    tags$p(class="muted",paste0(z$method," on the ",expr_assay_label(z$assay),"; ",length(z$labels)," programs."))})
  output$prog_heat <- fig_render("prog_heat",{req(s()$programs);prog_heatmap(s())},bg="white")
  output$prog_table <- renderDT({z<-s()$programs;req(z);dt(z$table,12)})
  # ---- Macrophage (TAM) subtypes ----
  output$tam_clusters_ui <- renderUI({req(at_least(s(),"clustered"));ks<-unique(as.character(s()$object$seurat_clusters));ks<-ks[order(suppressWarnings(as.numeric(ks)),ks)]
    selectizeInput("tam_clusters","Clusters",choices=c("Auto (macrophage-like)"="auto",setNames(ks,vapply(ks,function(k) {id<-cl_identity(s(),k);if(id=="not annotated") paste("Cluster",k) else paste0(k," \u00b7 ",id)},""))),
      selected="auto",multiple=TRUE,options=list(plugins=list("remove_button")))})
  observeEvent(input$tam_run,{cl<-setdiff(input$tam_clusters %||% "auto","auto");manual("score_tam_subtypes",list(clusters=if(length(cl)) paste(cl,collapse=",") else "auto"),"reference")})
  output$tam_status <- renderUI({z<-s()$tam; if(is.null(z)) return(empty_note("Not scored yet. The survey and Autopilot run it when macrophage-like clusters exist."))
    tags$p(class="muted",paste0("Clusters ",paste(z$clusters,collapse=", ")," (",z$reason,"); ",z$method," on the ",expr_assay_label(z$assay),". Genes measured per subset: ",
      paste0(z$labels,": ",unlist(z$genes_used)[names(z$labels)],collapse=", "),"."))})
  output$tam_plot <- fig_render("tam_plot",{req(s()$tam);tam_plot(s())},bg="white")
  output$tam_table <- renderDT({z<-s()$tam;req(z);dt(z$table,10)})
  # ---- Clustering levels ----
  output$cl_status <- renderUI({z<-s()$clustering; if(is.null(z)) return(empty_note("Cluster the data (step 5) to build the levels."))
    tags$p(paste0("Kept resolutions: ",paste(cl_fmt(z$levels),collapse=", "),". Active: ",cl_fmt(z$active)," (",length(unique(s()$object$seurat_clusters))," clusters)."))})
  output$cl_summary <- renderDT({z<-s()$clustering;req(z);x<-z$summary;x$active<-ifelse(x$resolution==z$active,"\u2713 active","");dt(x,8)})
  output$cl_plot <- fig_render("cl_plot",{req(s()$clustering);if(identical(input$cl_view,"umap")) cl_umap_grid(s()) else cl_tree_plot(s())},bg="white")
  output$cl_marker_level_ui <- renderUI({z<-s()$clustering;req(z);ch<-setNames(as.character(z$levels),paste("res",cl_fmt(z$levels)))
    selectInput("cl_marker_level","Level",choices=c(ch,"All levels"="all"),selected=cmp_sel("cl_marker_level",c(ch,"all"),"all"))})
  output$cl_active_ui <- renderUI({z<-s()$clustering;req(z);ch<-setNames(as.character(z$levels),paste("res",cl_fmt(z$levels)))
    selectInput("cl_active","Active level",choices=ch,selected=as.character(z$active))})
  observeEvent(input$cl_markers_run,withProgress(message="Markers at each level",value=.3,manual("run_cluster_level_markers",list(resolution=input$cl_marker_level %||% "all",top_n=5),"embedding")))
  output$cl_markers <- renderDT({z<-s()$clustering;req(z,length(z$markers));x<-do.call(rbind,Filter(is.data.frame,z$markers));req(is.data.frame(x),nrow(x));rownames(x)<-NULL
    x$matching_active_cluster<-vapply(seq_len(nrow(x)),function(i) cmp_group_identity(s(),paste0("level:",x$resolution[i]),x$cluster[i]),"")
    dt(x[,c("resolution","cluster","matching_active_cluster","cells","top_markers")],12)})
  observeEvent(input$cl_set_active,{req(input$cl_active);manual("set_active_cluster_level",list(resolution=as.numeric(input$cl_active)),"embedding")})
  # ---- Model-based annotation steps (agent marker reading, three-agent debate) ----
  model_step <- function(label,f,audit_name) {
    if(busy()) {showNotification("The agent is still working on a previous request; wait for it to finish.",type="warning");return(FALSE)}
    if(!isTRUE(input$consent)) {showNotification("Enable aggregate data sharing in API settings before contacting the model.",type="warning",duration=8);return(FALSE)}
    if(!nzchar(cfg$key) && !isTRUE(cfg$no_key_ok) && !identical(Sys.getenv("BERLIN_ALLOW_NO_KEY"),"true")) {showNotification("Connect a model first (Agent panel \u2192 API settings \u2192 Connect a model).",type="warning");return(FALSE)}
    busy(TRUE); on.exit(busy(FALSE),add=TRUE)
    live_send("agent_live_reset",list(status=label)); live_log("model_step_start",step=audit_name)
    ns <- tryCatch(withProgress(message=label,value=.15,f(s(),function(m) {incProgress(.1,detail=m);live_send("agent_live_status",list(status=m))})),
      error=function(e) {live_log("model_step_error",step=audit_name,error=conditionMessage(e));showNotification(paste(label,"failed:",conditionMessage(e)),type="error",duration=12);NULL})
    if(is.null(ns)) {live_send("agent_live_status",list(status=paste(label,"failed"),done=TRUE));return(FALSE)}
    ns$revision<-ns$revision+1L; ns$narrative<-NULL; s(audit_event(ns,audit_name,list(model=cfg$model),"OK","agent"))
    live_send("agent_live_status",list(status=paste(label,"finished"),done=TRUE)); live_log("model_step_done",step=audit_name); TRUE
  }
  agent_marker_step <- function(force=TRUE) {
    if(!at_least(s(),"clustered") || is.null(s()$markers)) {showNotification("Find cluster markers first.",type="warning");return(FALSE)}
    if(!force && !is.null(s()$cell_annotation$agent_markers)) return(TRUE)
    model_step("Agent reading marker genes",function(st,progress) ann_agent_markers(st,config=cfg),"agent_marker_annotation")
  }
  debate_step <- function() {
    ok <- model_step("Three-agent debate",function(st,progress) {st<-ann_debate(st,config=cfg,on_progress=progress); ann_stage_debate(st)},"annotation_debate")
    if(isTRUE(ok)) {d<-s()$cell_annotation$debate
      add_chat("assistant",paste0("Three-agent debate finished",if(!d$chair) " (chair unavailable; majority vote)" else "",". ",d$staged %||% 0," of ",nrow(d$final),
        " identities staged for your approval.\n\n| Cluster | Final identity | Agreement | Why |\n|---|---|---|---|\n",
        paste0("| ",d$final$cluster," | ",d$final$final_label," | ",d$final$agreement," | ",gsub("\\|","/",d$final$justification)," |",collapse="\n"),
        if(length(d$stage_errors)) paste0("\n\nNot staged: ",paste(head(d$stage_errors,5),collapse="; ")) else ""))}
    ok
  }
  harmonize_step <- function() {
    if(is.null(s()$cell_annotation$ranking)) {st<-tryCatch(dispatch(s(),"rank_cell_identities",list(),"manual"),error=function(e) NULL); if(!is.null(st$state)) s(st$state)}
    ok <- model_step("AI-harmonized annotation",function(st,progress) {progress("Merging methods and functional programs");st<-harmonize_annotation(st)
      progress("Model reviews the harmonized labels");st<-ann_ai_harmonize(st,config=cfg);ann_stage_harmonized(st)},"annotation_harmonize")
    if(!isTRUE(ok)) {st<-tryCatch(ann_stage_harmonized(harmonize_annotation(s())),error=function(e) NULL); if(!is.null(st)) {s(st); ok<-"rules"}}
    h<-harm_current(s()); if(!is.null(h)) add_chat("assistant",paste0("Harmonized annotation (",s()$cell_annotation$harmonized$source,"): ",
      s()$cell_annotation$harmonized$staged %||% 0," of ",nrow(h)," labels staged for your approval.\n\n| Cluster | Label | Confidence | Identity evidence | State evidence |\n|---|---|---|---|---|\n",
      paste0("| ",h$cluster," | ",h$harmonized_label," | ",h$confidence," | ",gsub("\\|","/",h$identity_basis)," | ",gsub("\\|","/",h$state_basis)," |",collapse="\n")))
    ok
  }
  session$userData$harmonize_step <- harmonize_step
  session$userData$levels_ai_step <- function() model_step("Harmonized annotation at every resolution",
    function(st,progress) harmonize_all_levels(st,"all",ai=TRUE,config=cfg,send=getOption("berlin.send",post_api),progress=progress,mode=input$harm_levels_mode %||% "full"),"annotation_harmonize_levels")
  single_consolidation_prompt <- paste("Review all annotation evidence and assign identities. Call get_annotation_consensus,",
    "inspect clusters where methods disagree (several in one round), then propose an identity for EVERY cluster with propose_cell_identity",
    "(marker-panel candidate_id for the consensus lineage, finer state in state_id or rationale; unassigned when fewer than two methods agree or a flag is unexplained).",
    "Finish with a table: cluster, proposed identity, agreement, key markers, caveats. Do not re-run methods.")
  observeEvent(input$ref_agent_markers,agent_marker_step(TRUE))
  observeEvent(input$ref_agent_assign,{
    if(!at_least(s(),"clustered")) {showNotification("Cluster the data first.",type="warning");return()}
    if(!is.null(s()$markers)) agent_marker_step(FALSE)
    if(identical(input$consolidation_mode,"debate")) debate_step() else harmonize_step()})
  output$ref_consolidation_mode_note <- renderUI(tags$p(class="muted",paste0("Mode: ",if(identical(input$consolidation_mode,"debate")) "three-agent debate" else "one agent",
    " (change under 'Final annotation consolidation' in the agent panel). Runs the agent marker reading first if it has not run.")))
  output$ref_agent_markers_table <- renderDT({x<-s()$cell_annotation$agent_markers;req(x);dt(x$table,10)})
  output$ref_debate_table <- renderDT({d<-s()$cell_annotation$debate;req(d);dt(d$final[,c("cluster","final_label","lineage","agreement","justification","panel_labels","changed_in_round_2")],12)})
  # ---- Condition comparison ----
  output$pb_cmp_note <- renderUI({d<-s()$condition$design; if(is.null(d)) return(tags$p(class="muted","Treatment / genotype comparison: set the reference and test groups in the Condition comparison tab."))
    tags$p(class="muted",paste0("Comparison design: ",d$test," vs ",d$reference," (",d$condition_field,")",if(!identical(d$replicate_field,"none")) paste0(", replicates: ",d$replicate_field) else "",". Edit in the Condition comparison tab."))})
  cmp_sel <- function(id,choices,default) {cur<-isolate(input[[id]]); if(!is.null(cur)&&cur %in% choices) cur else default}
  output$cmp_cond_ui <- renderUI({req(at_least(s(),"loaded"));f<-cmp_meta_fields(s(),12);d<-s()$condition$design %||% cmp_suggest(s())
    selectInput("cmp_cond","Condition (treatment / genotype)",choices=c("Choose"="",f),selected=cmp_sel("cmp_cond",f,d$condition_field))})
  cmp_lev <- reactive({req(input$cmp_cond,at_least(s(),"loaded")); if(!input$cmp_cond %in% names(s()$object[[]])) character() else cmp_levels(s(),input$cmp_cond)})
  output$cmp_ref_ui <- renderUI({l<-cmp_lev();d<-s()$condition$design;sg<-cmp_suggest(s())
    def<-if(!is.null(d)&&identical(d$condition_field,input$cmp_cond)) d$reference else if(identical(sg$condition_field,input$cmp_cond)) sg$reference else l[1]
    selectInput("cmp_ref","Reference group",choices=l,selected=cmp_sel("cmp_ref",l,def))})
  output$cmp_test_ui <- renderUI({l<-cmp_lev();d<-s()$condition$design;sg<-cmp_suggest(s())
    def<-if(!is.null(d)&&identical(d$condition_field,input$cmp_cond)) d$test else if(identical(sg$condition_field,input$cmp_cond)) sg$test else l[min(2,length(l))]
    selectInput("cmp_test","Test group",choices=l,selected=cmp_sel("cmp_test",l,def))})
  output$cmp_rep_ui <- renderUI({req(at_least(s(),"loaded"));f<-setdiff(cmp_meta_fields(s()),input$cmp_cond);d<-s()$condition$design %||% cmp_suggest(s())
    selectInput("cmp_rep","Biological replicate",choices=c("None"="none",f),selected=cmp_sel("cmp_rep",c("none",f),if(nzchar(d$replicate_field %||% "")) d$replicate_field else "none"))})
  observe({d<-s()$condition$design; if(!is.null(d) && !identical(isolate(input$cmp_desc),d$descriptions)) updateTextAreaInput(session,"cmp_desc",value=d$descriptions)}) |> bindEvent(s()$condition$design$saved,ignoreNULL=TRUE)
  observeEvent(input$cmp_save,{req(!busy(),at_least(s(),"loaded"),nzchar(input$cmp_cond %||% ""))
    tryCatch({ns<-cmp_set_design(s(),input$cmp_cond,input$cmp_ref,input$cmp_test,input$cmp_rep %||% "none",input$cmp_desc %||% "")
      ns$revision<-ns$revision+1L;ns$narrative<-NULL
      s(audit_event(ns,"configure_condition_design",list(condition=input$cmp_cond,reference=input$cmp_ref,test=input$cmp_test,replicate=input$cmp_rep),"OK","manual"))
      live_log("condition_design",condition=input$cmp_cond,reference=input$cmp_ref,test=input$cmp_test,replicate=input$cmp_rep)
      showNotification("Comparison design saved to the experimental design.",type="message")},error=notify_error)})
  output$cmp_design_status <- renderUI({d<-s()$condition$design; if(is.null(d)) return(empty_note("Not saved yet. Choose the columns and groups, then save."))
    k<-cmp_design_check(s())
    tagList(tags$p(tags$strong("Saved: "),paste0(d$test," vs ",d$reference," (",d$condition_field,")",if(!identical(d$replicate_field,"none")) paste0("; replicates: ",d$replicate_field) else "; no replicate column")),
      tags$p(paste0("Cells: ",paste(names(k$cells),unlist(k$cells),sep=" = ",collapse=", "),
        if(!is.null(k$replicates)) paste0(". Replicates: ",paste(names(k$replicates),unlist(k$replicates),sep=" = ",collapse=", ")) else "")),
      if(nzchar(d$descriptions)) tags$p(class="muted",d$descriptions) else NULL,
      if(isTRUE(k$replicate_spans_conditions)) tags$p(class="int-warn","Some replicates contain cells from both groups; pseudobulk needs each replicate in one group.") else
      if(!isTRUE(k$pseudobulk_possible)) tags$p(class="int-warn","Fewer than 2 replicates per group: only the exploratory cell-level test is available, and composition has no test.") else NULL)})
  output$cmp_grp_source_ui <- renderUI({req(at_least(s(),"loaded"));ch<-c(if(at_least(s(),"clustered")) c("Clusters"="cluster","Cell identities"="identity"),setNames(cmp_meta_fields(s()),cmp_meta_fields(s())))
    selectInput("cmp_grp_source","Built from",choices=ch,selected=cmp_sel("cmp_grp_source",ch,ch[1]))})
  output$cmp_grp_levels <- renderUI({req(input$cmp_grp_source);v<-tryCatch(sort(unique(cmp_source_values(s(),input$cmp_grp_source))),error=function(e) character())
    v<-v[order(suppressWarnings(as.numeric(v)),v)]; if(!length(v)) return(NULL); tags$p(class="muted",paste0("Levels: ",paste(head(v,60),collapse=", ")))})
  observeEvent(input$cmp_grp_save,manual("define_cell_grouping",list(name=input$cmp_grp_name,source=input$cmp_grp_source,mapping=input$cmp_grp_map,other=input$cmp_grp_other %||% "Other"),"condition"))
  output$cmp_grp_table <- renderDT({g<-s()$condition$groupings; if(!length(g)) return(dt(data.frame()))
    dt(do.call(rbind,lapply(names(g),function(n) data.frame(grouping=n,built_from=g[[n]]$source,
      groups=paste(vapply(unique(unname(g[[n]]$map)),function(k) paste0(k,": ",paste(names(g[[n]]$map)[g[[n]]$map==k],collapse=", ")),""),collapse=" | "),
      unlisted_levels_become=paste0(g[[n]]$other," (",g[[n]]$unmapped,")")))))})
  cmp_group_ui <- function(id,label) renderUI({req(at_least(s(),"clustered"));ch<-cmp_group_choices(s());selectInput(id,label,choices=ch,selected=cmp_sel(id,ch,"cluster"))})
  output$cmp_comp_group_ui <- cmp_group_ui("cmp_comp_group","Groups (colours)")
  output$cmp_de_group_ui <- cmp_group_ui("cmp_de_group","Test within each")
  observeEvent(input$cmp_comp_run,manual("run_composition",list(group_by=input$cmp_comp_group %||% "cluster",bars_by=input$cmp_comp_bars %||% "replicate"),"condition"))
  cmp_comp_fig <- reactive({req(s()$condition$composition);cmp_composition_plot(s(),input$cmp_comp_layout %||% "bars")})
  output$cmp_comp_plot <- fig_render("cmp_comp_plot",cmp_comp_fig(),bg="white",size=function() c(width=max(7,2+.7*length(unique(s()$condition$composition$table$bar))),height=5.5))
  output$cmp_comp_csv <- downloadHandler(function() dl_name("composition",ext="csv"),function(file) {req(s()$condition$composition);write.csv(s()$condition$composition$table,file,row.names=FALSE)})
  output$cmp_comp_stats <- renderDT({z<-s()$condition$composition;req(z);if(is.null(z$stats)) return(dt(data.frame()));x<-z$stats;x$p_value<-signif(x$p_value,3);x$fdr<-signif(x$fdr,3);dt(x,12)})
  output$cmp_comp_caveat <- renderText({req(s()$condition$composition);s()$condition$composition$caveat})
  observe({k<-cmp_design_check(s()); if(!is.null(k)) updateRadioButtons(session,"cmp_de_method",selected=if(isTRUE(k$pseudobulk_possible)) "pseudobulk" else "wilcox")}) |> bindEvent(s()$condition$design$saved,ignoreNULL=TRUE)
  observeEvent(input$cmp_de_run,withProgress(message="Testing each group",value=.3,manual("run_condition_de",list(group_by=input$cmp_de_group %||% "cluster",method=input$cmp_de_method %||% "pseudobulk",
    min_cells=input$cmp_de_min,fdr=input$cmp_de_fdr,min_log2fc=input$cmp_de_lfc),"condition")))
  output$cmp_de_caveat <- renderText({req(s()$condition$diffexp);s()$condition$diffexp$caveat})
  output$cmp_de_summary <- renderDT({req(s()$condition$diffexp);dt(s()$condition$diffexp$summary,15)})
  output$cmp_de_pick_ui <- renderUI({x<-s()$condition$diffexp;req(x,length(x$tables));g<-names(x$tables);g<-g[order(suppressWarnings(as.numeric(g)),g)]
    selectInput("cmp_de_pick","Show group",choices=setNames(g,vapply(g,function(k) cmp_group_title(x,k),"")),selected=cmp_sel("cmp_de_pick",g,g[1]))})
  output$cmp_de_heading <- renderUI({x<-s()$condition$diffexp;req(x,input$cmp_de_pick,x$tables[[input$cmp_de_pick]]);r<-x$summary[x$summary$group==input$cmp_de_pick,][1,]
    tags$h4(paste0(cmp_group_title(x,input$cmp_de_pick),": ",x$design$test," vs ",x$design$reference," (",r$cells_test," vs ",r$cells_reference," cells; ",
      if(x$method=="pseudobulk") "pseudobulk edgeR" else "FindMarkers within this cluster",")"))})
  output$cmp_de_volcano <- fig_render("cmp_de_volcano",{req(s()$condition$diffexp,input$cmp_de_pick);cmp_volcano(s(),input$cmp_de_pick)},bg="white",size=function() c(width=7,height=5.5))
  output$cmp_de_table <- renderDT({x<-s()$condition$diffexp;req(x,input$cmp_de_pick);t<-x$tables[[input$cmp_de_pick]];req(t)
    t$log2FC<-round(t$log2FC,3);t$p_value<-signif(t$p_value,3);t$fdr<-signif(t$fdr,3);t$logCPM<-round(t$logCPM,2);dt(t,10)})
  # 5 · Biological findings and lead genes
  bf_rv <- reactiveVal(NULL)
  observeEvent(input$cmp_bf_run,{tryCatch({req(s()$condition$design); f <- withProgress(message="Summarizing findings",bio_findings(s()))
    if(is.null(f)) stop("Set the experimental design and find differential genes first."); bf_rv(f)},error=function(e) showNotification(conditionMessage(e),type="error"))})
  observeEvent(s()$condition$diffexp,bf_rv(NULL),ignoreInit=TRUE)
  bf_cur <- reactive({f <- bf_rv(); validate(shiny::need(!is.null(f),"Press 'Summarize findings' after finding differential genes (step 4).")); f})
  output$cmp_bf_text <- renderUI({f <- bf_rv(); if(is.null(f)) return(NULL)
    tags$div(tags$p(tags$b(f$text[1])),tags$details(tags$summary(paste0("Details for each theme, targeted gene, composition, communication and caveats (",length(f$text)-1," paragraphs)")),
      tags$div(class="note",lapply(f$text[-1],tags$p))))})
  output$cmp_bf_evidence <- fig_render("cmp_bf_evidence",bf_fig_evidence(s(),bf_cur()),bg="white",size=function() bf_fig_size(bf_cur()))
  output$cmp_bf_theme_ui <- renderUI({f <- bf_rv(); req(f,nrow(f$themes)); tb <- f$themes[nzchar(f$themes$lead_all),,drop=FALSE]
    ch <- stats::setNames(tb$key,paste0(tb$theme," (",tb$strength,")")); selectizeInput("cmp_bf_themes","Themes",ch,selected=tb$key[tb$strength!="mixed"],multiple=TRUE,width="100%")})
  output$cmp_bf_group_ui <- renderUI({req(at_least(s(),"clustered")); ch <- cmp_group_choices(s())
    selectInput("cmp_bf_group","Columns (groups)",ch,selected=s()$condition$diffexp$group_by %||% "cluster")})
  bf_groups_all <- reactive({req(bf_rv()); d <- s()$condition$design; keep <- as.character(s()$object[[d$condition_field]][,1]) %in% c(d$test,d$reference)
    bf_order_levels(unique(bf_group_labels(s(),input$cmp_bf_group)[keep]))})
  output$cmp_bf_groups_ui <- renderUI({g <- tryCatch(bf_groups_all(),error=function(e) NULL); req(g)
    selectizeInput("cmp_bf_groups","Show groups (empty = all)",g,multiple=TRUE,width="360px",options=list(placeholder="All groups"))})
  bf_extra <- reactive({x <- trimws(unlist(strsplit(input$cmp_bf_extra %||% "","[,;[:space:]]+"))); x[nzchar(x)]})
  output$cmp_bf_missing <- renderUI({x <- bf_extra(); if(!length(x)) return(NULL); miss <- x[!toupper(x) %in% toupper(rownames(s()$object[[expr_assay(s())]]))]
    if(length(miss)) tags$span(class="muted",paste("Not in the data:",paste(miss,collapse=", ")))})
  bf_args <- reactive(list(themes=input$cmp_bf_themes,per_theme=max(1,min(15,input$cmp_bf_per %||% 4)),extra=bf_extra(),
    group_by=input$cmp_bf_group,groups=input$cmp_bf_groups,scale=input$cmp_bf_scale %||% "z"))
  output$cmp_bf_genes <- fig_render("cmp_bf_genes",{f <- bf_cur(); a <- bf_args(); validate(shiny::need(length(a$themes) || length(a$extra),"Choose at least one theme or add genes."))
    bf_fig_genes(s(),f,n=60,themes=a$themes,per_theme=a$per_theme,extra=a$extra,group_by=a$group_by,groups=a$groups,scale=a$scale)},bg="white",
    size=function() {a <- bf_args(); bf_genes_size(s(),bf_cur(),60,a$themes,a$per_theme,a$extra,if(length(a$groups)) a$groups else tryCatch(bf_groups_all(),error=function(e) NULL))})
  output$cmp_bf_table <- renderDT({f <- bf_cur(); dt(bf_table(f),15)})
  output$cmp_bf_csv <- downloadHandler(function() dl_name("lead_gene_dot_plot_values",s()$condition$design$test,"vs",s()$condition$design$reference,ext="csv"),function(file) {
    f <- bf_cur(); a <- bf_args(); sets <- bf_gene_sets(f,a$themes,a$per_theme,60); if(length(a$extra)) sets[["Your genes"]] <- a$extra
    utils::write.csv(bf_gene_data(s(),sets,a$group_by,a$groups),file,row.names=FALSE)})
  output$cmp_bf_table_csv <- downloadHandler(function() dl_name("biological_findings_themes",s()$condition$design$test,"vs",s()$condition$design$reference,ext="csv"),
    function(file) utils::write.csv(bf_table(bf_cur()),file,row.names=FALSE))
  output$cmp_de_xlsx <- downloadHandler(function() dl_name("condition_DE",s()$condition$design$test,"vs",s()$condition$design$reference,ext="xlsx"),function(file) tryCatch(write_condition_xlsx(s(),file),
    error=function(e) {live_log("excel_export_error",error=conditionMessage(e));showNotification(paste("Excel export failed:",conditionMessage(e)),type="error",duration=15);stop(e)}))
  output$norm_batch_ui <- renderUI({req(at_least(s(),"loaded"));f<-norm_correction_choices(s());cur<-isolate(input$norm_batch)
    sel<-if(!is.null(cur)&&cur %in% c("none",f)) cur else integration_default_batch(s())
    tagList(selectInput("norm_batch","Integrate across batch",choices=c("None"="none",f),selected=sel),
      if(length(f)&&identical(sel,integration_default_batch(s()))&&!identical(sel,"none")) tags$small(class="muted","Suggested from the study context / QC capture column.") else NULL)})
  output$norm_status <- renderUI({if(!at_least(s(),"normalized")) return(NULL);tagList(tags$p(class="muted",paste("Space:",norm_label(s()$norm))),
    lapply(s()$norm$warnings %||% character(),function(x) tags$p(class="int-warn",x)))})
  observeEvent(input$pca,manual("pca",list(npcs=input$npcs),"embedding"))
  observeEvent(input$cluster,manual("cluster_umap",list(dims=input$dims,resolution=input$resolution,k=input$k,levels=input$res_levels %||% "0.2,0.5,1.0,2.0"),"embedding"))
  observeEvent(input$markers,manual("find_markers",list(min_pct=input$min_pct,logfc=input$logfc,max_cells=input$max_test),"markers"))
  observeEvent(input$inspect,{g<-input$feature_genes; if(!length(g)) {showNotification("Choose at least one gene.",type="warning");return()}
    manual("inspect_gene",list(gene=paste(g,collapse=",")),"expression")})
  output$feature_split_ui <- renderUI({req(at_least(s(),"clustered"));f<-expr_group_fields(s());f<-f[vapply(f,function(k) length(unique(s()$object[[k]][,1]))<=4,TRUE)]
    selectInput("feature_split","Split by",choices=c("None"="none",f),selected=cmp_sel("feature_split",c("none",f),"none"))})
  gene_dims <- reactive({z<-s()$feature;req(z);n<-length(z$genes %||% z$gene);sp<-!identical(input$feature_split %||% "none","none")
    k<-if(sp) length(unique(s()$object[[input$feature_split]][,1])) else 1
    nc<-if(sp) 1 else min(3,n); nr<-ceiling(n/nc); c(width=if(sp) 3.4*k+0.6 else 3.6*nc+0.4,height=3.4*nr+0.2)})
  gene_fig <- reactive({req(s()$feature);feature_plot(s(),input$feature_split %||% "none")})
  output$gene_note <- renderUI({n<-s()$feature$note;if(length(n)&&nzchar(n)) tags$p(class="muted",paste0("Gene symbols ",n,"."))})
  output$gene_plot_ui <- renderUI({req(s()$feature);fig_output("gene_plot",height=paste0(round(100*gene_dims()[["height"]]),"px"))})
  # Pathway scores (UCell) and feature explorer
  observe({req(at_least(s(),"clustered")); ok <- tryCatch(gsea_available(),error=function(e) FALSE)
    if(ok) {L <- tryCatch(gsea_library(gsea_org(s())),error=function(e) NULL); if(!is.null(L)) updateSelectizeInput(session,"ucell_paths",choices=names(L$sets),selected=isolate(input$ucell_paths),server=TRUE)}})
  observeEvent(input$ucell_hallmark,{L <- tryCatch(gsea_library(gsea_org(s())),error=function(e) NULL); req(L)
    h <- grep("^HALLMARK\\.",names(L$sets),value=TRUE); updateSelectizeInput(session,"ucell_paths",choices=names(L$sets),selected=utils::head(h,60),server=TRUE)})
  observeEvent(input$ucell_run,{if(!length(input$ucell_paths) && !nzchar(trimws(input$ucell_custom %||% ""))) {showNotification("Choose pathways or type a gene set.",type="warning"); return()}
    withProgress(message="Scoring pathways with UCell",value=.3,
      manual("score_pathways_ucell",list(pathways=if(length(input$ucell_paths)) paste(input$ucell_paths,collapse=",") else "none",
        custom=if(nzchar(trimws(input$ucell_custom %||% ""))) gsub("\n",";",input$ucell_custom) else "none"),"expression"))})
  output$ucell_status <- renderUI({z <- s()$ucell; if(is.null(z)) return(empty_note("No pathway scores yet."))
    tags$p(class="muted",paste0(nrow(ucell_summary(s()))," pathway score column(s) in the metadata (",z$method,", ",expr_assay_label(z$assay),"; last run ",z$time,")",
      if(length(z$too_small)) paste0(". Skipped (< 3 measured genes): ",paste(z$too_small,collapse=", ")) else "","."))})
  output$ucell_table <- renderDT({t <- ucell_summary(s()); req(nrow(t)); dt(t)})
  fx_meta_cols <- reactive({req(at_least(s(),"clustered")); fx_meta_choices(s())})
  observe({src <- input$fx_source %||% "meta"; cur <- isolate(input$fx_feature)
    if(identical(src,"gene")) {req(at_least(s(),"clustered")); g <- rownames(s()$object[[expr_assay(s())]])
      updateSelectizeInput(session,"fx_feature",choices=g,selected=if(length(cur) && cur %in% g) cur else character(),server=TRUE)}
    else {ch <- fx_meta_cols(); updateSelectizeInput(session,"fx_feature",choices=ch,selected=if(length(cur) && cur %in% ch) cur else (grep("^UCell_",ch,value=TRUE)[1] %||% ch[1]))}})
  output$fx_group_ui <- renderUI({req(at_least(s(),"clustered")); selectInput("fx_group","Group by",c("None (all cells)"="none",cmp_group_choices(s())),selected=isolate(input$fx_group) %||% "cluster")})
  output$fx_cond_ui <- renderUI({req(at_least(s(),"clustered")); ch <- fx_condition_choices(s())
    selectInput("fx_cond","Compare conditions",c("None"="none",stats::setNames(ch,ch)),selected=isolate(input$fx_cond) %||% (s()$condition$design$condition_field %||% "none"))})
  output$fx_rep_ui <- renderUI({req(at_least(s(),"clustered")); m <- s()$object[[]]; f <- names(m)[vapply(m,function(x) !is.numeric(x) && length(unique(x))<=200,TRUE)]
    selectInput("fx_rep","Replicate (sample) column",c("Auto"="auto","None"="none",stats::setNames(f,f)),selected=isolate(input$fx_rep) %||% "auto")})
  output$fx_groups_ui <- renderUI({req(at_least(s(),"clustered"),input$fx_group); g <- fx_order(fx_groups(s(),input$fx_group))
    selectizeInput("fx_groups","Show groups (empty = all)",g,multiple=TRUE,width="420px",options=list(placeholder="All groups",plugins=list("remove_button")))})
  fx_args <- eventReactive(input$fx_run,{req(at_least(s(),"clustered")); if(!nzchar(input$fx_feature %||% "")) {showNotification("Choose a feature.",type="warning"); req(FALSE)}
    list(feature=input$fx_feature,source=input$fx_source,type=input$fx_type,group_by=input$fx_group %||% "cluster",cond=if(identical(input$fx_cond,"none")) NULL else input$fx_cond,
      rep=input$fx_rep %||% "auto",groups=input$fx_groups,show_p=isTRUE(input$fx_show_p))})
  fx_res <- reactive({a <- fx_args(); tryCatch(withProgress(message="Testing",fx_stats(s(),a$feature,a$source,a$group_by,a$cond,rep_field=a$rep,groups=a$groups)),
    error=function(e) {showNotification(conditionMessage(e),type="error"); NULL})})
  output$fx_plot <- fig_render("fx_plot",{a <- fx_args(); st <- fx_res(); validate(shiny::need(!is.null(st),"Could not compute this feature."))
    fx_plot(s(),a$feature,a$source,a$type,a$group_by,a$cond,a$groups,a$show_p,st,a$rep)},bg="white",
    size=function() {a <- fx_args(); fx_plot_size(s(),a$type,a$group_by,a$groups,!is.null(a$cond))})
  output$fx_notes <- renderUI({st <- fx_res(); req(st); tags$div(class="note",lapply(st$notes,tags$p))})
  fx_round <- function(d) {if(is.null(d)) return(data.frame()); n <- vapply(d,is.numeric,TRUE); d[n] <- lapply(d[n],signif,3); d}
  output$fx_within <- renderDT({st <- fx_res(); req(st); dt(fx_round(st$within))})
  output$fx_across <- renderDT({st <- fx_res(); req(st); dt(fx_round(if(!is.null(st$across)) st$across else if(!is.null(st$counts)) cbind(group=rownames(st$counts),st$counts) else NULL))})
  output$fx_csv <- downloadHandler(function() dl_name("feature_statistics",fx_args()$feature,if(!is.null(fx_args()$cond)) fx_args()$cond,ext="csv"),function(file) {st <- fx_res(); req(st)
    utils::write.csv(fx_stats_table(st),file,row.names=FALSE)})
  output$gene_table <- renderDT({z<-s()$feature;req(z$table);t<-z$table
    w<-reshape(t,idvar="cluster",timevar="gene",direction="wide",sep="_"); names(w)<-sub("^(mean|pct_detected)_(.*)$","\\2: \\1",names(w))
    w<-cbind(cluster=w$cluster,identity=vapply(w$cluster,function(k) if(k=="all") "" else cl_identity(s(),k),""),w[,-1,drop=FALSE])
    w<-w[order(suppressWarnings(as.numeric(w$cluster))),];names(w)<-sub(": pct_detected$",": % detected",names(w));dt(w,15)})

  observeEvent(input$open_annotation_markers,updateTabsetPanel(session,"analysis_tab",selected="annotation"))
  observeEvent(input$lr,manual("screen_connectivity",list(min_pct=input$lr_pct,top_n=input$lr_max,group_by=input$cc_group %||% "auto",short_labels=if(isFALSE(input$cc_short)) "no" else "yes"),"connectivity"))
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
  output$qc_plot <- fig_render("qc_plot",{available("loaded");qc_plot(s())})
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
  output$qc_depth <- fig_render("qc_depth",{qc_ready();qc_depth_plot(s())})
  output$qc_mito_depth <- fig_render("qc_mito_depth",{qc_ready();validate(need_ui(any(is.finite(s()$qc_diagnostics$cells$mt_pct)),"Mitochondrial metric unavailable."));qc_mito_depth_plot(s())})
  output$qc_flag_plot <- fig_render("qc_flag_plot",{qc_ready();qc_flag_plot(s())})
  output$qc_flag_table <- renderDT({qc_ready();dt(s()$qc_diagnostics$flag_counts)})
  output$qc_groups <- renderDT({qc_ready();dt(s()$qc_diagnostics$groups)})
  output$qc_group_map <- renderDT({qc_ready();dt(s()$qc_diagnostics$map)})
  output$qc_captures <- fig_render("qc_captures",{qc_ready();qc_capture_plot(s())})
  output$qc_distributions <- renderDT({qc_ready();dt(s()$qc_diagnostics$distributions)})
  output$qc_top_genes <- renderDT({qc_ready();dt(s()$qc_diagnostics$dataset$top_genes)})
  output$qc_thresholds <- renderDT({qc_ready();dt(s()$qc_diagnostics$thresholds)})
  output$qc_identity_coverage <- renderDT({qc_ready();dt(s()$qc_diagnostics$identity$coverage)})
  output$qc_identity_groups <- renderDT({qc_ready();dt(s()$qc_diagnostics$identity$groups)})
  output$qc_identity_caveat <- renderUI({if(!is.null(s()$qc_diagnostics)) div(class="info-strip",s()$qc_diagnostics$identity$caveat)})
  output$qc_sensitivity <- fig_render("qc_sensitivity",{qc_ready();qc_sensitivity_plot(s())})
  output$qc_sensitivity_table <- renderDT({qc_ready();dt(s()$qc_diagnostics$sensitivity)})
  output$qc_doublet_status <- renderUI({
    st<-s();if(is.null(st$qc_doublets)) return(empty_note("Not scored. High complexity alone cannot establish a doublet."))
    z<-st$qc_doublets$summary;div(class="info-strip",paste(z$scored,"scored;",z$not_scored,"not scored.",z$caveat))
  })
  output$qc_doublet_plot <- fig_render("qc_doublet_plot",{validate(need_ui(!is.null(s()$qc_doublets),"No scDblFinder scores."));qc_doublet_plot(s())})
  output$qc_doublet_table <- renderDT({validate(need_ui(!is.null(s()$qc_doublets),"No scDblFinder scores."));dt(s()$qc_doublets$summary$groups)})
  output$qc_preview_status <- renderUI({
    st<-s();if(is.null(st$qc_preview)) return(empty_note(if(is.null(st$qc_applied)) "No active exclusion plan; generate a preview." else "A plan was approved. Generate a new preview to refilter."))
    z<-st$qc_preview$summary
    tagList(div(class="qc-preview-total",tags$strong(paste0(z$retained_pct,"% retained")),tags$p(paste(z$retained,"retained ·",z$removed,"would be removed ·",z$overlap_multiple,"meet multiple exclusions"))),
      lapply(z$warnings,function(w) div(class="warning",w)))
  })
  preview_or_applied <- function() {p<-s()$qc_preview;if(is.null(p)) p<-s()$qc_applied;validate(need_ui(!is.null(p),"No preview or approved plan."));p}
  output$qc_retention <- fig_render("qc_retention",{preview_or_applied();qc_retention_plot(s())})
  output$qc_preview_groups <- renderDT({p<-preview_or_applied();dt(p$summary$groups)})
  output$qc_preview_reasons <- renderDT({p<-preview_or_applied();dt(p$summary$reasons)})
  output$qc_preview_cutoffs <- renderDT({p<-preview_or_applied();dt(p$cutoffs)})
  output$qc_post_status <- renderUI({if(is.null(s()$qc_post)) empty_note("Complete clustering and run review.") else div(class="info-strip",s()$qc_post$caveat)})
  output$qc_post_clusters <- renderDT({validate(need_ui(!is.null(s()$qc_post),"Run post-cluster review."));dt(s()$qc_post$clusters)})
  output$qc_pc_plot <- fig_render("qc_pc_plot",{validate(need_ui(!is.null(s()$qc_post),"Run post-cluster review."));qc_pc_plot(s())})
  output$qc_pc_table <- renderDT({validate(need_ui(!is.null(s()$qc_post),"Run post-cluster review."));dt(s()$qc_post$correlations)})
  output$qc_umap_plot <- fig_render("qc_umap_plot",{available("clustered");qc_ready();validate(need_ui(any(is.finite(s()$qc_diagnostics$cells[[input$qc_umap_metric]])),"Metric unavailable."));qc_umap_plot(s(),input$qc_umap_metric)})
  output$download_qc <- downloadHandler(function() dl_name("QC_cell_metrics_local",ext="csv"),function(file) {
    d<-qc_require(s());z<-cbind(d$cells,as.data.frame(d$flags))
    if(!is.null(s()$qc_preview)) z$preview_retained<-unname(s()$qc_preview$keep[z$cell])
    if(!is.null(s()$qc_applied)) z$approved_retained<-unname(s()$qc_applied$keep[z$cell])
    if(!is.null(s()$qc_doublets)) {i<-match(z$cell,s()$qc_doublets$calls$cell);z$doublet_score<-s()$qc_doublets$calls$score[i];z$doublet_class<-s()$qc_doublets$calls$class[i]}
    write.csv(z,file,row.names=FALSE)
  })
  output$download_qc_report <- downloadHandler(function() dl_name("QC_report",ext="html"),function(file) write_qc_report_v2(rf_attach(s()),file))
  output$pca_plot <- fig_render("pca_plot",{available("embedded");pca_plot(s())})
  output$umap <- fig_render("umap",{available("clustered");umap_plot(s())})
  dt <- function(x,n=8) {
    # Evaluate the table first: a validate()/req() inside it must stop quietly, but raised inside ncol() (an S4 generic
    # once Bioconductor packages are loaded) it would turn into a visible "error in evaluating the argument" warning.
    force(x)
    if(is.null(x) || !ncol(x)) x <- data.frame(Status="No results yet.")
    d <- DT::datatable(x,rownames=FALSE,escape=TRUE,options=list(pageLength=n,scrollX=TRUE,autoWidth=FALSE))
    # Show long decimals at 3 significant digits on screen (downloads keep full precision).
    num <- names(x)[vapply(x,function(v) is.double(v) && any(is.finite(v) & v!=round(v)),TRUE)]
    if(length(num)) d <- DT::formatSignif(d,num,digits=3)
    d
  }
  observe({session$userData$dl_dataset <- s()$upload_name})   # used in download file names
  cellchat_server(input,output,session,s,manual,dt)
  gsea_server(input,output,session,s,manual,dt)
  trajectory_server(input,output,session,s,manual,dt)
  subset_server(input,output,session,s,manual)
  import_server(input,output,session,s,busy,show_tab,dt)
  us_server(input,output,session,s)
  ug_server(input,output,session,s)
  rf_attach <- rf_server(input,output,session,s)
  fig_explain_server(input,output,session,s,function() cfg,reactive(isTRUE(input$consent)))
  output$clusters <- renderDT({available("clustered");dt(cluster_table(s()))})
  output$labels <- renderDT({available("clustered");dt(cluster_table(s()))})
  output$group_picker <- renderUI({
    if(!at_least(s(),"clustered")) return(NULL)
    m <- s()$object[[]]
    good <- names(m)[vapply(m,function(x) (is.character(x)||is.factor(x)||is.logical(x)) && length(unique(x))>=2 && length(unique(x))<=50,logical(1))]
    good <- setdiff(good,c("seurat_clusters","cluster_label","simulated_truth",grep("_snn_res\\.",good,value=TRUE)))
    selectInput("group_field","Group by metadata",choices=c("Choose a field"="",good))
  })
  output$composition <- fig_render("composition",{available("clustered");validate(need_ui(!is.null(input$group_field) && nzchar(input$group_field),"Attach metadata and choose a categorical field."));composition_plot(s(),input$group_field)})
  output$marker_table <- renderDT({validate(need_ui(!is.null(s()$markers),"Run marker discovery first."));m<-s()$markers
    ids<-unique(as.character(m$cluster)); idn<-setNames(vapply(ids,function(k) cl_identity(s(),k),""),ids)
    m<-cbind(cluster=as.character(m$cluster),identity=unname(idn[as.character(m$cluster)]),m[,setdiff(names(m),"cluster"),drop=FALSE]); dt(m,10)})
  output$gene_plot <- fig_render("gene_plot",{validate(need_ui(!is.null(s()$feature),"Choose genes and press Show on UMAP."));gene_fig()},bg="white",size=function() gene_dims())
  output$network <- fig_render("network",{validate(need_ui(!is.null(s()$connectivity) && nrow(s()$connectivity$table)>0,"No candidate links to plot."));connectivity_plot(s())})
  output$lr_table <- renderDT({validate(need_ui(!is.null(s()$connectivity),"Run ligand–receptor screening first."));dt(s()$connectivity$table)})
  output$audit <- renderDT({dt(audit_table(s()),15)})
  # Connection check after the page first renders: the data-sharing box starts ticked only if the API works.
  api_state <- reactiveVal(list(ok=NA,message="Checking the API connection..."))
  ai_trust_server(input,output,session,get_cfg=function() cfg,api_state=api_state)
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
        if(!is.na(st$ok)) actionLink("api_recheck","Re-check",class="api-recheck") else NULL,
        if(!is.na(st$ok)) actionLink("api_setup2",if(isTRUE(st$ok)) "Change model" else "Connect a model",class="api-recheck") else NULL)
  })
  # ---- Model connection for this session: OpenAI key, Claude key or a private (vLLM / OpenAI-compatible) server ----
  output$api_conn_ui <- renderUI({api_state(); div(class="api-conn",
    tags$p(tags$b("Model: "),cfg$model %||% "(none)"," \u00b7 ",api_style_label(cfg$style),
      if(identical(cfg$source,"session")) " \u00b7 set in this session" else " \u00b7 server settings",
      tags$br(),tags$span(class="muted",paste("Address:",cfg$base))),
    actionButton("api_setup","Connect a model\u2026",class="btn-sm"))})
  api_modal <- function() {p <- if(identical(cfg$source,"session")) cfg$provider else "openai"
    modalDialog(title="Connect a model",size="m",easyClose=TRUE,
      radioButtons("api_provider","Provider",c("OpenAI"="openai","Anthropic Claude"="anthropic","Private server (vLLM, Ollama, LM Studio, other OpenAI-compatible)"="private"),selected=p),
      textInput("api_base","Server address",if(identical(cfg$source,"session")) cfg$base else api_presets[[p]]$base,width="100%"),
      uiOutput("api_base_help"),
      passwordInput("api_key","API key (kept in memory for this session only; never saved, logged or sent anywhere but this server)","",width="100%",placeholder="sk-... / sk-ant-... (leave empty for a private server without a key)"),
      div(class="inline-inputs",selectizeInput("api_model","Model",width="360px",choices=api_model_choices(p,if(identical(cfg$source,"session")) cfg$model),selected=if(identical(cfg$source,"session")) cfg$model else api_presets[[p]]$model,
        options=list(create=TRUE,placeholder="Type or list the models")),actionButton("api_list_models","List models",class="btn-sm")),
      uiOutput("api_modal_msg"),
      footer=tagList(if(nzchar(server_cfg$key) || identical(Sys.getenv("BERLIN_ALLOW_NO_KEY"),"true")) actionButton("api_use_server","Use server settings"),
        modalButton("Cancel"),actionButton("api_apply","Test and use",class="btn-primary")))}
  observeEvent(input$api_setup,showModal(api_modal())); observeEvent(input$api_setup2,showModal(api_modal()))
  api_msg <- reactiveVal(NULL)
  output$api_modal_msg <- renderUI({m <- api_msg(); if(is.null(m)) NULL else div(class=if(isTRUE(m$ok)) "note" else "empty-note",m$text)})
  output$api_base_help <- renderUI({tags$small(class="text-muted",switch(input$api_provider %||% "openai",
    openai="OpenAI: keep the default address. Keys start with sk-. gpt-6-luna is OpenAI's most efficient model; pick another or type any model your key can use.",
    anthropic="Anthropic: keep the default address. Keys start with sk-ant-. Models such as claude-sonnet-5-5 or claude-haiku-5-5 (cheaper, faster).",
    private=paste("Private server: the OpenAI-compatible address of your server, e.g. http://hpctpa3pc0061:8193/v1 (/v1 is added if missing).",
      "For tool calling, vLLM must be started with --enable-auto-tool-choice and a --tool-call-parser for the model (e.g. hermes for Qwen).",
      "Only aggregate summaries are sent, the same as with OpenAI.")))})
  observeEvent(input$api_provider,{p <- input$api_provider; api_msg(NULL)
    if(!identical(cfg$source,"session") || !identical(cfg$provider,p)) {updateTextInput(session,"api_base",value=api_presets[[p]]$base)
      updateSelectizeInput(session,"api_model",choices=api_model_choices(p),selected=api_presets[[p]]$model)}},ignoreInit=TRUE)
  api_tmp <- function() api_session_config(server_cfg,input$api_provider %||% "openai",input$api_base,input$api_key,if(nzchar(input$api_model %||% "")) input$api_model else "pending")
  observeEvent(input$api_list_models,{tmp <- tryCatch(api_tmp(),error=function(e) {api_msg(list(ok=FALSE,text=conditionMessage(e))); NULL}); req(tmp)
    if(!nzchar(tmp$key) && !identical(input$api_provider,"private")) {api_msg(list(ok=FALSE,text="Paste the API key first.")); return()}
    ids <- withProgress(message="Asking the server for its models",api_models(tmp))
    if(!length(ids)) {api_msg(list(ok=FALSE,text=paste0("No model list: ",attr(ids,"reason") %||% "the server did not return one."," You can still type the model name (e.g. gpt-6-luna) and press Test and use."))); return()}
    pick <- if(input$api_model %in% ids) input$api_model else ids[1]
    updateSelectizeInput(session,"api_model",choices=ids,selected=pick); api_msg(list(ok=TRUE,text=paste0(length(ids)," model(s) available; ",pick," selected.")))})
  observeEvent(input$api_apply,{tmp <- tryCatch(api_session_config(server_cfg,input$api_provider %||% "openai",input$api_base,input$api_key,input$api_model),
      error=function(e) {api_msg(list(ok=FALSE,text=conditionMessage(e))); NULL}); req(tmp)
    if(!nzchar(tmp$key) && !identical(input$api_provider,"private")) {api_msg(list(ok=FALSE,text="Paste the API key.")); return()}
    st <- withProgress(message="Testing the connection",tryCatch(api_check(tmp),error=function(e) list(ok=FALSE,message="Connection check failed.")))
    if(!isTRUE(st$ok)) {api_msg(list(ok=FALSE,text=st$message)); return()}
    cfg <<- tmp; api_state(st); updateCheckboxInput(session,"consent",value=TRUE); removeModal(); api_msg(NULL)
    if(exists("live_log",mode="function")) live_log("api_connection",provider=tmp$provider,style=tmp$style,model=tmp$model,source="session")
    showNotification(paste0(st$message,if(api_insecure_key(tmp)) ". Note: the key travels unencrypted (http://) to this server; use it only on a trusted network." else ""),type="message",duration=10)})
  observeEvent(input$api_use_server,{cfg <<- server_cfg; api_msg(NULL); removeModal(); st <- check_api(); showNotification(st$message,type=if(isTRUE(st$ok)) "message" else "warning",duration=6)})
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
  run_agent <- function(prompt,interpret=FALSE,qc_interpret=FALSE,allowed=NULL,max_rounds=NULL,kind_override=NULL) {
    live_log("agent_request_start",kind=if(!is.null(kind_override)) kind_override else if(qc_interpret) "qc_interpretation" else if(interpret) "interpretation" else "chat",busy=busy(),consent=isTRUE(input$consent),prompt=prompt)
    if(busy()) {showNotification("The agent is still working on a previous request; wait for it to finish.",type="warning");live_log("agent_request_ignored",reason="busy");return()}
    if(!isTRUE(input$consent)) {showNotification(if(isFALSE(api_state()$ok)) paste("The agent is unavailable:",api_state()$message) else "Enable aggregate data sharing in API settings before contacting the model.",type="warning",duration=8);return()}
    if(!nzchar(cfg$key) && !isTRUE(cfg$no_key_ok) && !identical(Sys.getenv("BERLIN_ALLOW_NO_KEY"),"true")) {showNotification("Connect a model first (Agent panel \u2192 API settings \u2192 Connect a model).",type="warning");return()}
    if(!nzchar(trimws(prompt))) return()
    # An explicit Send authorizes registered tools for that request. Report interpretation is read-only.
    busy(TRUE); on.exit({busy(FALSE);activity("")},add=TRUE); result_text <- NULL
    before_proposals <- vapply(s()$cell_annotation$proposals,function(p)p$proposal_id,character(1))
    add_chat("user",prompt)
    kind <- if(!is.null(kind_override)) kind_override else if(qc_interpret) "qc_interpretation" else if(interpret) "interpretation" else "chat"
    rcfg <- cfg; if(!is.null(max_rounds)) rcfg$max_rounds <- min(cfg$max_rounds,max_rounds)
    live_seen <- length(s()$agent$steps); live_call <- NULL; live_n <- 0L
    live_send("agent_live_reset",list(status="Starting"))
    live_push <- function(tr) {
      new <- if(length(tr$steps)>live_seen) tr$steps[(live_seen+1):length(tr$steps)] else list()
      live_seen <<- length(tr$steps)
      for(st in new) {
        if(identical(st$kind,"tool_call")) {live_call <<- st; next}
        it <- tryCatch(agent_live_item(st,s(),live_call),error=function(e)
          if(identical(st$kind,"tool_result")) list(kind=if(identical(st$ok,"TRUE")) "done" else "failed",title=agent_live_label(st$tool)) else NULL)
        if(!is.null(it)) {if(identical(st$kind,"tool_result")) live_n <<- live_n+1L; live_send("agent_live_step",it)}
      }
    }
    tryCatch({
      answer <- withProgress(message="Agent is working",value=.1,{
        agent_plan(prompt,s(),rcfg,allowed_tools=allowed,
          execute=function(name,args) {
            if((interpret||qc_interpret) && !name %in% c("inspect_dataset","get_playbook_check","get_playbook_step","next_playbook_check","inspect_annotation_cluster","inspect_annotation_genes","list_annotation_references","compare_annotation_methods"))
              return(list(ok=FALSE,error="Report interpretation is read-only."))
            run(name,args,origin="agent")
          },
          on_update=function(m) {activity(m);incProgress(.045,detail=m)
            live_send("agent_live_status",list(status=sub("^Contacting model, round","Waiting for the model, round",m)))},
          trace=s()$agent, request_kind=kind,
          on_trace=function(tr) {ns<-s(); ns$agent<-tr; s(ns); live_push(tr)})
      })
      result_text <- as.character(answer)
      paused <- startsWith(as.character(answer),"[PAUSED] ")
      if(paused) answer <- sub("^\\[PAUSED\\] ","",answer)
      ns<-s(); ns$agent$paused<-paused; s(ns)
      add_chat("assistant",answer)
      live_send("agent_live_status",list(status=paste0("Finished: ",live_n," step",if(live_n==1) "" else "s"),done=TRUE))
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
      live_log("agent_request_error",error=conditionMessage(e))
      live_send("agent_live_status",list(status="Stopped with an error",done=TRUE,failed=TRUE))
      if(grepl("^Request blocked before sending",conditionMessage(e))) {
        add_chat("assistant",paste("Nothing was sent to the model.",conditionMessage(e),"Cell barcodes, count matrices, per-cell values and R objects are never sent to the model provider."))
        showNotification("Blocked: the request would have sent cell-level data to the model.",type="warning")
      } else {
        add_chat("assistant","The agent could not complete the request. Check server configuration and the executed analysis log; completed tools remain available.")
        showNotification("Agent request failed. Check API settings, model support and connectivity.",type="error")
      }})
    invisible(result_text)
  }
  observeEvent(input$pb_review_check,{
    req(input$pb_check)
    run_agent(paste("Review only playbook check",input$pb_check,". If audit stale, refresh it. Fetch check evidence and KB, enumerate all causes, assess measured evidence keys or mark unmeasured, compare candidate fixes including flag only. Record a structured decision using record_playbook_decision. Do not modify analysis or approve filtering."))
  })
  observeEvent(input$pb_review_next,{
    run_agent("Review the next unresolved flagged/review/unavailable playbook check in step order. Refresh audit if stale, call next_playbook_check, review all causes and alternatives and save a structured decision. No analysis changes.")
  })
  observeEvent(input$send,{p <- input$prompt;req(!is.null(p));updateTextAreaInput(session,"prompt",value="");run_agent(p)})
  live_log_file <- live_log_start(); session$onSessionEnded(function() live_log("session_end"))
  log_ui <- function() list(live_log_file=live_log_file,model=cfg$model,api_style=cfg$style,api_check=paste(api_state()$ok,api_state()$message),
    data_sharing=isTRUE(input$consent),survey_mode_selected=input$survey_mode %||% "",follow_tabs=isTRUE(input$live_follow),
    max_rounds=cfg$max_rounds,max_calls=cfg$max_calls,predownloaded_references=paste(tryCatch(ref_predownloaded(),error=function(e) character()),collapse=", "),
    scGate_models_cached=tryCatch(ref_gate_db_cached(),error=function(e) NA))
  session_log_file <- function() downloadHandler(function() dl_name("session_log",ext="md"),
    function(file) writeLines(session_log_text(s(),chat(),log_ui()),file,useBytes=TRUE))
  output$session_log <- session_log_file(); output$session_log_history <- session_log_file()
  output$workflow_next <- renderUI({w <- workflow_next(s()); if(!nzchar(w$todo)) return(NULL)
    div(class="workflow-next",span(class="wn-where",w$where),span(class="wn-todo",paste("Next:",w$todo)))})
  # ---- Survey everything locally, then one evaluation pass ----
  observeEvent(input$survey_run,{
    live_log("button_survey",mode=input$survey_mode,consent=isTRUE(input$consent),busy=busy(),stage=s()$stage,qc_preview=!is.null(s()$qc_preview),context_confirmed=isTRUE(s()$cell_annotation$context$confirmed))
    if(busy()) {showNotification("The agent is still working on a previous request. Wait for it to finish (see 'What the agent is doing'), then press again.",type="warning",duration=10);live_log("button_ignored",reason="busy");return()}
    if(!at_least(s(),"loaded")) {showNotification("Load a dataset first.",type="warning");return()}
    mode <- input$survey_mode %||% "after"; autopilot <- identical(mode,"auto"); if(autopilot) mode <- "after"
    if(mode!="none" && !isTRUE(input$consent)) {
      add_chat("assistant",paste0("Aggregate data sharing is off, so the survey runs without model evaluation",if(mode=="each") " (step-by-step evaluation needs the model)" else "","."))
      mode <- "none"}
    busy(TRUE)
    live_send("agent_live_reset",list(status="Surveying locally (no model calls)"))
    add_chat("user",if(autopilot) "Autopilot: run everything without stopping." else switch(mode,after="Survey all methods, then evaluate the results.",each="Survey all methods, evaluating each step.",none="Survey all methods (no model evaluation)."))
    step_eval <- if(mode=="each") function(st,phase,tab) {
      s(st); busy(FALSE); on.exit(busy(TRUE),add=TRUE)
      ans <- run_agent(survey_phase_prompt(st,phase,tab),allowed=survey_phase_tools(),max_rounds=cfg$step_eval_rounds %||% 5,kind_override=paste0("survey_step_",phase))
      live_send("agent_live_status",list(status=paste("Survey: continuing after",survey_phase_names[[phase]])))
      list(state=s(),stop=!is.null(ans)&&survey_verdict_stop(ans),note=sub("^\\s*\\[(STOP|CONTINUE)\\]\\s*","",ans %||% "No evaluation returned."))
    } else NULL
    st0 <- s(); st0$pending_norm_settings <- norm_form()
    # Autopilot and the survey use the sidebar's PCA and clustering settings (steps 4-5), as they do for normalization.
    st0$pending_pca_settings <- list(npcs=input$npcs %||% 30)
    st0$pending_cluster_settings <- list(dims=min(input$dims %||% 20,input$npcs %||% 30),resolution=input$resolution %||% 0.5,k=input$k %||% 20,
      levels=input$res_levels %||% "0.2,0.5,1.0,2.0"); s(st0)
    ns <- tryCatch(withProgress(message="Surveying all methods locally",value=.05,{
      if(autopilot && identical(s()$stage,"loaded")) {
        form <- list(group_field=input$qc_capture %||% "",preparation=input$qc_prep %||% "unknown",data_kind=input$qc_kind %||% "unknown",doublet_rate=input$qc_rate %||% 0)
        if(!is.null(form$group_field) && (form$group_field %in% c("","none","None") || form$group_field %in% names(s()$raw[[]]))) {
          ns0 <- tryCatch(do.call(qc_configure,c(list(s()),form)),error=function(e) {live_log("autopilot_form_settings",ok=FALSE,error=conditionMessage(e));NULL})
          if(!is.null(ns0)) {s(ns0);live_log("autopilot_form_settings",ok=TRUE,settings=form)}
        }
      }
      run_fn <- if(autopilot) function(st,run_step,on_step) run_autopilot(st,run_step=run_step,on_step=on_step,
          on_decision=function(d) {live_send("agent_live_step",list(kind=if(isTRUE(d$warn)) "failed" else "done",title=paste("Decided:",d$step),detail=d$text))})
        else function(st,run_step,on_step) run_survey(st,mode=mode,after_phase=step_eval,run_step=run_step,on_step=on_step)
      run_fn(s(),run_step=function(st,n,a) {
          live_send("agent_live_status",list(status=paste("Survey:",agent_live_label(n))));incProgress(.05,detail=agent_live_label(n))
          z<-dispatch(st,n,a,"survey"); if(isTRUE(z$result$ok)) {s(z$state)
            if(isTRUE(input$live_follow)&&!is.null(agent_tab_for(n))) session$sendCustomMessage("agent_switch_tab",list(tab=agent_tab_for(n)))}
          z},
        on_step=function(rec,st) live_send("agent_live_step",list(kind=switch(rec$status,done="done",failed="failed","note"),
          title=agent_live_label(rec$tool),detail=if(rec$status=="done") paste0(rec$seconds," s") else paste(rec$status,"\u00b7",rec$note),
          tab=if(rec$status=="done") agent_tab_for(rec$tool) else NULL,img=if(rec$status=="done") tryCatch(agent_live_thumb(s(),rec$tool),error=function(e) NULL) else NULL)))
    }),error=function(e) {live_log("survey_error",error=conditionMessage(e));notify_error(e);NULL})
    busy(FALSE)
    if(!is.null(ns)) live_log("survey_end",mode=ns$survey$mode,stage=ns$stage,stop_reason=ns$survey$stop_reason,seconds=ns$survey$seconds)
    if(is.null(ns)) return()
    ns <- audit_event(ns,"survey",list(steps=nrow(ns$survey$steps)),"OK","survey"); s(ns)
    v<-ns$survey; n_done<-sum(v$steps$status=="done")
    live_send("agent_live_status",list(status=paste0("Survey finished: ",n_done," methods in ",v$seconds," s"),done=TRUE))
    if(autopilot) add_chat("assistant",autopilot_report(ns))
    else add_chat("assistant",paste0("Survey finished locally in ",v$seconds," s: ",n_done," methods ran, ",sum(v$steps$status=="skipped")," skipped, ",sum(v$steps$status=="failed")," failed (no model calls). ",v$stop_reason))
    if(mode=="after") {
      cons <- if(identical(input$consolidation_mode,"debate")) "debate" else "single"
      if(at_least(s(),"clustered") && !is.null(s()$markers)) {agent_marker_step(FALSE); if(cons=="debate" && !isTRUE(debate_step())) cons <- "single"; if(cons=="single") harmonize_step()}
      run_agent(survey_eval_prompt(s(),cons),allowed=survey_eval_tools(),max_rounds=cfg$eval_rounds %||% 15,kind_override="survey_evaluation")}
  })
  observeEvent(input$qc_interpret,{
    req(!is.null(s()$qc_diagnostics))
    run_agent("Write a structured, evidence-based QC evaluation of this dataset. Prioritize: (1) critical blockers and missing metadata; (2) dataset and capture-specific findings with measured values; (3) likely technical explanations and plausible biological alternatives; (4) candidate thresholds and sensitivity, clearly distinguish preview from applied filtering; (5) doublet/ambient RNA/upstream QC and post-cluster investigations that are still needed; (6) concrete recommended next steps. Do not execute any analysis or invent results. Treat missing metrics as unavailable rather than zero.",qc_interpret=TRUE)
  })
  output$qc_interpretation <- renderUI({if(is.null(s()$qc_narrative)) empty_note("No saved AI QC evaluation for this revision.") else div(class="narrative",tags$strong(paste("Agent QC evaluation · revision",s()$qc_narrative$revision)),tags$p(s()$qc_narrative$text))})
  observeEvent(input$interpret,{req(at_least(s(),"loaded"));run_agent("Create a final exploratory scientific report interpretation based exclusively on the current aggregate evidence. Discuss playbook coverage and unavailable checks, design and replication risks, evidence-backed QC findings, ranked previews, group-specific exclusions, filter approval, potential technical artifacts and alternatives, remaining QC checks, clustering, top markers, identity ranking, reference method agreement or disagreements, unassigned/pruned and gate-positive fractions, tissue/reference coverage, reference review flags, experimental-context answers, pending versus human-reviewed provisional labels, functional states, connectivity (if present), limitations and appropriate validation. Do not execute analysis or make clinical recommendations.",TRUE)})
  output$narrative <- renderUI({if(is.null(s()$narrative)) empty_note("No interpretation saved for the current revision.") else
    div(class="narrative",tags$strong(paste("AI-assisted interpretation · revision",s()$narrative$revision)),tags$p(s()$narrative$text))})
  output$rep_ai_status <- renderUI({a<-s()$reports$ai; if(is.null(a)) tags$span(class="muted","No AI summary yet: reports will show computed key numbers.") else
    tags$span(class="muted",paste0("AI summary written ",a$time,if(!identical(a$revision,s()$revision)) " (analysis changed since: write it again)" else ""))})
  observeEvent(input$rep_ai,{if(!at_least(s(),"loaded")) return(showNotification("Load data first.",type="warning"))
    model_step("Writing report summaries",function(st,progress) report_ai_summaries(st,config=cfg),"report_summaries")})
  rep_dl <- function(name,ext,f) downloadHandler(function() dl_name(name,ext=ext),function(file) tryCatch(f(rf_attach(s()),file),
    error=function(e) {live_log("report_error",report=name,error=conditionMessage(e));showNotification(paste(name,"failed:",conditionMessage(e)),type="error",duration=15);stop(e)}))
  output$rep_pptx <- rep_dl("slide_deck_report","pptx",function(st,f) withProgress(message="Building the slide deck (about 20 s)",value=.4,write_pptx_report(st,f)))
  output$rep_flow_html <- rep_dl("analysis_flowchart","html",function(st,f) write_flowchart_report(st,f))
  flow_when <- reactiveVal(NULL)
  observeEvent(input$rep_flow_draw,{if(!at_least(s(),"loaded")) return(showNotification("Load data first.",type="warning")); flow_when(Sys.time())})
  output$rep_flow_ui <- renderUI({req(flow_when()); st <- flow_steps(s()); sz <- flow_size(s(),st)
    tagList(fig_output("rep_flow",height=paste0(round(96*sz[["height"]]*min(1,7.5/sz[["width"]])*1.32),"px")),
      tags$p(class="legend",tags$b("Figure legend. "),flow_legend(s(),st,flow_when())))})
  output$rep_flow <- fig_render("rep_flow",{req(flow_when()); flow_plot(s(),when=flow_when())},bg="white",size=function() flow_size(s()))
  output$rep_qc <- rep_dl("QC_report","html",write_qc_report_v2)
  output$rep_analysis <- rep_dl("analysis_report","html",write_analysis_report_v2)
  output$rep_methods_md <- rep_dl("Methods","md",function(st,f) write_methods_file(st,f,"md"))
  output$rep_methods_html <- rep_dl("Methods","html",function(st,f) write_methods_file(st,f,"html"))
  output$rep_supp <- rep_dl("Supplementary_methods_gene_lists","xlsx",write_supp_methods_xlsx)
  output$rep_quarto <- rep_dl("Quarto_executable_analysis","zip",function(st,f) {write_quarto_bundle(st,f); s(audit_event(s(),"export_quarto",list(steps=length(qx_chunks(st))),"OK","manual"))})
  output$rep_methods_preview <- renderUI({req(at_least(s(),"loaded")); m<-tryCatch(methods_text(s()),error=function(e) NULL); req(m); HTML(methods_html(m))})
  output$report <- downloadHandler(function() dl_name("analysis_report_basic",ext="html"),function(file){write_report(s(),file)})
  output$download_rds <- downloadHandler(function() dl_name("analyzed",ext="rds"),function(file){need(s(),"loaded");saveRDS(s()$object,file)})
  output$download_markers <- downloadHandler(function() dl_name("markers",ext="csv"),function(file){if(is.null(s()$markers)) stop("No markers");write.csv(s()$markers,file,row.names=FALSE)})
  output$download_lr <- downloadHandler(function() dl_name("connectivity",ext="csv"),function(file){if(is.null(s()$connectivity)) stop("No links");write.csv(s()$connectivity$table,file,row.names=FALSE)})
  annotation_bind(input,output,session,s,busy,manual,run_agent,notify_error,dt)
  agent_gate_bind(input,output,session,s,busy,manual,run_agent)
  reference_bind(input,output,session,s,busy,manual,run_agent,notify_error,dt)
  metadata_bind(input,output,session,s,busy,notify_error,dt)
  output$download_de_xlsx <- downloadHandler(function() dl_name("cluster_marker_genes",ext="xlsx"),
    function(file) withProgress(message="Testing every gene in every cluster",value=.3,{
      st<-s(); if(!at_least(st,"clustered")) stop("Cluster the data first.")
      write_de_xlsx(st,file); s(audit_event(s(),"export_de_xlsx",list(clusters=length(unique(st$object$seurat_clusters))),"OK","manual"))}))
  output$int_summary <- renderUI({z<-integration_summary(s()); if(is.null(z)) return(empty_note(if(at_least(s(),"normalized")&&!identical(s()$norm$batch_field %||% "none","none")) "Run PCA and clustering to see the integration check." else "Not integrated. In step 3 choose SCTransform and a batch column to integrate the whole analysis."))
    row<-function(l,b,a) tags$tr(tags$td(l),tags$td(b),tags$td(a))
    tagList(tags$table(class="table table-condensed",tags$thead(tags$tr(tags$th(""),tags$th("Unintegrated"),tags$th("Integrated (active)"))),
      tags$tbody(row("Clusters",z$clusters_unintegrated,z$clusters_integrated),
        row("Batch mixing (0 = separated, 1 = fully mixed)",z$batch_mixing_entropy$unintegrated,z$batch_mixing_entropy$integrated),
        row("Clusters >90% from one batch",paste0(round(100*z$single_batch_clusters_fraction$unintegrated),"%"),paste0(round(100*z$single_batch_clusters_fraction$integrated),"%")))),
      tags$p(paste0(z$method," over '",z$batch_field,"'. Cluster agreement (ARI): ",z$ari_unintegrated_vs_integrated,".")),
      if(grepl("nested",z$note)) tags$p(class="int-warn",sub("^.*?check\\. ","",z$note)) else NULL)})
  output$int_umaps <- fig_render("int_umaps",{req(s()$integration); integration_umaps(s(),input$int_color)})
  output$int_cluster_tab <- renderDT({req(s()$integration); dt(s()$integration$comparison$cluster_crosstab,10)})
  output$download_int_xlsx <- downloadHandler(function() dl_name("integration_check",ext="xlsx"),
    function(file) write_integration_xlsx(s(),file))
  output$agent_trace <- renderDT({dt(trace_steps_table(s()$agent,400),15)})
  output$download_trace_csv <- downloadHandler(function() dl_name("agent_trace",ext="csv"),function(file) write.csv(trace_steps_table(s()$agent),file,row.names=FALSE))
  output$download_trace_json <- downloadHandler(function() dl_name("agent_trace",ext="json"),function(file) {
    tr<-s()$agent
    # Encrypted reasoning blobs are opaque provider data; export readable steps and model-facing items without them.
    reqs<-lapply(tr$requests,function(r) {r$items<-lapply(r$items,function(i) {if(!is.null(i$encrypted_content)) i$encrypted_content<-"[encrypted reasoning omitted]";i});r})
    writeLines(json(list(exported=format(Sys.time(),tz="UTC",usetz=TRUE),steps=tr$steps,requests=reqs),TRUE),file)})
  output$download_audit <- downloadHandler(function() dl_name("audit",ext="csv"),function(file){write.csv(audit_table(s()),file,row.names=FALSE)})
}
shinyApp(ui,server)
