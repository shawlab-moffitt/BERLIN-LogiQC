# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# "AI use & trust" tab: what is and is not sent to a language model, where it goes, who decides, and a live record of what
# left this computer in this R session. Only counts, sizes, hosts and hashes are recorded here, never the content itself.

# ---- live outbound record (process-wide; reset when the app restarts) -----------------------------------------------------
ai_outbound <- new.env(parent=emptyenv())
ai_outbound$events <- list()
ai_outbound_note <- function(status,host="",bytes=NA_real_,what="",reason="") {
  ev <- list(time=format(Sys.time(),"%Y-%m-%d %H:%M:%S %Z"),status=status,host=host,bytes=bytes,what=what,reason=substr(reason,1,300))
  ai_outbound$events <- c(utils::tail(ai_outbound$events,499L),list(ev)); invisible(ev)
}
ai_outbound_table <- function() {
  e <- ai_outbound$events
  if(!length(e)) return(data.frame(Time=character(),Status=character(),Destination=character(),`Size (KB)`=numeric(),Request=character(),Reason=character(),check.names=FALSE))
  data.frame(Time=vapply(e,`[[`,"","time"),Status=vapply(e,`[[`,"","status"),Destination=vapply(e,`[[`,"","host"),
    `Size (KB)`=round(vapply(e,function(x) as.numeric(x$bytes),0)/1024,1),Request=vapply(e,`[[`,"","what"),Reason=vapply(e,`[[`,"","reason"),
    check.names=FALSE,stringsAsFactors=FALSE)[rev(seq_along(e)),,drop=FALSE]
}
ai_host <- function(base) {h <- sub("^https?://","",base %||% ""); sub("[:/].*$","",h)}

# Local or private network (stays inside the institution) vs an external provider.
ai_is_local <- function(base) {
  h <- tolower(ai_host(base))
  grepl("^(localhost|127\\.|0\\.0\\.0\\.0$|\\[?::1\\]?$|10\\.|192\\.168\\.|172\\.(1[6-9]|2[0-9]|3[01])\\.)",h) || grepl("\\.(local|lan|internal)$",h)
}
ai_provider_note <- function(base) {
  h <- tolower(ai_host(base))
  if(ai_is_local(base)) return("Private server on this computer or the local network: requests do not leave your institution's network (check that the server itself does not forward them).")
  if(grepl("openai\\.com$",h)) return(paste("OpenAI API: by OpenAI's published policy, API data is not used to train models unless you opt in;",
    "abuse-monitoring logs are kept for up to 30 days by default; Zero Data Retention needs OpenAI's approval, and PHI requires a signed BAA (healthcare addendum) and eligible endpoints."))
  if(grepl("anthropic\\.com$",h)) return("Anthropic API: check Anthropic's commercial terms and retention policy for your account before sending sensitive summaries.")
  "External or unrecognised server: check who runs it and its retention terms before sending sensitive summaries."
}

# ---- UI ------------------------------------------------------------------------------------------------------------------------
ai_trust_ui <- function() tabPanel("AI use & trust",value="ai_trust",
  tags$style(HTML("
.trust-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));gap:14px}
.trust-card{border:1px solid #dfe5ea;border-radius:8px;padding:12px 14px;background:#fff}
.trust-card h4{margin:0 0 6px;font-size:15px}.trust-card ul{margin:4px 0 0;padding-left:18px}.trust-card li{margin:3px 0}
.trust-never{background:#f2f9ef}.trust-sent{background:#fff8e6}.trust-human{background:#eef6fb}
.trust-pill{display:inline-block;padding:2px 9px;border-radius:10px;font-size:12px;font-weight:600}
.trust-local{background:#e3f4dc;color:#2d6a1f}.trust-external{background:#fff1d6;color:#8a5a00}.trust-none{background:#eef1f4;color:#5b6770}")),
  panel("Where your data goes right now",uiOutput("trust_status"),
    subtitle="Live for this session: the model connection in use, and whether it is on your own network or an external provider."),
  panel("What the AI can and cannot see",
    div(class="trust-grid",
      div(class="trust-card trust-never",tags$h4("Never sent to the model"),tags$ul(
        tags$li("The count matrix, normalized expression values or any per-cell table"),
        tags$li("The Seurat object or any R object"),
        tags$li("Cell barcodes, or lists keyed by cell"),
        tags$li("API keys (kept in ~/.Renviron or in this session's memory; never written to logs or reports)")),
        tags$p(class="muted","Every request is checked just before it is sent. If the check finds any of these, or cannot finish, nothing is sent and the block is recorded below.")),
      div(class="trust-card trust-sent",tags$h4("Sent when a model is connected"),tags$ul(
        tags$li("Aggregate summaries: stage, QC numbers, cluster sizes, marker genes and gene names, annotation evidence"),
        tags$li("Metadata column names and category labels (for example sample or condition names such as KO / WT)"),
        tags$li("What you type in the agent box, and text of context documents you upload")),
        tags$p(class="muted","If sample or condition names contain patient identifiers (MRN, initials, dates), rename them before loading, or use a local model.")),
      div(class="trust-card trust-human",tags$h4("Decided by a person, not the AI"),uiOutput("trust_human"),
        tags$p(class="muted","The agent proposes; these steps run only from the app's own buttons. Methods text and references are never written by the model.")),
      div(class="trust-card",tags$h4("Checkable afterwards"),tags$ul(
        tags$li("History tab: every action, its arguments, errors and revision"),
        tags$li("Agent decision trace: each request, tool call, result and answer (downloadable as CSV / JSON)"),
        tags$li("Reports record the analysis steps and package versions; figures name their metadata column and embedding"),
        tags$li("Requests ask the provider not to store the conversation (store = false)"))))),
  panel("Requests to the model in this session",
    uiOutput("trust_counts"),DTOutput("trust_outbound"),
    subtitle="One row per request that left this computer, or was blocked before sending. Only the destination, size and request type are recorded here, never the content."),
  panel("Using AI responsibly with this app",
    tags$ol(
      tags$li(tags$b("Sensitive or restricted data: use a local model. "),"Connect a private server (vLLM, Ollama, LM Studio) under ",tags$i("API & data-sharing settings"),
        " or set BERLIN_API_BASE on the server; nothing then leaves your network."),
      tags$li(tags$b("Check identifiers in labels. "),"Sample, donor and condition labels can reach the model; use coded names (S1, S2, KO, WT) rather than patient identifiers."),
      tags$li(tags$b("Know your provider's terms. "),"Retention and PHI rules differ by provider and account; confirm them with your institution before use with clinical data."),
      tags$li(tags$b("Treat AI output as a proposal. "),"Check cell identities against marker violins (for example Ptprc), the harmonized table and scFlowGate before approving."),
      tags$li(tags$b("Keep the record. "),"Export the session log and agent trace with your results so others can see what the AI suggested and what you decided.")),
    subtitle="Practical rules for trustworthy use."))

# ---- server --------------------------------------------------------------------------------------------------------------------
ai_trust_server <- function(input,output,session,get_cfg,api_state) {
  output$trust_status <- renderUI({api_state(); invalidateLater(5000)
    cfg <- get_cfg(); has <- nzchar(cfg$model %||% "") && (nzchar(cfg$key %||% "") || isTRUE(cfg$no_key_ok) || ai_is_local(cfg$base))
    loc <- ai_is_local(cfg$base)
    pill <- if(!has) tags$span(class="trust-pill trust-none","No model connected: nothing is sent") else if(loc)
      tags$span(class="trust-pill trust-local","Local / private network") else tags$span(class="trust-pill trust-external","External provider")
    tagList(tags$p(pill),
      tags$p(tags$b("Model: "),cfg$model %||% "(none)",tags$br(),tags$b("Server: "),ai_host(cfg$base),
        if(identical(cfg$source,"session")) " (set in this session)" else " (server settings)"),
      tags$p(class="muted",ai_provider_note(cfg$base)))})
  output$trust_human <- renderUI({
    h <- Filter(function(t) !isTRUE(t$agent_allowed),as.list(registry))
    lab <- c(apply_qc_preview="Approve the QC plan",review_cell_identity="Approve, edit or reject cell identities",set_cluster_labels="Save cluster labels",
      subset_cells="Subset cells",restore_all_cells="Restore all cells",restore_qc_version_preview="Restore an earlier QC version")
    nm <- names(h); txt <- ifelse(nm %in% names(lab),lab[nm],gsub("_"," ",nm))
    tags$ul(lapply(sort(unique(txt)),tags$li))})
  outbound <- reactive({invalidateLater(3000); ai_outbound_table()})
  output$trust_counts <- renderUI({d <- outbound()
    tags$p(tags$b(sum(d$Status=="sent"))," sent \u00b7 ",tags$b(sum(d$Status=="blocked"))," blocked before sending",
      if(nrow(d)) paste0(" \u00b7 largest request ",max(d$`Size (KB)`,na.rm=TRUE)," KB") else "")})
  output$trust_outbound <- DT::renderDT(DT::datatable(outbound(),rownames=FALSE,options=list(pageLength=10,dom="tip",language=list(emptyTable="No requests have been sent to a model in this session."))))
}
