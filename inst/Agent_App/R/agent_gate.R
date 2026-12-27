# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Approval cards in the agent panel.
# The agent cannot approve a QC plan or a cell identity (those tools are human-only). When it stops at
# one of those gates, this shows the decision right in the agent panel with one-click buttons, applies
# it through the same human-only tools as the QC and Annotation tabs, and (optionally) tells the agent
# to carry on. Weak, conflicting or ineligible identity proposals still go to the Annotation tab.

gate_qc_pending <- function(s) {
  p <- s$qc_preview
  !is.null(p) && identical(s$stage,"loaded") && (is.null(s$qc) || !identical(s$qc$preview_id,p$id))
}
gate_ann_pending <- function(s) {
  Filter(function(p) identical(p$status,"pending_context_review"),s$cell_annotation$proposals)
}
gate_ann_one_click <- function(p) isTRUE(p$eligible) && !isTRUE(p$requires_exception) && !isTRUE(p$potentially_false)

gate_continue_qc <- paste("I approved the QC plan. Continue the full analysis from here: normalize, run PCA, cluster with UMAP,",
  "find markers, review cluster-level QC, rank cell identities and propose an identity for each cluster for my review.",
  "Stop only where my approval is required.")
gate_continue_ann <- paste("I have reviewed the proposed cell identities. Summarize the annotated clusters,",
  "run the ligand-receptor screen and give a short interpretation of the results.")

agent_gate_bind <- function(input,output,session,s,busy,manual,run_agent) {
  output$agent_gate <- renderUI({
    st <- s(); cards <- list()
    if(gate_qc_pending(st)) {
      p <- st$qc_preview; w <- unlist(p$summary$warnings)
      cards[[length(cards)+1L]] <- div(class="gate-card",
        div(class="gate-title","QC plan ready for your approval"),
        tags$p(class="gate-main",sprintf("Keep %s of %s cells (%s%%), remove %s.",format(p$summary$retained,big.mark=","),
          format(p$summary$before,big.mark=","),p$summary$retained_pct,format(p$summary$removed,big.mark=","))),
        if(length(w)) tags$ul(class="gate-warn",lapply(head(w,3),tags$li)) else NULL,
        div(class="gate-actions",actionButton("gate_qc_approve","Approve QC plan",class="btn-primary gate-btn"),
          actionLink("gate_qc_open","Review details in QC tab")))
    }
    pend <- gate_ann_pending(st)
    if(length(pend)) {
      rows <- lapply(pend,function(p) {
        ok <- gate_ann_one_click(p)
        div(class="gate-row",
          div(class="gate-row-head",tags$strong(paste0("Cluster ",p$cluster,": ",p$cell_type)),span(class="gate-tier",p$evidence_tier)),
          if(ok) div(class="gate-actions",
            tags$button(class="btn btn-default btn-xs gate-yes",`data-cluster`=p$cluster,`data-decision`="approve",
              onclick="Shiny.setInputValue('gate_ann',{cluster:this.dataset.cluster,decision:this.dataset.decision},{priority:'event'})","Expected: apply label"),
            tags$button(class="btn btn-default btn-xs",`data-cluster`=p$cluster,`data-decision`="unassigned",
              onclick="Shiny.setInputValue('gate_ann',{cluster:this.dataset.cluster,decision:this.dataset.decision},{priority:'event'})","Leave unassigned"))
          else if(isTRUE(p$potentially_false)) tags$small(class="gate-note gate-flag","Outside the sorted population: potentially false. Review in the Annotation tab.")
          else tags$small(class="gate-note","Weak or conflicting evidence: review this one in the Annotation tab."))
      })
      n_ok <- sum(vapply(pend,gate_ann_one_click,TRUE))
      cards[[length(cards)+1L]] <- div(class="gate-card",
        div(class="gate-title","Cell identities for your review"),
        tags$p(class="gate-sub","Would each identity occur in this experiment? Approving records you as the reviewer."),
        rows,
        div(class="gate-actions",
          if(n_ok>1) actionButton("gate_ann_all",paste0("Approve all ",n_ok," as expected"),class="btn-primary gate-btn") else NULL,
          actionLink("gate_ann_open","Open Annotation tab")))
    }
    if(isTRUE(st$agent$paused) && !length(cards)) {
      cards[[1]] <- div(class="gate-card",div(class="gate-title","The agent paused at its step limit"),
        tags$p(class="gate-sub","Its work so far is kept. Continue to let it carry on from where it stopped."),
        div(class="gate-actions",actionButton("gate_resume","Continue",class="btn-primary gate-btn")))
    }
    if(!length(cards)) return(NULL)
    div(class="agent-gate",cards,
      checkboxInput("gate_continue","Let the agent continue automatically after I approve",
        value=if(is.null(isolate(input$gate_continue))) TRUE else isolate(input$gate_continue)))
  })

  continue_if <- function(prompt) if(isTRUE(input$gate_continue) && isTRUE(input$consent)) run_agent(prompt)

  observeEvent(input$gate_resume,{
    req(!busy()); ns<-s(); ns$agent$paused<-FALSE; s(ns)
    run_agent("Continue from where you stopped. Do not repeat steps that already succeeded; finish the remaining steps of my earlier request.")
  })
  observeEvent(input$gate_qc_open,updateTabsetPanel(session,"analysis_tab",selected="qc"))
  observeEvent(input$gate_ann_open,updateTabsetPanel(session,"analysis_tab",selected="annotation"))

  observeEvent(input$gate_qc_approve,{
    req(!busy()); st <- s()
    if(!gate_qc_pending(st)) {showNotification("There is no QC plan waiting for approval.",type="warning");return()}
    if(st$qc_config$data_kind!="called_cells") {showNotification("Confirm called cells in QC settings first.",type="warning");return()}
    if(st$qc_preview$summary$retained<30) {showNotification("This plan keeps fewer than 30 cells.",type="error");return()}
    manual("apply_qc_preview",list(preview_id=st$qc_preview$id),"qc")
    if(identical(s()$stage,"filtered")) continue_if(gate_continue_qc)
  })

  review_one <- function(p,decision) {
    a <- if(identical(decision,"approve"))
      list(cluster=p$cluster,proposal_id=p$proposal_id,plausibility="expected",decision="approve",
           user_note="Approved as expected for this experiment from the agent panel.")
    else list(cluster=p$cluster,proposal_id=p$proposal_id,plausibility="uncertain",decision="unassigned",
           user_note="Left unassigned from the agent panel.")
    manual("review_cell_identity",a,"annotation")
  }
  after_ann <- function() if(!length(gate_ann_pending(s()))) continue_if(gate_continue_ann)

  observeEvent(input$gate_ann,{
    req(!busy()); g <- input$gate_ann
    if(!g$decision %in% c("approve","unassigned")) return()
    p <- s()$cell_annotation$proposals[[as.character(g$cluster)]]
    if(is.null(p) || !identical(p$status,"pending_context_review")) return()
    if(identical(g$decision,"approve") && !gate_ann_one_click(p)) {showNotification("Review this proposal in the Annotation tab.",type="warning");return()}
    review_one(p,g$decision); after_ann()
  })
  observeEvent(input$gate_ann_all,{
    req(!busy())
    for(p in Filter(gate_ann_one_click,gate_ann_pending(s()))) review_one(p,"approve")
    after_ann()
  })
}
