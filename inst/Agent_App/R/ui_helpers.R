# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Shared Shiny UI helpers. Sourced first, in the same environment as the view files that call them.
panel <- function(title,...,subtitle=NULL) div(class="panel-card",
  div(class="panel-heading-custom",tags$h3(title),if(!is.null(subtitle)) tags$p(subtitle)),...)
step <- function(n,title,...) div(class="step",div(class="step-num",n),div(class="step-body",tags$h4(title),...))
empty_note <- function(text) div(class="empty-note",icon("info-circle"),span(text))
action <- function(id,label,...) actionButton(id,label,class="btn-run",...)

# Switch the main tab; "reference" now lives inside Annotation (section 1), "harmonized" is Annotation section 2.
show_tab <- function(session,tab) {
  if(is.null(tab)) return(invisible())
  inner <- c(reference="methods",annotation_methods="methods",harmonized="harmonized")[tab]
  updateTabsetPanel(session,"analysis_tab",selected=if(!is.na(inner)) "annotation" else tab)
  if(!is.na(inner)) updateTabsetPanel(session,"ann_section",selected=inner)
  invisible()
}

# Picker for long lists (e.g. 50-100 cell types): search filter, select/clear shown, one-click groups (text before " \u00b7 "),
# a minimum-cells filter (server side), a selected counter and a scrollable checkbox grid. `info` = optional per-item note,
# `n_min` = optional per-item minimum cell count used by the "at least N cells" filter.
ct_picker <- function(id,label,values,selected=values,info=NULL,n_min=NULL,group_sep=" \u00b7 ") {
  grp <- sub(paste0(group_sep,".*$"),"",values)
  o <- order(tolower(grp),tolower(values)); values <- values[o]; grp <- grp[o]; if(!is.null(info)) info <- info[o]; if(!is.null(n_min)) n_min <- n_min[o]
  groups <- table(factor(grp,levels=unique(grp)))
  names_ui <- lapply(seq_along(values),function(i) tags$span(values[i],if(!is.null(info)) tags$span(class="muted",paste0("  ",info[i]))))
  chips <- if(length(groups)>1 && length(groups)<length(values)) div(class="ctp-chips",tags$span(class="muted","Groups:"),
    lapply(names(groups),function(g) tags$button(type="button",class="ctp-chip",`data-for`=id,`data-members`=as.character(jsonlite::toJSON(values[grp==g])),
      g,tags$span(class="ctp-n",groups[[g]]))))
  div(class="ctp",`data-for`=id,
    div(class="ctp-bar",
      tags$input(type="search",class="ctp-search form-control",`data-for`=id,placeholder="Filter (e.g. CD8, NK; commas = any)"),
      tags$a(class="ctp-act",`data-for`=id,`data-act`="sel_shown","Select shown"),tags$a(class="ctp-act",`data-for`=id,`data-act`="clr_shown","Clear shown"),
      tags$a(class="ctp-act",`data-for`=id,`data-act`="sel_all","Select all"),tags$a(class="ctp-act",`data-for`=id,`data-act`="clr_all","Clear all"),
      tags$span(class="ctp-count",`data-for`=id,sprintf("%d of %d selected",length(intersect(selected,values)),length(values)))),
    chips,
    if(!is.null(n_min)) div(class="ctp-min",tags$span("Keep only those with at least"),
      tags$input(type="number",class="form-control ctp-min-n",`data-for`=id,value=20,min=0,step=5),tags$span("cells in each condition"),
      tags$a(class="ctp-act",`data-for`=id,`data-act`="min_apply",`data-n`=as.character(jsonlite::toJSON(stats::setNames(as.list(n_min),values),auto_unbox=TRUE)),"Apply")),
    div(class="ctp-grid ct-grid",checkboxGroupInput(id,label,choiceNames=names_ui,choiceValues=values,selected=intersect(selected,values),width="100%")))
}
