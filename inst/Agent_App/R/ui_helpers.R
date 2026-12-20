# Shared Shiny UI helpers. Sourced first, in the same environment as the view files that call them.
panel <- function(title,...,subtitle=NULL) div(class="panel-card",
  div(class="panel-heading-custom",tags$h3(title),if(!is.null(subtitle)) tags$p(subtitle)),...)
step <- function(n,title,...) div(class="step",div(class="step-num",n),div(class="step-body",tags$h4(title),...))
empty_note <- function(text) div(class="empty-note",icon("info-circle"),span(text))
action <- function(id,label,...) actionButton(id,label,class="btn-run",...)
