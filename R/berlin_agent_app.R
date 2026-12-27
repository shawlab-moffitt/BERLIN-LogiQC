# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
#' Launch the BERLIN agent-assisted analysis workbench
#'
#' This Shiny application runs local Seurat analyses, quality-control playbook
#' checks, reference mapping and advisory cell identity review. An API
#' connection is optional; only bounded summaries are sent after consent.
#' @param launch.browser Open the application in a browser.
#' @param ... Additional arguments passed to shiny::runApp.
#' @return Runs the Shiny application interactively.
#' @export
berlin_agent_app <- function(launch.browser = TRUE, ...) {
  app <- system.file("Agent_App", package = "BERLIN")
  if (!nzchar(app)) stop("BERLIN Agent_App is missing from this installation.")
  shiny::runApp(appDir = app, launch.browser = launch.browser, ...)
}
