\name{berlin_agent_app}
\alias{berlin_agent_app}
\title{Launch the BERLIN agent-assisted analysis workbench}
\usage{berlin_agent_app(launch.browser = TRUE, ...)}
\arguments{
\item{launch.browser}{Whether to open the application in a browser.}
\item{...}{Additional arguments passed to \code{shiny::runApp}.}
}
\description{Launches a local Shiny workbench for Seurat-based single-cell RNA sequencing analysis with a structured QC playbook, annotation evidence, reference mapping, and optional API agent. Cells and accepted labels require explicit scientist review before modification.}
\value{Runs the Shiny application interactively.}
\examples{
\dontrun{berlin_agent_app()}
}
