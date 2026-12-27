# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# ---- simulator (for demos and tests) -----------------------------------------------
#' Simulate counts whose populations follow the gate table
#'
#' For demos and tests: each cell type gets Poisson counts with high rates for "+"/"++"
#' markers and low rates for "-" markers, library-size noise and background genes.
#'
#' @param n_per_type Cells per cell type.
#' @param species "human" or "mouse" (which shipped gate tables to simulate from).
#' @param gates,lineage_gates Gate tables.
#' @param context,cell_types Which cell types to simulate (as in \code{\link{fg_gate}}).
#' @param n_background Number of background genes.
#' @param seed Random seed.
#' @return A list with \code{counts} (genes x cells \code{dgCMatrix}) and \code{truth}
#'   (the simulated cell type of each cell).
#' @examples
#' sim <- fg_simulate(n_per_type = 10, context = "blood")
#' dim(sim$counts)
#' @export
fg_simulate <- function(n_per_type = 50, gates = fg_load_gates(species = species),
                        lineage_gates = fg_lineage_gates(species = species), species = c("human", "mouse"),
                        context = "all", cell_types = NULL, n_background = 500, seed = 1) {
  species <- match.arg(species); cd45 <- if (species == "mouse") "Ptprc" else "PTPRC"
  set.seed(seed)
  g <- .fg_context(gates, context, cell_types); cts <- unique(g$cell_type)
  sp <- function(s) strsplit(s, ";")[[1]]
  genes <- unique(c(cd45, unlist(lapply(g$genes, sp)), unlist(lapply(lineage_gates$positive_any, sp)),
                    unlist(lapply(lineage_gates$negative_all, sp)), paste0("BG", seq_len(n_background))))
  lam <- matrix(0.03, length(genes), length(cts), dimnames = list(genes, cts))
  bg <- grep("^BG", genes); lam[bg, ] <- stats::runif(length(bg), 0.05, 2)
  lev <- stats::setNames(c(8, 3, 2, 0.6, 0.6, 1, 0.02, 0.3, 0.3),
                         c("++", "+", "+/lo", "dim", "lo", "int", "\u2212", "\u2212/lo", "lo/\u2212"))
  for (ct in cts) {
    lin <- g$lineage[g$cell_type == ct][1]; l1 <- lineage_gates$level1[lineage_gates$lineage == lin]
    lam[intersect(sp(lineage_gates$positive_any[lineage_gates$lineage == lin]), genes), ct] <- 1.5
    lam[cd45, ct] <- if (identical(l1, "Immune")) 4 else 0.02
    s <- g[g$cell_type == ct & !g$marker_kind %in% c("Isoform", "Reagent"), ]
    for (i in seq_len(nrow(s))) {
      v <- lev[trimws(s$expression[i])]
      if (is.na(v)) v <- sample(c(0.02, 3), 1)          # variable markers
      if (s$marker_kind[i] == "Transcription factor" && v > 1) v <- v / 3
      lam[sp(s$genes[i]), ct] <- v
    }
  }
  truth <- rep(cts, each = n_per_type)
  mu <- lam[, truth] * rep(stats::rgamma(length(truth), 5, 5), each = length(genes))
  counts <- Matrix::Matrix(stats::rpois(length(mu), mu), nrow(mu), sparse = TRUE,
                           dimnames = list(genes, paste0("sim", seq_along(truth))))
  list(counts = counts, truth = truth)
}
