# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# ---- reporting ------------------------------------------------------------------------
#' @export
print.fg_result <- function(x, ...) {
  cl <- x$calls
  cat("scFlowGate result:", nrow(cl), "cells\n")
  if (!all(is.na(cl$fg_level1))) print(table(Level1 = cl$fg_level1, useNA = "ifany"))
  cat("\nCell types (top 25):\n")
  tb <- sort(table(cl$fg_cell_type), decreasing = TRUE)
  print(utils::head(data.frame(n = as.integer(tb), pct = round(100 * as.integer(tb) / nrow(cl), 1),
                               row.names = names(tb)), 25))
  cat(sprintf("\nAmbiguous calls: %d (%.1f%%). Missing gate genes: %d\n", sum(cl$fg_ambiguous),
              100 * mean(cl$fg_ambiguous), length(x$missing_genes)))
  if (!is.null(cl$fg_qc_multi_lineage))
    cat(sprintf("QC: %d multi-lineage cells (%.1f%%)%s\n", sum(cl$fg_qc_multi_lineage),
                100 * mean(cl$fg_qc_multi_lineage),
                if (!is.null(cl$fg_qc_cluster_outlier)) sprintf(", %d cluster outliers", sum(cl$fg_qc_cluster_outlier)) else ""))
  if (!is.null(x$clusters)) {
    cat("\nClusters:\n")
    print(x$clusters[, c("n_cells", "cluster_cell_type", "lineage_purity", "qc_status")], right = FALSE)
  }
  invisible(x)
}

#' Population table of an scFlowGate result
#'
#' @param res An \code{fg_result}.
#' @return A data.frame with one row per called population: cell type, lineage, number and
#'   percent of cells, median score, percent ambiguous and the most frequent runner-up.
#' @examples
#' sim <- fg_simulate(n_per_type = 20, context = "blood")
#' head(fg_summary(fg_gate(sim$counts, context = "blood", verbose = FALSE)))
#' @export
fg_summary <- function(res) {
  cl <- res$calls
  sp <- split(cl, cl$fg_cell_type)
  out <- do.call(rbind, lapply(names(sp), function(nm) { s <- sp[[nm]]
    data.frame(cell_type = nm, lineage = s$fg_lineage[1], n = nrow(s),
               pct = round(100 * nrow(s) / nrow(cl), 2),
               median_score = stats::median(s$fg_score, na.rm = TRUE),
               pct_ambiguous = round(100 * mean(s$fg_ambiguous), 1),
               top_alternative = names(sort(table(s$fg_second), decreasing = TRUE))[1] %||% NA,
               stringsAsFactors = FALSE) }))
  out[order(-out$n), ]
}

#' Back-gating check: expected vs observed marker calls for a population
#'
#' @param res An \code{fg_result}.
#' @param cell_type A cell type in the gate table.
#' @param cells Cells to check (default: the cells called \code{cell_type}). Pass the
#'   cells of a cluster to check a cluster call.
#' @return A data.frame with one row per marker: the expected call, the gate rule, percent
#'   positive and bright, median intensity and whether the population agrees.
#' @examples
#' sim <- fg_simulate(n_per_type = 30, context = "blood")
#' res <- fg_gate(sim$counts, context = "blood", verbose = FALSE)
#' fg_marker_check(res, "Naive B cell")
#' @export
fg_marker_check <- function(res, cell_type, cells = NULL) {
  g <- res$gates[res$gates$cell_type == cell_type, ]
  if (!nrow(g)) stop("Unknown cell type: ", cell_type)
  cells <- cells %||% res$calls$cell[res$calls$fg_cell_type == cell_type]
  if (!length(cells)) stop("No cells called '", cell_type, "'. Pass `cells` to check others.")
  I <- res$intensity; cut <- res$cuts; bc <- res$params$bright_cut
  do.call(rbind, lapply(seq_len(nrow(g)), function(i) {
    gs <- intersect(strsplit(g$genes[i], ";")[[1]], rownames(I))
    if (!length(gs)) return(data.frame(marker = g$marker[i], genes = g$genes[i], expected = g$expression[i],
              rule = g$rule[i], pct_pos = NA, pct_bright = NA, median_intensity = NA, agrees = NA))
    v <- if (length(gs) == 1) I[gs, cells] else apply(I[gs, cells, drop = FALSE], 2, max)
    cmax <- min(cut[gs]); pp <- mean(v >= cmax); pb <- mean(v >= max(bc, cmax))
    ag <- switch(g$rule[i], pos = pp >= 0.5, bright = pb >= 0.5, neg = pp < 0.5,
                 notbright = pb < 0.5, ignore = NA)
    data.frame(marker = g$marker[i], genes = paste(gs, collapse = ";"), expected = g$expression[i],
               rule = g$rule[i], pct_pos = round(100 * pp, 1), pct_bright = round(100 * pb, 1),
               median_intensity = round(stats::median(v), 2), agrees = ag)
  }))
}

#' Explain one cell's call, marker by marker
#'
#' @param res An \code{fg_result}.
#' @param cell Cell name.
#' @param top Number of top-scoring gates to show.
#' @return Invisibly, the top gate scores; prints each gate's markers and the cell's intensity.
#' @export
fg_explain <- function(res, cell, top = 3) {
  sc <- sort(res$scores[cell, ], decreasing = TRUE)[seq_len(top)]
  cat("Cell", cell, "->", res$calls[cell, "fg_path"], "\n")
  for (ct in names(sc)) {
    cat(sprintf("\n%s  (score %.2f; lineage gate %s)\n", ct, sc[ct],
                if (isTRUE(res$lineage_pass[cell, res$gates$lineage[match(ct, res$gates$cell_type)]])) "passed" else "failed"))
    g <- res$gates[res$gates$cell_type == ct & res$gates$weight > 0, ]
    for (i in seq_len(nrow(g))) {
      gs <- intersect(strsplit(g$genes[i], ";")[[1]], rownames(res$intensity))
      v <- if (length(gs)) max(res$intensity[gs, cell]) else NA
      cat(sprintf("  %-28s %-4s intensity %s\n", g$marker[i], g$expression[i],
                  if (is.na(v)) "not measured" else sprintf("%.2f", v)))
    }
  }
  invisible(sc)
}

#' Biaxial "flow plot" of two panel genes
#'
#' Plots the pseudo-intensity of two genes with their gate cut-offs and quadrant percentages.
#' Requires \pkg{ggplot2}.
#'
#' @param res An \code{fg_result}.
#' @param x,y Gene symbols on the panel (rows of \code{res$intensity}).
#' @param parent Only plot cells whose gating path contains this text, e.g. "T cell".
#' @param color_by Column of \code{res$calls} used for colour.
#' @param max_cells Subsample to at most this many cells.
#' @param max_colours Show the most frequent categories; the rest become "Other".
#' @return A ggplot object.
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   sim <- fg_simulate(n_per_type = 20, context = "blood")
#'   res <- fg_gate(sim$counts, context = "blood", verbose = FALSE)
#'   fg_biaxial(res, "CD3E", "CD8A", parent = "T cell")
#' }
#' @export
fg_biaxial <- function(res, x, y, parent = NULL, color_by = "fg_cell_type", max_cells = 20000,
                       max_colours = 10) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2.")
  I <- res$intensity
  for (gn in c(x, y)) if (!gn %in% rownames(I)) stop(gn, " is not a gate gene in this result.")
  cl <- res$calls
  keep <- if (is.null(parent)) rep(TRUE, nrow(cl)) else grepl(parent, cl$fg_path, fixed = TRUE)
  idx <- which(keep); if (length(idx) > max_cells) idx <- sample(idx, max_cells)
  df <- data.frame(x = I[x, idx], y = I[y, idx], col = as.character(cl[idx, color_by]))
  top <- names(sort(table(df$col), decreasing = TRUE))[seq_len(min(max_colours, length(unique(df$col))))]
  df$col[!df$col %in% top] <- "Other"
  set.seed(1); df$x <- df$x + stats::runif(nrow(df), -0.01, 0.01); df$y <- df$y + stats::runif(nrow(df), -0.01, 0.01)
  cx <- res$cuts[x]; cy <- res$cuts[y]
  q <- c(mean(df$x < cx & df$y >= cy), mean(df$x >= cx & df$y >= cy),
         mean(df$x < cx & df$y < cy), mean(df$x >= cx & df$y < cy))
  lab <- data.frame(x = c(0.02, 0.98, 0.02, 0.98), y = c(1.04, 1.04, -0.04, -0.04),
                    hj = c(0, 1, 0, 1), t = sprintf("%.1f%%", 100 * q))
  ggplot2::ggplot(df, ggplot2::aes(x, y)) +
    ggplot2::geom_point(ggplot2::aes(colour = col), size = 0.6, alpha = 0.6) +
    ggplot2::geom_vline(xintercept = cx, linetype = 2) + ggplot2::geom_hline(yintercept = cy, linetype = 2) +
    ggplot2::geom_text(data = lab, ggplot2::aes(x, y, label = t, hjust = hj), size = 3.5) +
    ggplot2::coord_cartesian(xlim = c(-0.02, 1.02), ylim = c(-0.06, 1.06)) +
    ggplot2::labs(x = paste(x, "pseudo-intensity"), y = paste(y, "pseudo-intensity"), colour = NULL,
                  title = paste0(if (is.null(parent)) "All cells" else parent, ": ", x, " vs ", y)) +
    ggplot2::theme_classic() + ggplot2::theme(legend.text = ggplot2::element_text(size = 8)) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1)))
}
