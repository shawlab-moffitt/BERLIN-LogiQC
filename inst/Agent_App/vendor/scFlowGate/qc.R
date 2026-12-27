# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# ---- QC: lineage mismatch --------------------------------------------------------------
#' Lineage compatibility matrix for the multi-lineage QC
#'
#' Pairs of lineages that may legitimately share gate markers aren't flagged. Default
#' compatible pairs: progenitors with their early progeny; granulocytes, mast cells/basophils
#' and myeloid cells; T with NK/ILC; fibroblasts with perivascular cells and with adipocytes.
#'
#' @param lineages Lineage names (default: those in \code{\link{fg_lineage_gates}}).
#' @param extra_pairs Two-column character matrix of more compatible pairs.
#' @return A symmetric logical matrix (TRUE = compatible).
#' @examples
#' cm <- fg_lineage_compat(extra_pairs = rbind(c("T cell", "B cell / plasma cell")))
#' cm["T cell", ]
#' @export
fg_lineage_compat <- function(lineages = NULL, extra_pairs = NULL) {
  lineages <- lineages %||% fg_lineage_gates()$lineage
  M <- diag(TRUE, length(lineages)); dimnames(M) <- list(lineages, lineages)
  pairs <- rbind(
    c("Progenitor", "B cell / plasma cell"), c("Progenitor", "Granulocyte"),
    c("Progenitor", "Monocyte / macrophage / DC"), c("Progenitor", "Mast cell / basophil"),
    c("Granulocyte", "Mast cell / basophil"), c("Granulocyte", "Monocyte / macrophage / DC"),
    c("Monocyte / macrophage / DC", "Mast cell / basophil"), c("T cell", "NK cell / ILC"),
    c("Fibroblast", "Perivascular"), c("Fibroblast", "Adipocyte"), extra_pairs)
  for (i in seq_len(nrow(pairs))) if (all(pairs[i, ] %in% lineages)) {
    M[pairs[i, 1], pairs[i, 2]] <- TRUE; M[pairs[i, 2], pairs[i, 1]] <- TRUE }
  M
}

.fg_incompatible <- function(L, compat) {
  # L: logical units x lineages. TRUE where a unit passes >= 2 mutually incompatible lineages
  cm <- compat[colnames(L), colnames(L), drop = FALSE]
  bad <- rep(FALSE, nrow(L)); pairs <- character(nrow(L))
  for (i in seq_len(ncol(L) - 1)) for (j in (i + 1):ncol(L)) if (!cm[i, j]) {
    h <- L[, i] & L[, j]
    pairs[h & !bad] <- paste(colnames(L)[i], "+", colnames(L)[j]); bad <- bad | h
  }
  list(bad = bad, pairs = pairs)
}

#' Per-cell lineage-mismatch QC
#'
#' Run automatically by \code{\link{fg_gate}}. Adds \code{fg_qc_multi_lineage},
#' \code{fg_qc_conflict}, \code{fg_qc_lineages_passed}, \code{fg_qc_flag} and
#' \code{fg_qc_pass} to \code{res$calls}. Flags:
#' \describe{
#'   \item{multi-lineage}{positive for two incompatible lineages (each on
#'     \code{qc_min_genes} genes after smoothing, or \code{qc_min_raw_genes} bright genes in
#'     the cell's own profile): possible doublet or heavy ambient RNA.}
#'   \item{CD45/lineage conflict}{the CD45 call was overruled by the lineage gates.}
#'   \item{cluster outlier}{the cell's lineage differs from its cluster's call (with clusters).}
#'   \item{unresolved}{the cell passed no cell-type gate.}
#' }
#' @param res An \code{fg_result}.
#' @param compat Lineage compatibility matrix (\code{\link{fg_lineage_compat}}).
#' @param qc_min_genes,qc_min_raw_genes See \code{\link{fg_gate}}.
#' @return \code{res} with the QC columns added.
#' @export
fg_qc <- function(res, compat = fg_lineage_compat(), qc_min_genes = 2, qc_min_raw_genes = 3) {
  cl <- res$calls
  # a lineage counts only when its gate passes on >= qc_min_genes of its genes
  sm <- .fg_incompatible(res$lineage_pass_any & res$lineage_pos_genes >= qc_min_genes, compat)
  rw <- .fg_incompatible(res$lineage_raw_bright >= qc_min_raw_genes, compat)
  multi <- sm$bad | rw$bad
  passed <- apply(res$lineage_pass_any, 1, function(r) paste(colnames(res$lineage_pass_any)[r], collapse = "; "))
  cd45conf <- grepl("^CD45lo", cl$fg_path) |
              (!is.na(cl$fg_level1) & cl$fg_level1 == "Non-immune" & !is.na(cl$fg_cd45) &
               cl$fg_cd45 >= res$cuts[res$params$cd45 %||% "PTPRC"] %||% res$params$pos_cut)
  unres <- grepl("nresolved", cl$fg_cell_type)
  cl$fg_qc_lineages_passed <- passed
  cl$fg_qc_conflict <- ifelse(sm$bad, sm$pairs, ifelse(rw$bad, paste(rw$pairs, "(raw)"), ""))
  cl$fg_qc_multi_lineage <- multi
  cl$fg_qc_flag <- .fg_flags(list("multi-lineage" = multi, "CD45/lineage conflict" = cd45conf,
                                  "unresolved" = unres))
  cl$fg_qc_pass <- !multi
  res$calls <- cl; res
}

.fg_flags <- function(lst) {
  f <- do.call(cbind, lst); nm <- names(lst)
  out <- apply(f, 1, function(r) paste(nm[which(r)], collapse = "; "))
  ifelse(nzchar(out), out, "OK")
}

.fg_get_meta <- function(x, col) {
  if (inherits(x, "Seurat")) return(x@meta.data[[col]])
  if (inherits(x, "SingleCellExperiment")) return(SummarizedExperiment::colData(x)[[col]])
  stop("`clusters` as a column name needs a Seurat or SingleCellExperiment object.")
}
