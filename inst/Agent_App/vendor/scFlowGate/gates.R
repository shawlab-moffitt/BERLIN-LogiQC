# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# ---- gate tables --------------------------------------------------------------
#' Load the cell-type gate table
#'
#' One row per marker per cell type, exported from the marker workbook
#' (\code{inst/extdata/celltype_gates.tsv}).
#'
#' @param path Optional path to an edited copy of the TSV. Default: the shipped table.
#' @param species "human" (HGNC symbols) or "mouse" (MGI symbols; see
#'   \code{inst/extdata/mouse_gates_dropped.md} for what differs from the human table).
#' @return A data.frame with columns \code{lineage}, \code{group}, \code{cell_type},
#'   \code{where_found}, \code{marker}, \code{genes} (";"-separated HGNC symbols),
#'   \code{expression} (flow call: ++, +, dim, lo, -, ...), \code{marker_kind} and
#'   \code{key_paper_doi}.
#' @examples
#' g <- fg_load_gates()
#' head(g[g$cell_type == "Regulatory T cell (Treg)", c("marker", "genes", "expression")])
#' @export
fg_load_gates <- function(path = NULL, species = c("human", "mouse")) {
  species <- match.arg(species)
  path <- path %||% .fg_extdata(if (species == "mouse") "celltype_gates_mouse.tsv" else "celltype_gates.tsv")
  g <- utils::read.delim(path, quote = "", stringsAsFactors = FALSE,
                         check.names = FALSE, encoding = "UTF-8")
  need <- c("lineage", "cell_type", "marker", "genes", "expression", "marker_kind")
  if (!all(need %in% names(g))) stop("Gate table needs columns: ", paste(need, collapse = ", "))
  g
}

#' Load the lineage (level-2) gate table
#'
#' @param path Optional path to an edited copy of \code{inst/extdata/lineage_gates.tsv}.
#' @param species "human" or "mouse".
#' @return A data.frame with columns \code{level1} (Immune / Non-immune), \code{lineage},
#'   \code{positive_any} (a cell must be positive for at least one of these genes),
#'   \code{negative_all} (exclusion genes) and \code{note}.
#' @examples
#' fg_lineage_gates()[, c("lineage", "positive_any")]
#' @export
fg_lineage_gates <- function(path = NULL, species = c("human", "mouse")) {
  species <- match.arg(species)
  path <- path %||% .fg_extdata(if (species == "mouse") "lineage_gates_mouse.tsv" else "lineage_gates.tsv")
  utils::read.delim(path, quote = "", stringsAsFactors = FALSE, check.names = FALSE,
                    encoding = "UTF-8")
}

#' Read gates directly from the marker workbook
#'
#' Use this after editing \code{BM_Immune_Cell_Markers.xlsx} (a copy ships in
#' \code{inst/extdata}). Requires the \pkg{readxl} package.
#'
#' @param xlsx Path to the workbook.
#' @param sheet Sheet with one gene per row (default "Markers by cell type").
#' @param lineage_map Named character vector: cell type -> lineage. Cell types missing from it
#'   take their lineage from the shipped table, else "Unassigned lineage" (with a warning).
#' @return A gate table in the format of \code{\link{fg_load_gates}}.
#' @examples
#' \donttest{
#' if (requireNamespace("readxl", quietly = TRUE)) {
#'   xl <- system.file("extdata", "BM_Immune_Cell_Markers.xlsx", package = "scFlowGate")
#'   g <- fg_read_workbook(xl)
#'   length(unique(g$cell_type))
#' }
#' }
#' @export
fg_read_workbook <- function(xlsx, sheet = "Markers by cell type", lineage_map = NULL) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Install 'readxl' to read the workbook.")
  x <- as.data.frame(readxl::read_excel(xlsx, sheet = sheet))
  if (is.null(lineage_map)) {
    sh <- fg_load_gates()
    lineage_map <- stats::setNames(sh$lineage, sh$cell_type)
  }
  key <- paste(x[["Cell type"]], x[["Marker (flow name)"]], sep = "\r")
  sp <- split(seq_len(nrow(x)), factor(key, levels = unique(key)))
  out <- do.call(rbind, lapply(sp, function(i) {
    r <- x[i[1], ]
    data.frame(lineage = unname(lineage_map[r[["Cell type"]]] %||% NA),
               group = r[["Group"]], cell_type = r[["Cell type"]],
               where_found = r[["Where found"]], marker = r[["Marker (flow name)"]],
               genes = paste(unique(x[["Official gene symbol"]][i]), collapse = ";"),
               expression = r[["Expression"]], marker_kind = r[["Marker kind"]],
               key_paper_doi = r[["Key paper DOI"]] %||% NA, stringsAsFactors = FALSE)
  }))
  out$lineage[is.na(out$lineage)] <- "Unassigned lineage"
  if (any(out$lineage == "Unassigned lineage"))
    warning("Some cell types have no lineage; add them to `lineage_map`: ",
            paste(unique(out$cell_type[out$lineage == "Unassigned lineage"]), collapse = "; "))
  rownames(out) <- NULL
  out
}

# ---- how each flow call becomes a gate rule ----------------------------------
# rule: pos (>= pos cut), bright (>= bright cut; half credit if only pos),
#       neg (< pos cut), notbright (< bright cut), ignore
.fg_rule <- function(expression, kind) {
  e <- enc2utf8(trimws(as.character(expression)))
  e <- gsub("-", "\u2212", e, fixed = TRUE, useBytes = TRUE)   # accept ASCII minus too
  Encoding(e) <- "UTF-8"
  rule <- ifelse(e == "++", "bright",
          ifelse(e %in% c("+", "+/lo"), "pos",
          ifelse(e == "\u2212", "neg",
          ifelse(e %in% c("dim", "lo", "int", "\u2212/lo", "lo/\u2212"), "notbright", "ignore"))))
  w <- ifelse(rule == "ignore", 0, ifelse(rule == "notbright", 0.5, 1))
  # protein-level markers RNA cannot read
  bad <- kind %in% c("Isoform", "Reagent")
  rule[bad] <- "ignore"; w[bad] <- 0
  w[kind == "Carbohydrate"] <- w[kind == "Carbohydrate"] * 0.5   # enzyme gene, indirect
  data.frame(rule = rule, weight = w, stringsAsFactors = FALSE)
}

.fg_context <- function(g, context, cell_types) {
  if (!is.null(cell_types)) {
    miss <- setdiff(cell_types, g$cell_type)
    if (length(miss)) warning("Unknown cell types ignored: ", paste(miss, collapse = "; "))
    return(g[g$cell_type %in% cell_types, ])
  }
  wf <- g$where_found %||% rep("", nrow(g))
  keep <- switch(context,
    all = rep(TRUE, nrow(g)),
    blood = grepl("Blood", wf),
    bone_marrow = grepl("Bone marrow|Blood|marrow", wf),
    skin_cancer = !(g$group %in% "Stem & progenitor") &
                  !grepl("^Bone marrow", wf),
    stop("context must be one of: all, blood, bone_marrow, skin_cancer"))
  g[keep, ]
}

#' Print the gating hierarchy
#'
#' @param gates,lineage_gates Gate tables (see \code{\link{fg_load_gates}}).
#' @param species "human" or "mouse" (which shipped tables to print).
#' @return Invisibly \code{NULL}; prints CD45 > lineage > cell-type gates with their markers.
#' @examples
#' fg_gate_tree()
#' @export
fg_gate_tree <- function(gates = fg_load_gates(species = species), lineage_gates = fg_lineage_gates(species = species),
                         species = c("human", "mouse")) {
  species <- match.arg(species); cd45 <- if (species == "mouse") "Ptprc" else "PTPRC"
  for (l1 in unique(lineage_gates$level1)) {
    cat(l1, if (l1 == "Immune") paste0("(", cd45, "+)") else paste0("(", cd45, "-)"), "\n")
    lg <- lineage_gates[lineage_gates$level1 == l1, ]
    for (i in seq_len(nrow(lg))) {
      cat("  |-- ", lg$lineage[i], " [", gsub(";", "|", lg$positive_any[i]), "+",
          if (nzchar(lg$negative_all[i])) paste0("; ", gsub(";", ",", lg$negative_all[i]), " -") , "]\n", sep = "")
      for (ct in unique(gates$cell_type[gates$lineage == lg$lineage[i]])) {
        s <- gates[gates$cell_type == ct, ]
        r <- .fg_rule(s$expression, s$marker_kind)
        lab <- paste0(ifelse(grepl("^Lineage", s$marker), "Lin", sapply(strsplit(s$genes, ";"), `[`, 1)),
                      stats::setNames(c("++", "+", "\u2212", "lo", "?"), c("bright", "pos", "neg", "notbright", "ignore"))[r$rule])
        cat("      |-- ", ct, ": ", paste(lab[r$rule != "ignore"], collapse = " "), "\n", sep = "")
      }
    }
  }
  invisible(NULL)
}
