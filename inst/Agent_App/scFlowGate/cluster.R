# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# ---- cluster-level annotation -------------------------------------------------------------
#' Gate whole clusters and QC them
#'
#' Each cluster is treated as one population: a marker is "+" for the cluster when at least
#' \code{cluster_pos_frac} of its cells are positive ("++" when that many are bright), and
#' the CD45 > lineage > cell-type gates are applied to that percent-positive profile. The
#' cluster call is compared with the single-cell calls inside the cluster.
#'
#' @param res An \code{fg_result}.
#' @param clusters One cluster label per cell, in the order of \code{res$calls}.
#' @param cluster_pos_frac Fraction of cells that must be positive for a cluster-level "+".
#' @param purity_min Lineage purity below which a cluster is flagged "mixed lineage".
#' @param doublet_max Fraction of multi-lineage cells above which a cluster is flagged.
#' @param unresolved_max Fraction of unresolved cells above which a cluster is flagged.
#' @return \code{res} with \code{res$clusters} (one row per cluster: cluster call, majority
#'   single-cell call, lineage purity and composition, CD45+ fraction, multi-lineage and
#'   unresolved fractions, contradicting markers, \code{qc_flags} and \code{qc_status}
#'   PASS / NOTE / REVIEW) and per-cell \code{fg_cluster}, \code{fg_cluster_cell_type},
#'   \code{fg_cluster_lineage} and \code{fg_qc_cluster_outlier}.
#' @examples
#' sim <- fg_simulate(n_per_type = 20, context = "blood")
#' res <- fg_gate(sim$counts, context = "blood", verbose = FALSE)
#' res <- fg_cluster_annotate(res, sim$truth)
#' table(res$clusters$qc_status)
#' @export
fg_cluster_annotate <- function(res, clusters, cluster_pos_frac = 0.4, purity_min = 0.8,
                                doublet_max = 0.1, unresolved_max = 0.5) {
  cl <- res$calls
  if (length(clusters) != nrow(cl)) stop("`clusters` needs one label per cell.")
  clusters <- as.character(clusters); ids <- sort(unique(clusters))
  p <- res$params; I <- res$intensity; cut <- res$cuts
  M <- Matrix::sparseMatrix(i = seq_along(clusters), j = match(clusters, ids), x = 1,
                            dims = c(length(clusters), length(ids)))
  M <- M %*% Matrix::Diagonal(x = 1 / Matrix::colSums(M))       # column means
  frac <- function(L) { f <- as.matrix((L * 1) %*% M); dimnames(f) <- list(rownames(L), ids); f }
  fPos <- frac(I >= cut); fBri <- frac(I >= pmax(p$bright_cut, cut))
  fNeg <- frac(I >= pmax(p$lineage_neg_cut, cut))
  measC <- NULL; isoC <- NULL
  if (!is.null(res$isoform)) {
    # isoform evidence pooled over each cluster: a cluster-level 0/1 call per marker
    ip <- res$isoform$params
    Ms <- Matrix::sparseMatrix(i = seq_along(clusters), j = match(clusters, ids), x = 1,
                               dims = c(length(clusters), length(ids)))
    isoC <- .fg_iso_metrics(as.matrix(res$isoform$counts %*% Ms))
    colnames(isoC$value) <- colnames(isoC$reads) <- ids
    measC <- isoC$reads >= ip$min_reads
    vP <- (measC & !is.na(isoC$value) & isoC$value >= ip$pos) * 1
    vB <- (measC & !is.na(isoC$value) & isoC$value >= ip$bright) * 1
    rownames(vP) <- rownames(vB) <- rownames(measC) <- paste0("iso:", rownames(isoC$value))
    fPos <- rbind(fPos, vP); fBri <- rbind(fBri, vB); fNeg <- rbind(fNeg, vB)
  }
  A <- .fg_assign(fPos >= cluster_pos_frac, fBri >= cluster_pos_frac, fNeg >= cluster_pos_frac,
                  rownames(fPos), res$gates, res$lineage_gates, p$level1, p$min_score,
                  p$min_coverage, p$fail_penalty, p$ambiguity_margin, Meas = measC, cd45 = p$cd45 %||% "PTPRC")
  prof <- A$calls

  sp <- split(seq_len(nrow(cl)), factor(clusters, levels = ids))
  pct <- function(x) sprintf("%.0f%%", 100 * x)
  rows <- lapply(ids, function(id) {
    i <- sp[[id]]; c1 <- cl[i, ]
    vt <- sort(table(c1$fg_cell_type), decreasing = TRUE)
    lt <- sort(table(c1$fg_lineage), decreasing = TRUE)
    lin_n <- sum(!is.na(c1$fg_lineage))
    la <- sort(table(ifelse(is.na(c1$fg_lineage), "no lineage", c1$fg_lineage)), decreasing = TRUE)
    comp <- paste0(names(la)[seq_len(min(3, length(la)))], " ",
                   pct(la[seq_len(min(3, length(la)))] / length(i)), collapse = "; ")
    pc <- prof[id, ]
    # marker check of the cluster call against the cluster's own % positive
    mm <- NA_integer_; mm_list <- ""
    if (!grepl("nresolved", pc$fg_cell_type)) {
      gg <- res$gates[res$gates$cell_type == pc$fg_cell_type & res$gates$weight > 0, ]
      bad <- character(0)
      for (r in seq_len(nrow(gg))) {
        gs <- intersect(strsplit(gg$genes[r], ";")[[1]], rownames(fPos)); if (!length(gs)) next
        if (!is.null(measC) && any(gs %in% rownames(measC)) &&
            !any(measC[intersect(gs, rownames(measC)), id])) next     # isoform not measured
        fp <- max(fPos[gs, id]); fb <- max(fBri[gs, id])
        ok <- switch(gg$rule[r], pos = fp >= cluster_pos_frac, bright = fb >= cluster_pos_frac,
                     neg = fp < cluster_pos_frac, notbright = fb < cluster_pos_frac)
        if (!ok) bad <- c(bad, paste0(gg$marker[r], " (exp ", gg$expression[r], ", ", pct(fp), " pos)"))
      }
      mm <- length(bad); mm_list <- paste(bad, collapse = "; ")
    }
    data.frame(cluster = id, n_cells = length(i),
               cluster_cell_type = pc$fg_cell_type, cluster_lineage = pc$fg_lineage,
               cluster_path = pc$fg_path, cluster_score = pc$fg_score,
               cluster_ambiguous = pc$fg_ambiguous, cluster_runner_up = pc$fg_second,
               vote_cell_type = names(vt)[1], vote_frac = round(vt[[1]] / length(i), 3),
               vote_lineage = if (length(lt)) names(lt)[1] else NA,
               lineage_purity = if (lin_n) round(lt[[1]] / lin_n, 3) else NA,
               lineage_composition = comp,
               cd45_pos_frac = if ((res$params$cd45 %||% "PTPRC") %in% rownames(fPos)) round(fPos[res$params$cd45 %||% "PTPRC", id], 3) else NA,
               pct_multi_lineage = round(mean(c1$fg_qc_multi_lineage), 3),
               pct_unresolved = round(mean(grepl("nresolved", c1$fg_cell_type)), 3),
               n_marker_mismatch = mm, marker_mismatches = mm_list,
               iso_CD45RA = if (!is.null(isoC)) round(isoC$value["CD45RA", id], 3) else NA,
               iso_CD45RO = if (!is.null(isoC)) round(isoC$value["CD45RO", id], 3) else NA,
               iso_reads = if (!is.null(isoC)) isoC$reads["CD45RA", id] else NA,
               stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows)
  flags <- list(
    "lineage mismatch (cluster profile vs cells)" = !is.na(tab$cluster_lineage) & !is.na(tab$vote_lineage) &
        tab$cluster_lineage != tab$vote_lineage,
    "mixed lineage" = !is.na(tab$lineage_purity) & tab$lineage_purity < purity_min,
    "possible doublets" = tab$pct_multi_lineage > doublet_max,
    "CD45 mixed" = !is.na(tab$cd45_pos_frac) & tab$cd45_pos_frac > 0.2 & tab$cd45_pos_frac < 0.8,
    "markers disagree with call" = !is.na(tab$n_marker_mismatch) & tab$n_marker_mismatch >= 2,
    "cell type differs from cell majority" = !grepl("nresolved", tab$cluster_cell_type) &
        tab$cluster_cell_type != tab$vote_cell_type,
    "mostly unresolved" = tab$pct_unresolved > unresolved_max)
  tab$qc_flags <- .fg_flags(flags)
  severe <- flags[[1]] | flags[[2]] | flags[[3]] | flags[[5]]
  tab$qc_status <- ifelse(severe, "REVIEW", ifelse(tab$qc_flags == "OK", "PASS", "NOTE"))
  rownames(tab) <- tab$cluster

  # per-cell: cluster call and cluster-outlier flag
  k <- match(clusters, tab$cluster)
  cl$fg_cluster <- clusters
  cl$fg_cluster_cell_type <- tab$cluster_cell_type[k]
  cl$fg_cluster_lineage <- tab$cluster_lineage[k]
  outl <- !is.na(cl$fg_lineage) & !is.na(cl$fg_cluster_lineage) & cl$fg_lineage != cl$fg_cluster_lineage
  cl$fg_qc_cluster_outlier <- outl
  cl$fg_qc_flag <- ifelse(outl, ifelse(cl$fg_qc_flag == "OK", "cluster outlier",
                                       paste0(cl$fg_qc_flag, "; cluster outlier")), cl$fg_qc_flag)
  cl$fg_qc_pass <- cl$fg_qc_pass & !outl
  res$calls <- cl; res$clusters <- tab
  res$cluster_profile <- list(frac_pos = fPos, frac_bright = fBri, scores = A$SC)
  res
}

#' Cluster lineage QC plot
#'
#' Stacked bars of each cluster's single-cell lineage calls (multi-lineage cells in black),
#' labelled with the cluster-level call; [!] marks REVIEW and [?] NOTE clusters.
#' Requires \pkg{ggplot2}.
#'
#' @param res An \code{fg_result} with clusters.
#' @return A ggplot object.
#' @export
fg_qc_plot <- function(res) {
  if (is.null(res$clusters)) stop("Run fg_gate(..., clusters = ) or fg_cluster_annotate() first.")
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2.")
  cl <- res$calls; tab <- res$clusters
  lin <- ifelse(is.na(cl$fg_lineage), "Unresolved", cl$fg_lineage)
  lin[cl$fg_qc_multi_lineage] <- "Multi-lineage (QC)"
  df <- as.data.frame(table(cluster = cl$fg_cluster, lineage = lin), stringsAsFactors = FALSE)
  df <- df[df$Freq > 0, ]
  df$frac <- df$Freq / tab$n_cells[match(df$cluster, tab$cluster)]
  ord <- tab$cluster[order(tab$cluster_lineage, tab$cluster)]
  df$cluster <- factor(df$cluster, levels = ord)
  lab <- data.frame(cluster = factor(tab$cluster, levels = ord), y = 1.02,
                    t = paste0(ifelse(tab$qc_status == "REVIEW", "[!] ", ifelse(tab$qc_status == "NOTE", "[?] ", "")),
                               tab$cluster_cell_type))
  ggplot2::ggplot(df, ggplot2::aes(cluster, frac, fill = lineage)) +
    ggplot2::geom_col(width = 0.85) +
    ggplot2::scale_fill_manual(values = .fg_lineage_colours(unique(df$lineage))) +
    ggplot2::geom_text(data = lab, ggplot2::aes(cluster, y, label = t), inherit.aes = FALSE,
                       angle = 90, hjust = 0, size = 3) +
    ggplot2::scale_y_continuous(limits = c(0, 2.1), breaks = seq(0, 1, 0.25), labels = function(x) paste0(100 * x, "%")) +
    ggplot2::labs(x = "Cluster", y = "Cells (single-cell lineage call)", fill = "Lineage",
                  title = "Cluster lineage QC", subtitle = "Text: cluster-level call; [!] review, [?] note") +
    ggplot2::theme_classic() + ggplot2::theme(legend.text = ggplot2::element_text(size = 8))
}

.fg_lineage_colours <- function(lins) {
  base <- c("Progenitor" = "#8C564B", "B cell / plasma cell" = "#1F77B4", "T cell" = "#D62728",
            "NK cell / ILC" = "#FF9896", "Monocyte / macrophage / DC" = "#2CA02C",
            "Granulocyte" = "#98DF8A", "Mast cell / basophil" = "#BCBD22",
            "Keratinocyte / epithelial" = "#E377C2", "Melanocytic" = "#7F3C8D",
            "Fibroblast" = "#FF7F0E", "Adipocyte" = "#FFBB78", "Endothelial" = "#17BECF",
            "Perivascular" = "#9EDAE5", "Unresolved" = "grey75", "Multi-lineage (QC)" = "black")
  out <- base[lins]; miss <- is.na(out)
  if (any(miss)) out[miss] <- grDevices::hcl.colors(sum(miss), "Dark 3")
  stats::setNames(out, lins)
}
