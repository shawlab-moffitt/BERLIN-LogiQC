# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# ---- main ---------------------------------------------------------------------------
#' Hierarchical flow-style gating of single-cell data
#'
#' Gates every cell CD45 > lineage > cell type, using kNN-smoothed marker pseudo-intensities,
#' then runs the lineage-mismatch QC (\code{\link{fg_qc}}) and, if \code{clusters} is given,
#' cluster-level gating (\code{\link{fg_cluster_annotate}}).
#'
#' @param x Genes x cells matrix (dense or \code{dgCMatrix}; raw counts or log-normalised;
#'   gene symbols as row names), a Seurat object (v4/v5) or a SingleCellExperiment.
#' @param species "human" (default) or "mouse": picks the shipped gate tables and the CD45 gene
#'   (PTPRC / Ptprc). Mouse tables use MGI symbols and mouse-defined populations.
#' @param gates Cell-type gate table (\code{\link{fg_load_gates}} or
#'   \code{\link{fg_read_workbook}}).
#' @param lineage_gates Lineage gate table (\code{\link{fg_lineage_gates}}).
#' @param context Candidate cell types: "all", "blood", "bone_marrow" or "skin_cancer".
#' @param cell_types Optional explicit vector of cell types (overrides \code{context}).
#' @param level1 "cd45" splits by PTPRC first; "none" tests every lineage on every cell.
#' @param assay,layer Assay and layer/slot to read from a Seurat object (or the assay of an SCE).
#' @param reduction Name of the reduction used for the kNN graph (default "pca").
#' @param embedding Cells x dims matrix for the kNN graph; overrides \code{reduction}.
#' @param k Neighbours used for smoothing (\code{k = 1} turns smoothing off).
#' @param knn_features Genes for the internal PCA when no embedding is available: "panel"
#'   (the gate genes, like clustering a cytometry panel) or "hvg" (top variable genes + panel).
#' @param npcs,nfeatures Number of PCs and of variable genes for the internal PCA.
#' @param scale_pca Scale genes to unit variance before the internal PCA.
#' @param pos_cut,bright_cut Pseudo-intensity cut-offs (0-1) for "+" and "++".
#' @param lineage_neg_cut A lineage gate's exclusion genes count only above this intensity
#'   (more tolerant than \code{pos_cut} of ambient RNA).
#' @param cuts "fixed" (\code{pos_cut} for every gene) or "auto" (per-gene Otsu split, 0.1-0.5).
#' @param thresholds Named vector of per-gene positive cut-offs, e.g. \code{c(FOXP3 = 0.1)}.
#' @param scale_quantile,min_scale Each gene's smoothed expression is divided by
#'   \code{max(quantile(scale_quantile), min_scale)} to give the 0-1 pseudo-intensity.
#' @param min_score Fraction of a gate's weighted markers a cell must meet to enter it.
#' @param min_coverage Fraction of a gate's marker weight that must be measured for the
#'   gate to be tested.
#' @param fail_penalty Weight of a failed marker vs a passed one when choosing between
#'   gates a cell passes (net evidence = passed - fail_penalty x failed).
#' @param ambiguity_margin Net-evidence gap (in markers) to the runner-up gate below which a
#'   call is flagged ambiguous.
#' @param clusters Optional cluster labels: a vector (one per cell) or the name of a Seurat
#'   meta.data / SCE colData column.
#' @param cluster_pos_frac Fraction of a cluster's cells that must be positive for the
#'   cluster to be called positive for a marker.
#' @param isoform Optional isoform evidence from \code{\link{fg_ptprc_isoforms}} (junction
#'   reads); passed to \code{\link{fg_isoform_refine}} with default settings.
#' @param compat Lineage compatibility matrix for the QC (\code{\link{fg_lineage_compat}}).
#' @param qc_min_genes,qc_min_raw_genes Lineage genes a cell must be positive for (smoothed)
#'   or bright for (its own unsmoothed profile) in each of two incompatible lineages to be
#'   flagged multi-lineage. \code{qc_min_raw_genes = Inf} uses smoothed evidence only.
#' @param seed Random seed for the internal PCA.
#' @param verbose Print progress messages.
#' @return An object of class \code{fg_result}: a list with \code{calls} (one row per cell:
#'   \code{fg_level1}, \code{fg_cd45}, \code{fg_lineage}, \code{fg_cell_type},
#'   \code{fg_score}, \code{fg_second}, \code{fg_margin}, \code{fg_ambiguous},
#'   \code{fg_path} and the \code{fg_qc_*} columns), \code{scores} (cells x cell types),
#'   \code{intensity} (panel genes x cells), \code{cuts}, the gates used and, with clusters,
#'   \code{clusters} (one row per cluster).
#' @seealso \code{\link{scFlowGate}}, \code{\link{fg_cluster_annotate}}, \code{\link{fg_qc}}
#' @examples
#' sim <- fg_simulate(n_per_type = 20, context = "blood", seed = 1)
#' res <- fg_gate(sim$counts, context = "blood", clusters = sim$truth, verbose = FALSE)
#' res
#' mean(res$calls$fg_cell_type == sim$truth)
#' head(res$clusters[, c("cluster_cell_type", "lineage_purity", "qc_status")])
#' @export
fg_gate <- function(x, gates = fg_load_gates(species = species),
                    lineage_gates = fg_lineage_gates(species = species), species = c("human", "mouse"),
                    context = "all", cell_types = NULL, level1 = c("cd45", "none"),
                    assay = NULL, layer = "data", reduction = "pca", embedding = NULL,
                    k = 10, knn_features = c("panel", "hvg"), npcs = 30, nfeatures = 2000,
                    scale_pca = TRUE,
                    pos_cut = 0.2, bright_cut = 0.5, lineage_neg_cut = 0.35, cuts = c("fixed", "auto"),
                    thresholds = NULL, scale_quantile = 0.995, min_scale = 0.5,
                    min_score = 0.7, min_coverage = 0.5, fail_penalty = 2, ambiguity_margin = 1,
                    clusters = NULL, cluster_pos_frac = 0.4, isoform = NULL, compat = fg_lineage_compat(),
                    qc_min_genes = 2, qc_min_raw_genes = 3, seed = 1, verbose = TRUE) {
  species <- match.arg(species)
  level1 <- match.arg(level1); cuts <- match.arg(cuts); knn_features <- match.arg(knn_features)
  cd45 <- if (species == "mouse") "Ptprc" else "PTPRC"
  d <- .fg_get_data(x, assay, layer, reduction)
  m <- .fg_normalise(d$m, d$lognorm, verbose)
  if (is.null(rownames(m))) stop("The matrix needs gene symbols as row names.")
  cells <- colnames(m) %||% paste0("cell", seq_len(ncol(m)))
  n <- ncol(m)

  # gates in scope
  g <- .fg_context(gates, context, cell_types)
  g <- cbind(g, .fg_rule(g$expression, g$marker_kind))
  lg <- lineage_gates[lineage_gates$lineage %in% unique(g$lineage), ]
  splitg <- function(s) if (is.na(s) || !nzchar(s)) character(0) else strsplit(s, ";")[[1]]
  genes_all <- unique(c(cd45, unlist(lapply(g$genes, splitg)),
                        unlist(lapply(lg$positive_any, splitg)), unlist(lapply(lg$negative_all, splitg))))
  present <- intersect(genes_all, rownames(m))
  # catch a species mix-up (mouse symbols are mostly title case, human all upper case)
  other <- if (species == "human") .fg_title(genes_all) else toupper(genes_all)
  if (length(present) < 0.2 * length(genes_all) && sum(other %in% rownames(m)) > 2 * length(present))
    stop("Few gate genes match the data, but their ", if (species == "human") "mouse" else "human",
         " forms do. Use species = \"", if (species == "human") "mouse" else "human", "\".")
  missing <- setdiff(genes_all, present)
  .fg_msg(verbose, sprintf("%d cells | %d cell types in %d lineages | %d/%d gate genes found",
                           n, length(unique(g$cell_type)), nrow(lg), length(present), length(genes_all)))

  # kNN graph and smoothing
  emb <- embedding %||% d$emb
  if (k > 1) {
    if (is.null(emb)) {
      .fg_msg(verbose, "Computing PCA for the kNN graph ...")
      if (knn_features == "panel") {
        hv <- match(present, rownames(m))           # cluster on the panel, as in cytometry
      } else {
        mu <- Matrix::rowMeans(m); v <- Matrix::rowMeans(m^2) - mu^2
        hv <- order(v, decreasing = TRUE)[seq_len(min(nfeatures, sum(v > 0)))]
        hv <- union(hv, match(present, rownames(m)))
      }
      emb <- .fg_rpca(m[hv, , drop = FALSE], npcs = min(npcs, length(hv) - 1, n - 1), seed = seed,
                      scale = scale_pca)
    }
    nn <- .fg_knn(as.matrix(emb), k, verbose)
    W <- Matrix::sparseMatrix(i = rep(seq_len(n), ncol(nn)), j = as.vector(nn),
                              x = 1 / ncol(nn), dims = c(n, n))
    S <- as.matrix(m[present, , drop = FALSE] %*% Matrix::t(W))
  } else { S <- as.matrix(m[present, , drop = FALSE]); nn <- matrix(seq_len(n), n, 1) }
  rownames(S) <- present; colnames(S) <- cells

  # pseudo-intensity 0-1
  den <- pmax(apply(S, 1, stats::quantile, probs = scale_quantile, names = FALSE), min_scale)
  I <- pmin(S / den, 1)
  cut <- stats::setNames(rep(pos_cut, length(present)), present)
  if (cuts == "auto") cut[] <- apply(I, 1, .fg_otsu)
  if (!is.null(thresholds)) cut[intersect(names(thresholds), present)] <- thresholds[intersect(names(thresholds), present)]
  Pos <- I >= cut                     # genes x cells
  Bri <- I >= pmax(bright_cut, cut)
  NegL <- I >= pmax(lineage_neg_cut, cut)    # "clearly positive", used for lineage exclusions

  # raw (unsmoothed) lineage evidence for the doublet / multi-lineage QC
  Iraw <- pmin(as.matrix(m[present, , drop = FALSE]) / den, 1)
  RawB <- Iraw >= pmax(bright_cut, cut); rm(Iraw)
  raw_lin <- sapply(seq_len(nrow(lg)), function(i) {
    gs <- intersect(splitg(lg$positive_any[i]), present)
    if (!length(gs)) return(integer(n)); colSums(RawB[gs, , drop = FALSE]) })
  raw_lin <- matrix(raw_lin, n, dimnames = list(cells, lg$lineage)); rm(RawB)
  sm_lin <- sapply(seq_len(nrow(lg)), function(i) {
    gs <- intersect(splitg(lg$positive_any[i]), present)
    if (!length(gs)) return(integer(n)); colSums(Pos[gs, , drop = FALSE]) })
  sm_lin <- matrix(sm_lin, n, dimnames = list(cells, lg$lineage))

  A <- .fg_assign(Pos, Bri, NegL, present, g, lg, level1, min_score, min_coverage,
                  fail_penalty, ambiguity_margin, verbose, cd45 = cd45)
  calls <- A$calls
  calls$fg_cd45 <- if (cd45 %in% present) round(I[cd45, ], 3) else NA
  calls <- calls[, c("cell", "fg_level1", "fg_cd45", setdiff(names(calls), c("cell", "fg_level1", "fg_cd45")))]
  res <- structure(list(calls = calls, scores = A$SC, evidence = A$EV, lineage_pass = A$LG,
                 lineage_pass_any = A$LGraw, knn = nn, lineage_pos_genes = sm_lin, lineage_raw_bright = raw_lin, intensity = I, cuts = cut,
                 gates = g, lineage_gates = lg, coverage = A$cov, missing_genes = missing,
                 params = list(species = species, cd45 = cd45, context = context, level1 = A$level1, k = k, pos_cut = pos_cut,
                               bright_cut = bright_cut, cuts = cuts, min_score = min_score,
                               min_coverage = min_coverage, lineage_neg_cut = lineage_neg_cut,
                               fail_penalty = fail_penalty, ambiguity_margin = ambiguity_margin)),
            class = "fg_result")
  res <- fg_qc(res, compat = compat, qc_min_genes = qc_min_genes, qc_min_raw_genes = qc_min_raw_genes)
  if (!is.null(clusters) && length(clusters) == 1 && is.character(clusters))
    clusters <- .fg_get_meta(x, clusters)
  if (!is.null(isoform))
    res <- fg_isoform_refine(res, isoform, clusters = clusters, verbose = verbose)
  if (!is.null(clusters))
    res <- fg_cluster_annotate(res, clusters, cluster_pos_frac = cluster_pos_frac)
  res
}

#' Gate cells and write the calls into a Seurat or SingleCellExperiment object
#'
#' Runs \code{\link{fg_gate}} and, for Seurat / SCE input, adds the \code{fg_*} columns
#' with \code{\link{fg_annotate}}.
#'
#' @param x A Seurat object, a SingleCellExperiment, or a genes x cells matrix.
#' @param ... Passed to \code{\link{fg_gate}}.
#' @return The annotated object, or an \code{fg_result} for matrix input.
#' @examples
#' sim <- fg_simulate(n_per_type = 20, context = "blood")
#' res <- scFlowGate(sim$counts, context = "blood", verbose = FALSE)
#' table(res$calls$fg_lineage)
#' @export
scFlowGate <- function(x, ...) {
  res <- fg_gate(x, ...)
  if (inherits(x, "Seurat") || inherits(x, "SingleCellExperiment")) return(fg_annotate(x, res))
  res
}

#' Add scFlowGate calls to a Seurat or SingleCellExperiment object
#'
#' @param x A Seurat object or SingleCellExperiment.
#' @param res The \code{fg_result} from \code{\link{fg_gate}} on the same cells.
#' @return \code{x} with \code{fg_*} columns in meta.data / colData; for Seurat the
#'   cut-offs, parameters and cluster table are kept in \code{x@misc$scFlowGate}.
#' @export
fg_annotate <- function(x, res) {
  cl <- res$calls[, setdiff(names(res$calls), "cell")]
  if (inherits(x, "Seurat")) {
    for (nm in names(cl)) x@meta.data[[nm]] <- cl[colnames(x), nm]
    x@misc$scFlowGate <- res[intersect(c("cuts", "coverage", "missing_genes", "params", "clusters"), names(res))]
  } else if (inherits(x, "SingleCellExperiment")) {
    for (nm in names(cl)) SummarizedExperiment::colData(x)[[nm]] <- cl[colnames(x), nm]
  } else stop("x must be Seurat or SingleCellExperiment.")
  x
}
