# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# ---- data access -----------------------------------------------------------------
.fg_get_data <- function(x, assay = NULL, layer = "data", reduction = "pca") {
  emb <- NULL
  if (inherits(x, "Seurat")) {
    if (!requireNamespace("SeuratObject", quietly = TRUE)) stop("Install SeuratObject.")
    assay <- assay %||% SeuratObject::DefaultAssay(x)
    v5 <- exists("Layers", envir = asNamespace("SeuratObject"), inherits = FALSE)
    get_layer <- function(l) {
      if (v5) {
        if (!l %in% SeuratObject::Layers(x, assay = assay)) return(NULL)
        return(tryCatch(suppressWarnings(SeuratObject::LayerData(x, assay = assay, layer = l)),
                        error = function(e) NULL))
      }
      tryCatch(SeuratObject::GetAssayData(x, assay = assay, slot = l), error = function(e) NULL)
    }
    m <- get_layer(layer)
    # a Seurat object that was never normalised has no data layer (v5) or a copy of the
    # counts (v4); counts vs log-normalised values are detected in .fg_normalise()
    if (is.null(m) || length(m) == 0 || (inherits(m, "sparseMatrix") && length(m@x) == 0))
      m <- get_layer("counts")
    lognorm <- NA
    if (is.null(m)) stop("No '", layer, "' or 'counts' layer in assay ", assay, ".")
    if (!is.null(reduction) && reduction %in% names(x@reductions))
      emb <- SeuratObject::Embeddings(x, reduction)
    return(list(m = m, emb = emb, lognorm = lognorm))
  }
  if (inherits(x, "SingleCellExperiment")) {
    an <- SummarizedExperiment::assayNames(x)
    a <- assay %||% (if ("logcounts" %in% an) "logcounts" else an[1])
    m <- SummarizedExperiment::assay(x, a)
    rd <- SingleCellExperiment::reducedDimNames(x)
    if (!is.null(reduction) && toupper(reduction) %in% toupper(rd))
      emb <- SingleCellExperiment::reducedDim(x, rd[toupper(rd) == toupper(reduction)][1])
    return(list(m = m, emb = emb, lognorm = a == "logcounts"))
  }
  if (is.matrix(x) || inherits(x, "Matrix")) return(list(m = x, emb = NULL, lognorm = NA))
  stop("x must be a genes x cells matrix, a Seurat object or a SingleCellExperiment.")
}

.fg_normalise <- function(m, lognorm, verbose) {
  m <- methods::as(m, "CsparseMatrix")
  if (is.na(lognorm)) {
    v <- m@x[seq_len(min(1e5, length(m@x)))]
    lognorm <- !(all(abs(v - round(v)) < 1e-8) && max(v) > 20)
  }
  if (!lognorm) {
    .fg_msg(verbose, "Counts detected: log1p(CP10k) normalising.")
    cs <- Matrix::colSums(m); cs[cs == 0] <- 1
    dn <- dimnames(m); m <- m %*% Matrix::Diagonal(x = 1e4 / cs); dimnames(m) <- dn
    m@x <- log1p(m@x)
  }
  m
}

# randomised PCA on implicitly centred / scaled sparse genes x cells matrix
.fg_rpca <- function(X, npcs = 30, iters = 3, seed = 1, scale = TRUE) {
  set.seed(seed)
  n <- ncol(X); mu <- Matrix::rowMeans(X)
  sdv <- if (scale) sqrt(pmax(Matrix::rowMeans(X^2) - mu^2, 1e-8)) else rep(1, nrow(X))
  Xs <- Matrix::Diagonal(x = 1 / sdv) %*% X; mus <- mu / sdv
  Amul  <- function(B) as.matrix(Matrix::crossprod(Xs, B)) - matrix(1, n, 1) %*% (mus %*% B)  # (cells x genes) %*% B
  Atmul <- function(B) as.matrix(Xs %*% B) - mus %*% matrix(colSums(B), 1)                  # t(A) %*% B
  l <- npcs + 10
  Q <- qr.Q(qr(Amul(matrix(stats::rnorm(nrow(X) * l), nrow(X)))))
  for (i in seq_len(iters)) Q <- qr.Q(qr(Amul(qr.Q(qr(Atmul(Q))))))
  s <- svd(t(Atmul(Q)), nu = npcs, nv = 0)
  emb <- (Q %*% s$u) %*% diag(s$d[seq_len(npcs)])
  colnames(emb) <- paste0("PC", seq_len(npcs)); emb
}

.fg_knn <- function(emb, k, verbose) {
  n <- nrow(emb); k <- min(k, n)
  if (requireNamespace("RANN", quietly = TRUE)) return(RANN::nn2(emb, k = k)$nn.idx)
  .fg_msg(verbose, "kNN by brute force (install 'RANN' for large data sets).")
  idx <- matrix(0L, n, k); sq <- rowSums(emb^2)
  cs <- max(50, floor(2e7 / n))                     # keep each distance block ~160 MB
  for (s in split(seq_len(n), ceiling(seq_len(n) / cs))) {
    d <- -(outer(sq[s], sq, "+") - 2 * emb[s, , drop = FALSE] %*% t(emb))   # negative distance
    for (j in seq_len(k)) { b <- max.col(d, ties.method = "first"); idx[s, j] <- b
                            d[cbind(seq_along(s), b)] <- -Inf }
  }
  idx
}

.fg_otsu <- function(v, lo = 0.1, hi = 0.5) {
  h <- graphics::hist(pmin(v, 1), breaks = seq(0, 1, length.out = 51), plot = FALSE)
  p <- h$counts / sum(h$counts); mids <- h$mids
  w0 <- cumsum(p); m0 <- cumsum(p * mids); mt <- m0[length(m0)]
  sb <- (mt * w0 - m0)^2 / (w0 * (1 - w0)); sb[!is.finite(sb)] <- 0
  min(max(mids[which.max(sb)], lo), hi)
}
