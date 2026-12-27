# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Isoform evidence from splice-junction reads: CD45RA / RB / RC / RO ----------------
#
# PTPRC (CD45) has three cassette exons (4 = A, 5 = B, 6 = C) between a constitutive
# upstream exon (exon 3) and downstream exon (exon 7). The CD45RA, RB and RC epitopes are
# encoded by exons A, B and C; CD45RO is the isoform that skips all three. Each splice
# junction between these five exons therefore reports which exons a transcript carries:
#
#   up-A  up-B  up-C  up-down      junctions leaving the upstream exon
#   A-B   A-C   A-down             ... leaving exon A
#   B-C   B-down                   ... leaving exon B
#   C-down                         ... leaving exon C
#
# PSI(X) = (inclusion/2) / (inclusion/2 + exclusion), inclusion = junctions touching X,
# exclusion = junctions spanning X.  RO fraction = share of junctions from the upstream exon
# and into the downstream exon that are the up-down (all-skipped) junction.

.fg_iso_types <- c("up-A", "up-B", "up-C", "up-down", "A-B", "A-C", "A-down",
                   "B-C", "B-down", "C-down")

#' Locate the PTPRC (CD45) cassette exons
#'
#' Finds the upstream exon, the three cassette exons that encode the CD45RA, RB and RC
#' epitopes (exons 4-6) and the downstream exon, either from a GTF annotation or from
#' coordinates you supply. Check the result against your genome build (for example in a
#' genome browser) before relying on it.
#'
#' From a GTF: the transcript of the gene with most exons is taken as the full-length
#' (CD45RABC) model; an exon is a cassette exon when another transcript of the gene spans it
#' without including it; the first run of exactly three consecutive cassette exons (in
#' transcription order) is taken as A, B, C.
#'
#' @param gtf Path to a GTF file (plain or .gz; GENCODE / Ensembl / 10x reference). Reading
#'   a whole-genome GTF takes a minute or two; a GTF filtered to the gene is faster.
#' @param exons Alternatively, a data.frame with columns \code{role} ("up", "A", "B", "C",
#'   "down"), \code{chr}, \code{start}, \code{end} (1-based, inclusive) and \code{strand}.
#' @param gene Gene name in the GTF \code{gene_name} attribute.
#' @return A data.frame with one row per role (up, A, B, C, down) and the junction table as
#'   attribute \code{"junctions"} (intron coordinates of the ten informative junctions).
#' @examples
#' ex <- fg_ptprc_exons(exons = data.frame(
#'   role = c("up", "A", "B", "C", "down"), chr = "toy",
#'   start = c(1000, 2000, 3000, 4000, 5000), end = c(1100, 2200, 3150, 4140, 5100),
#'   strand = "+"))
#' attr(ex, "junctions")
#' @export
fg_ptprc_exons <- function(gtf = NULL, exons = NULL, gene = "PTPRC") {
  if (is.null(exons)) {
    if (is.null(gtf)) stop("Give a GTF file or an `exons` data.frame.")
    exons <- .fg_cassette_from_gtf(gtf, gene)
  }
  need <- c("role", "chr", "start", "end", "strand")
  if (!all(need %in% names(exons))) stop("`exons` needs columns: ", paste(need, collapse = ", "))
  exons <- exons[match(c("up", "A", "B", "C", "down"), exons$role), need]
  if (anyNA(exons$role)) stop("`exons` needs one row for each role: up, A, B, C, down.")
  exons$start <- as.integer(exons$start); exons$end <- as.integer(exons$end)
  rownames(exons) <- exons$role
  attr(exons, "junctions") <- .fg_iso_junctions(exons)
  exons
}

.fg_iso_junctions <- function(ex) {
  pairs <- do.call(rbind, strsplit(.fg_iso_types, "-"))
  j <- data.frame(type = .fg_iso_types, from = pairs[, 1], to = pairs[, 2], stringsAsFactors = FALSE)
  a <- ex[j$from, ]; b <- ex[j$to, ]
  left_end  <- ifelse(a$start < b$start, a$end, b$end)
  right_beg <- ifelse(a$start < b$start, b$start, a$start)
  j$chr <- ex$chr[1]; j$start <- left_end + 1L; j$end <- right_beg - 1L   # intron, 1-based
  j$id <- paste0(j$chr, ":", j$start, "-", j$end)
  j
}

.fg_cassette_from_gtf <- function(gtf, gene) {
  con <- if (grepl("\\.gz$", gtf)) gzfile(gtf, "r") else file(gtf, "r")
  on.exit(close(con))
  key <- paste0('gene_name "', gene, '"'); keep <- character(0)
  repeat {
    l <- readLines(con, n = 500000, warn = FALSE)
    if (!length(l)) break
    keep <- c(keep, l[grepl(key, l, fixed = TRUE) & grepl("\texon\t", l, fixed = TRUE)])
  }
  if (!length(keep)) stop("No exons of ", gene, " found in ", gtf)
  f <- do.call(rbind, strsplit(keep, "\t", fixed = TRUE))
  attr_get <- function(a, k) { m <- regmatches(a, regexpr(paste0(k, ' "[^"]+"'), a))
    out <- rep(NA_character_, length(a)); out[grepl(paste0(k, ' "'), a)] <- sub('.*"([^"]+)"', "\\1", m); out }
  ex <- data.frame(chr = f[, 1], start = as.integer(f[, 4]), end = as.integer(f[, 5]),
                   strand = f[, 7], tx = attr_get(f[, 9], "transcript_id"),
                   type = attr_get(f[, 9], "transcript_(type|biotype)"), stringsAsFactors = FALSE)
  if (any(ex$type == "protein_coding", na.rm = TRUE)) ex <- ex[ex$type %in% "protein_coding", ]
  tx <- split(ex, ex$tx)
  full <- tx[[which.max(vapply(tx, nrow, 1L))]]
  plus <- full$strand[1] == "+"
  full <- full[order(full$start, decreasing = !plus), ]
  span <- vapply(tx, function(t) c(min(t$start), max(t$end)), numeric(2))
  cassette <- vapply(seq_len(nrow(full)), function(i) {
    e <- full[i, ]
    any(vapply(seq_along(tx), function(k) {
      t <- tx[[k]]
      span[1, k] < e$start && span[2, k] > e$end && !any(t$start <= e$end & t$end >= e$start)
    }, logical(1)))
  }, logical(1))
  r <- rle(cassette); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  hit <- which(r$values & r$lengths == 3)
  if (!length(hit) || starts[hit[1]] == 1 || ends[hit[1]] == nrow(full))
    stop("Could not find a run of three cassette exons in ", gene,
         "; supply the exon coordinates with `exons =`.")
  i <- starts[hit[1]]
  data.frame(role = c("up", "A", "B", "C", "down"), chr = full$chr[1],
             start = full$start[(i - 1):(i + 3)], end = full$end[(i - 1):(i + 3)],
             strand = full$strand[1], stringsAsFactors = FALSE)
}

#' Read a STARsolo splice-junction count matrix
#'
#' Reads the \code{Solo.out/SJ/raw} (or \code{filtered}) folder written by STARsolo with
#' \code{--soloFeatures SJ}: \code{matrix.mtx}, \code{features.tsv} and \code{barcodes.tsv}.
#' The first three columns of \code{features.tsv} are taken as chromosome, first and last
#' intronic base. Any other junction x cell count matrix works with
#' \code{\link{fg_ptprc_isoforms}} if its row names are \code{"chr:start-end"}.
#'
#' @param dir The folder holding the three files (gzipped or not).
#' @return A junction x cell \code{dgCMatrix} with row names \code{"chr:start-end"}.
#' @export
fg_read_starsolo_sj <- function(dir) {
  f <- function(n) { p <- file.path(dir, n); if (file.exists(p)) p else paste0(p, ".gz") }
  m <- methods::as(Matrix::readMM(f("matrix.mtx")), "CsparseMatrix")
  ft <- utils::read.delim(f("features.tsv"), header = FALSE, stringsAsFactors = FALSE)
  bc <- utils::read.delim(f("barcodes.tsv"), header = FALSE, stringsAsFactors = FALSE)[[1]]
  dimnames(m) <- list(paste0(ft[[1]], ":", ft[[2]], "-", ft[[3]]), bc)
  m
}

.fg_parse_junction <- function(ids) {
  m <- regmatches(ids, regexec("^(.+?)[:_](\\d+)[-_:](\\d+)", ids))
  ok <- lengths(m) == 4
  out <- data.frame(chr = NA_character_, start = NA_integer_, end = NA_integer_)[rep(1, length(ids)), ]
  out$chr[ok] <- sub("^chr", "", vapply(m[ok], `[`, "", 2), ignore.case = TRUE)
  out$start[ok] <- as.integer(vapply(m[ok], `[`, "", 3))
  out$end[ok] <- as.integer(vapply(m[ok], `[`, "", 4))
  out
}

#' Count PTPRC (CD45) isoform junctions per cell
#'
#' Picks the ten informative PTPRC junctions out of a junction x cell count matrix and sums
#' their reads per cell. Junction names may use "chr1:100-200", "1:100-200" or "chr1_100_200";
#' \code{tolerance} allows for 0- vs 1-based intron coordinates.
#'
#' Coverage matters: with 10x 3' chemistry PTPRC exons 3-7 lie far from the captured 3' end
#' and are rarely sequenced; 5' chemistry, full-length (Smart-seq) and long-read data cover
#' them much better. Check \code{summary(colSums(iso$counts))}.
#'
#' @param junctions Junction x cell count matrix (e.g. \code{\link{fg_read_starsolo_sj}}).
#' @param exons Output of \code{\link{fg_ptprc_exons}}.
#' @param tolerance Allowed difference (bp) in each junction coordinate.
#' @return An object of class \code{fg_isoform}: \code{counts} (10 junction types x cells),
#'   \code{exons}, \code{junctions} and the number of matrix rows matched to each type.
#' @examples
#' sim <- fg_simulate(n_per_type = 10, context = "blood")
#' js <- fg_simulate_ptprc_junctions(sim$truth)
#' iso <- fg_ptprc_isoforms(js$junctions, js$exons)
#' iso
#' @export
fg_ptprc_isoforms <- function(junctions, exons, tolerance = 1) {
  jt <- attr(exons, "junctions") %||% .fg_iso_junctions(exons)
  junctions <- methods::as(junctions, "CsparseMatrix")
  pj <- .fg_parse_junction(rownames(junctions))
  tchr <- sub("^chr", "", jt$chr, ignore.case = TRUE)
  rows <- lapply(seq_len(nrow(jt)), function(i)
    which(!is.na(pj$chr) & pj$chr == tchr[i] & abs(pj$start - jt$start[i]) <= tolerance &
          abs(pj$end - jt$end[i]) <= tolerance))
  cnt <- do.call(rbind, lapply(rows, function(r)
    if (length(r)) Matrix::colSums(junctions[r, , drop = FALSE]) else numeric(ncol(junctions))))
  dimnames(cnt) <- list(jt$type, colnames(junctions))
  matched <- stats::setNames(lengths(rows), jt$type)
  if (all(matched == 0)) warning("No PTPRC junction matched. Check chromosome names, build and coordinates.")
  structure(list(counts = cnt, exons = exons, junctions = jt, matched = matched),
            class = "fg_isoform")
}

#' @export
print.fg_isoform <- function(x, ...) {
  tot <- colSums(x$counts)
  cat("PTPRC isoform junctions:", ncol(x$counts), "cells;", sum(x$matched > 0),
      "of 10 junction types found\n")
  cat("Reads per cell: median", stats::median(tot), "| cells with >= 1 read:",
      sum(tot > 0), sprintf("(%.0f%%)\n", 100 * mean(tot > 0)))
  print(rowSums(x$counts))
  invisible(x)
}

# PSI / RO fraction from junction counts (rows = .fg_iso_types, columns = units)
.fg_iso_metrics <- function(J) {
  J <- as.matrix(J); g <- function(k) J[k, ]
  incA <- g("up-A") + g("A-B") + g("A-C") + g("A-down"); excA <- g("up-B") + g("up-C") + g("up-down")
  incB <- g("up-B") + g("A-B") + g("B-C") + g("B-down"); excB <- g("up-C") + g("up-down") + g("A-C") + g("A-down")
  incC <- g("up-C") + g("A-C") + g("B-C") + g("C-down"); excC <- g("up-down") + g("A-down") + g("B-down")
  fromUp <- g("up-A") + g("up-B") + g("up-C") + g("up-down")
  toDown <- g("A-down") + g("B-down") + g("C-down") + g("up-down")
  psi <- function(i, e) ifelse(i + e > 0, (i / 2) / (i / 2 + e), NA)
  val <- rbind(CD45RA = psi(incA, excA), CD45RB = psi(incB, excB), CD45RC = psi(incC, excC),
               CD45RO = ifelse(fromUp + toDown > 0, 2 * g("up-down") / (fromUp + toDown), NA))
  reads <- rbind(CD45RA = incA + excA, CD45RB = incB + excB, CD45RC = incC + excC,
                 CD45RO = fromUp + toDown)
  colnames(val) <- colnames(reads) <- colnames(J)
  list(value = val, reads = reads)
}

#' Use CD45 isoform junction reads to refine cell-type calls and flag conflicts
#'
#' Turns PTPRC junction reads into CD45RA, RB, RC and RO calls and uses them for the gate
#' table's isoform markers (CD45RA, CD45RO), which RNA expression alone can't read. Junction
#' reads are sparse, so they are pooled over each cell's kNN neighbours (the graph used for
#' gating) or over its cluster before the fractions are computed. A marker counts as
#' measured only where the pooled reads reach \code{min_reads}; elsewhere it is left out of
#' the score, exactly like an undetected gene.
#'
#' Calls: positive when PSI (or the RO fraction) >= \code{pos}, bright when >= \code{bright}.
#' Cells are re-gated with these markers included, and:
#' \itemize{
#'   \item \code{fg_cell_type_rna} keeps the RNA-only call; \code{fg_iso_changed} marks cells
#'     whose call changed;
#'   \item \code{fg_iso_CD45RA}, \code{_RB}, \code{_RC}, \code{_RO} and \code{fg_iso_reads} give
#'     the pooled fractions and reads;
#'   \item "isoform conflict" is added to \code{fg_qc_flag} (and \code{fg_qc_isoform_conflict}
#'     set) when the final call still contradicts measured isoforms: an expected "+" marker
#'     at <= \code{neg}, or an expected "-" marker at >= \code{pos};
#'   \item "isoform-adjusted" is added when the isoform evidence changed the call.
#' }
#' Run \code{\link{fg_cluster_annotate}} afterwards (or pass \code{isoform} and
#' \code{clusters} to \code{\link{fg_gate}}) and the cluster calls use cluster-pooled isoform
#' fractions too, reported in \code{res$clusters}.
#'
#' @param res An \code{fg_result}.
#' @param iso An \code{fg_isoform} from \code{\link{fg_ptprc_isoforms}}.
#' @param pool "knn" (default), "cluster" or "none".
#' @param clusters Cluster labels, needed for \code{pool = "cluster"}.
#' @param self_weight With \code{pool = "knn"}, extra weight on the cell's own reads
#'   (default: k - 1, so own reads count as much as all neighbours together). Neighbours
#'   are found from RNA, which may not separate naive from memory cells; weighting the
#'   cell's own junctions keeps their isoform signal from being averaged away.
#' @param min_reads Pooled junction reads needed for a marker to count as measured.
#' @param pos,bright,neg Cut-offs on PSI / RO fraction (0-1).
#' @param verbose Print a summary.
#' @return \code{res} with updated calls, scores and QC columns, and \code{res$isoform}.
#' @examples
#' sim <- fg_simulate(n_per_type = 30, context = "blood", seed = 2)
#' res <- fg_gate(sim$counts, context = "blood", verbose = FALSE)
#' js  <- fg_simulate_ptprc_junctions(sim$truth, seed = 2)
#' res2 <- fg_isoform_refine(res, fg_ptprc_isoforms(js$junctions, js$exons))
#' t_naive_mem <- grepl("Naive CD4|memory CD4", sim$truth)
#' mean(res$calls$fg_cell_type[t_naive_mem] == sim$truth[t_naive_mem])   # RNA only
#' mean(res2$calls$fg_cell_type[t_naive_mem] == sim$truth[t_naive_mem])  # with isoforms
#' @export
fg_isoform_refine <- function(res, iso, pool = c("knn", "cluster", "none"), clusters = NULL,
                              self_weight = NULL, min_reads = 5, pos = 0.4, bright = 0.7, neg = 0.2,
                              verbose = TRUE) {
  pool <- match.arg(pool)
  if (!inherits(iso, "fg_isoform")) stop("`iso` must come from fg_ptprc_isoforms().")
  cl <- res$calls; cells <- cl$cell; n <- length(cells)
  J <- matrix(0, length(.fg_iso_types), n, dimnames = list(.fg_iso_types, cells))
  hit <- match(cells, colnames(iso$counts))
  if (all(is.na(hit))) stop("No cell names shared between `res` and `iso`.")
  J[, !is.na(hit)] <- as.matrix(iso$counts[.fg_iso_types, hit[!is.na(hit)], drop = FALSE])

  Jp <- switch(pool,
    none = J,
    knn = { nn <- res$knn %||% matrix(seq_len(n), n, 1)
            sw <- self_weight %||% (ncol(nn) - 1)
            W <- Matrix::sparseMatrix(i = rep(seq_len(n), ncol(nn)), j = as.vector(nn), x = 1,
                                      dims = c(n, n))
            W <- W + Matrix::Diagonal(n, sw)        # a cell's own reads weigh extra
            as.matrix(J %*% Matrix::t(W)) },
    cluster = { if (is.null(clusters)) clusters <- cl$fg_cluster
                if (is.null(clusters)) stop("pool = 'cluster' needs `clusters`.")
                f <- factor(clusters); M <- Matrix::sparseMatrix(i = seq_len(n), j = as.integer(f), x = 1)
                S <- J %*% M; as.matrix(S[, as.integer(f), drop = FALSE]) })
  dimnames(Jp) <- dimnames(J)
  met <- .fg_iso_metrics(Jp)
  meas <- met$reads >= min_reads
  isoP <- meas & !is.na(met$value) & met$value >= pos
  isoB <- meas & !is.na(met$value) & met$value >= bright
  rownames(isoP) <- rownames(isoB) <- rownames(meas) <- paste0("iso:", rownames(met$value))

  # gates: isoform markers become measurable
  g <- .fg_complete_iso_gates(res$gates)
  is_iso <- g$marker_kind == "Isoform" & g$marker %in% rownames(met$value)
  g$genes[is_iso] <- paste0("iso:", g$marker[is_iso])
  r <- .fg_rule(g$expression[is_iso], rep("Surface", sum(is_iso)))
  g$rule[is_iso] <- r$rule; g$weight[is_iso] <- r$weight

  I <- res$intensity; cut <- res$cuts; p <- res$params
  Pos <- rbind(I >= cut, isoP); Bri <- rbind(I >= pmax(p$bright_cut, cut), isoB)
  NegL <- rbind(I >= pmax(p$lineage_neg_cut, cut), isoB)
  A <- .fg_assign(Pos, Bri, NegL, rownames(Pos), g, res$lineage_gates, p$level1, p$min_score,
                  p$min_coverage, p$fail_penalty, p$ambiguity_margin, Meas = meas, cd45 = p$cd45 %||% "PTPRC")

  old <- cl$fg_cell_type
  for (nm in c("fg_level1", "fg_lineage", "fg_cell_type", "fg_score", "fg_second",
               "fg_second_score", "fg_margin", "fg_ambiguous", "fg_path"))
    cl[[nm]] <- A$calls[[nm]]
  cl$fg_cell_type_rna <- old
  cl$fg_iso_changed <- cl$fg_cell_type != old
  for (k in rownames(met$value)) cl[[paste0("fg_iso_", k)]] <- round(met$value[k, ], 3)
  cl$fg_iso_reads <- met$reads["CD45RA", ]

  # conflicts between the final call and measured isoforms
  conflict <- rep(FALSE, n)
  gi <- g[is_iso & g$weight > 0, ]
  for (i in seq_len(nrow(gi))) {
    k <- which(cl$fg_cell_type == gi$cell_type[i]); if (!length(k)) next
    row <- sub("^iso:", "", gi$genes[i]); v <- met$value[row, k]; ms <- meas[paste0("iso:", row), k]
    bad <- switch(gi$rule[i], pos = , bright = v <= neg, neg = v >= pos, notbright = v >= bright,
                  rep(FALSE, length(k)))
    conflict[k] <- conflict[k] | (ms & !is.na(bad) & bad)
  }
  res$calls <- cl; res$scores <- A$SC; res$evidence <- A$EV; res$lineage_pass <- A$LG
  res$gates <- g
  res$isoform <- list(counts = J, pooled = Jp, value = met$value, reads = met$reads,
                      measured = meas, exons = iso$exons,
                      params = list(pool = pool, min_reads = min_reads, pos = pos,
                                    bright = bright, neg = neg))
  res <- fg_qc(res, compat = res$params$compat %||% fg_lineage_compat())
  cl <- res$calls
  add <- function(flag, txt) ifelse(flag, ifelse(cl$fg_qc_flag == "OK", txt,
                                                 paste0(cl$fg_qc_flag, "; ", txt)), cl$fg_qc_flag)
  cl$fg_qc_flag <- add(cl$fg_iso_changed, "isoform-adjusted")
  cl$fg_qc_flag <- add(conflict, "isoform conflict")
  cl$fg_qc_isoform_conflict <- conflict
  res$calls <- cl
  if (verbose)
    message(sprintf("Isoform evidence measured in %d/%d cells (pooled reads >= %d); %d calls changed; %d cells in isoform conflict.",
                    sum(meas["iso:CD45RA", ]), n, min_reads, sum(cl$fg_iso_changed), sum(conflict)))
  res
}

#' Simulate PTPRC junction reads for a set of cell types
#'
#' For demos and tests. Cells whose gates call CD45RA "+" get mostly RA-containing
#' transcripts; cells calling CD45RO "+" (or CD45RA "-") get mostly RO / RB transcripts;
#' non-immune cells get none. Coordinates are a toy locus unless \code{exons} is given.
#'
#' @param truth Cell types (e.g. \code{fg_simulate()$truth}).
#' @param exons Exon table (\code{\link{fg_ptprc_exons}}); default a toy locus.
#' @param gates Gate table.
#' @param molecules Mean PTPRC molecules with junction reads per immune cell.
#' @param capture Probability that each junction of a molecule is read.
#' @param seed Random seed.
#' @return A list with \code{junctions} (junction x cell \code{dgCMatrix}) and \code{exons}.
#' @export
fg_simulate_ptprc_junctions <- function(truth, exons = NULL, gates = fg_load_gates(),
                                        molecules = 2, capture = 0.6, seed = 1) {
  set.seed(seed)
  exons <- exons %||% fg_ptprc_exons(exons = data.frame(
    role = c("up", "A", "B", "C", "down"), chr = "toy",
    start = c(1000L, 2000L, 3000L, 4000L, 5000L), end = c(1100L, 2200L, 3150L, 4140L, 5100L),
    strand = "+"))
  jt <- attr(exons, "junctions")
  iso_j <- list(RO = "up-down", RB = c("up-B", "B-down"), RAB = c("up-A", "A-B", "B-down"),
                RABC = c("up-A", "A-B", "B-C", "C-down"), RBC = c("up-B", "B-C", "C-down"))
  mix <- function(ct) {
    s <- gates[gates$cell_type == ct & gates$marker_kind == "Isoform", ]
    ra <- s$expression[s$marker == "CD45RA"]; ro <- s$expression[s$marker == "CD45RO"]
    ra <- gsub("-", "\u2212", ra, fixed = TRUE)
    if (length(ra) && ra == "+")       c(RO = .08, RB = .17, RAB = .45, RABC = .2, RBC = .1)
    else if (length(ro) && ro == "+" ||
             length(ra) && ra == "\u2212") c(RO = .65, RB = .27, RAB = .04, RABC = .01, RBC = .03)
    else                               c(RO = .35, RB = .35, RAB = .15, RABC = .1, RBC = .05)
  }
  lin <- gates$lineage[match(truth, gates$cell_type)]
  immune <- lin %in% fg_lineage_gates()$lineage[fg_lineage_gates()$level1 == "Immune"]
  M <- matrix(0L, nrow(jt), length(truth), dimnames = list(jt$id, NULL))
  mixes <- lapply(stats::setNames(unique(truth), unique(truth)), mix)
  for (c in which(immune)) {
    nmol <- stats::rpois(1, molecules); if (!nmol) next
    forms <- sample(names(iso_j), nmol, replace = TRUE, prob = mixes[[truth[c]]])
    for (f in forms) for (jn in iso_j[[f]]) if (stats::runif(1) < capture) {
      r <- match(jn, jt$type); M[r, c] <- M[r, c] + 1L }
  }
  colnames(M) <- paste0("sim", seq_along(truth))
  list(junctions = Matrix::Matrix(M, sparse = TRUE), exons = exons)
}

# CD45RA and CD45RO are mutually exclusive readouts of the same exon. In T-cell gates that
# list only one of them, add the implied other (RA "-" -> RO "+", RA "+" -> RO "-", and the
# reverse), so that memory subsets listed only as CD45RA- (Th1, Th2, Th17, cTfh) are not
# out-scored by gates that list both once isoforms are measured. Outside T cells nothing is
# implied (e.g. CD45RA- haematopoietic stem cells are not CD45RO+).
.fg_complete_iso_gates <- function(g) {
  minus <- "\u2212"
  norm <- function(e) gsub("-", minus, trimws(e), fixed = TRUE)
  add <- list()
  for (ct in unique(g$cell_type[g$lineage == "T cell"])) {
    s <- g[g$cell_type == ct, ]
    ra <- norm(s$expression[s$marker == "CD45RA"]); ro <- norm(s$expression[s$marker == "CD45RO"])
    new <- NULL
    if (length(ra) && !length(ro) && ra %in% c("+", minus)) new <- c("CD45RO", if (ra == "+") minus else "+")
    if (length(ro) && !length(ra) && ro %in% c("+", minus)) new <- c("CD45RA", if (ro == "+") minus else "+")
    if (!is.null(new)) {
      r <- s[s$marker %in% c("CD45RA", "CD45RO"), ][1, ]
      r$marker <- new[1]; r$expression <- new[2]   # keeps the row's CD45 gene (PTPRC / Ptprc)
      if ("key_paper_doi" %in% names(r)) r$key_paper_doi <- NA
      add[[length(add) + 1]] <- r
    }
  }
  if (length(add)) g <- rbind(g, do.call(rbind, add))
  g[order(match(g$cell_type, unique(g$cell_type))), ]
}
