# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# ---- gate assignment on logical gene x unit matrices (units = cells or clusters) ------
.fg_assign <- function(Pos, Bri, NegL, present, g, lg, level1, min_score, min_coverage,
                       fail_penalty, ambiguity_margin, verbose = FALSE, Meas = NULL, cd45 = "PTPRC") {
  # Meas: optional logical rows x units for markers measured only in some units (isoform
  # evidence with too few junction reads is "not measured" and leaves the score unchanged)
  splitg <- function(s) if (is.na(s) || !nzchar(s)) character(0) else strsplit(s, ";")[[1]]
  n <- ncol(Pos); cells <- colnames(Pos)
  any_of <- function(M, gs) { gs <- intersect(gs, present)
    if (!length(gs)) return(NULL); if (length(gs) == 1) M[gs, , drop = TRUE] else colSums(M[gs, , drop = FALSE]) > 0 }

  # level 1
  if (level1 == "cd45" && cd45 %in% present) {
    imm <- Pos[cd45, ]
    L1 <- ifelse(imm, "Immune", "Non-immune")
  } else {
    if (level1 == "cd45") warning(cd45, " not found; skipping the CD45 gate.")
    level1 <- "none"; L1 <- rep(NA_character_, n)
  }

  # level 2: lineage gates (first without the CD45 split)
  LG <- matrix(FALSE, n, nrow(lg), dimnames = list(cells, lg$lineage))
  for (i in seq_len(nrow(lg))) {
    p <- any_of(Pos, splitg(lg$positive_any[i])); if (is.null(p)) next
    ng <- any_of(NegL, splitg(lg$negative_all[i]))
    LG[, i] <- p & (if (is.null(ng)) TRUE else !ng)
  }
  LGraw <- LG
  cd45lo <- rep(FALSE, n)
  if (level1 == "cd45") {
    # back-gating rescue, as on a CD45 vs SSC plot: CD45-dim cells that pass only
    # immune lineage gates stay immune (e.g. plasma cells, basophils, neutrophils);
    # CD45+ calls that pass only non-immune gates (ambient PTPRC) become non-immune
    imm_l <- lg$level1 == "Immune"
    anyImm <- rowSums(LG[, imm_l, drop = FALSE]) > 0
    anyNon <- rowSums(LG[, !imm_l, drop = FALSE]) > 0
    cd45lo <- L1 == "Non-immune" & anyImm & !anyNon
    L1[cd45lo] <- "Immune"
    L1[L1 == "Immune" & anyNon & !anyImm] <- "Non-immune"
    LG <- LG & outer(L1, lg$level1, "==")
  }

  # level 3: cell-type scores
  cts <- unique(g$cell_type)
  SC <- matrix(NA_real_, n, length(cts), dimnames = list(cells, cts))
  EV <- SC                                       # net evidence: passed - 2 x failed weight
  cov <- stats::setNames(numeric(length(cts)), cts)
  for (ct in cts) {
    s <- g[g$cell_type == ct & g$weight > 0, ]
    num <- numeric(n); den <- numeric(n); den_w <- 0; tot <- sum(s$weight)
    for (i in seq_len(nrow(s))) {
      gs <- intersect(splitg(s$genes[i]), present); if (!length(gs)) next
      p <- any_of(Pos, gs); b <- any_of(Bri, gs)
      pass <- switch(s$rule[i], pos = p, neg = !p, notbright = !b,
                     bright = ifelse(b, 1, ifelse(p, 0.5, 0)))
      ms <- if (!is.null(Meas) && any(gs %in% rownames(Meas)))
        colSums(Meas[intersect(gs, rownames(Meas)), , drop = FALSE]) > 0 else rep(TRUE, n)
      num <- num + s$weight[i] * pass * ms; den <- den + s$weight[i] * ms
      den_w <- den_w + s$weight[i]
    }
    cov[ct] <- if (tot > 0) den_w / tot else 0
    if (den_w > 0 && cov[ct] >= min_coverage) {
      sc <- ifelse(den > 0, num / den, NA)
      SC[, ct] <- sc; EV[, ct] <- num - fail_penalty * (den - num) }
  }
  untestable <- names(cov)[cov < min_coverage]
  if (length(untestable)) .fg_msg(verbose, "Not testable (too few marker genes measured): ",
                                  paste(untestable, collapse = "; "))

  # assignment: a cell-type gate only counts inside its lineage gate. Among the gates
  # a cell passes (score >= min_score) the one with most net marker evidence wins, so a
  # fully specified gate (e.g. GMP: CD34+ CD38+ CD123lo CD45RA+) beats a broad parent
  # gate it also satisfies (e.g. MPP: CD34+ CD38-), as in sequential flow gating.
  ct_lin <- g$lineage[match(cts, g$cell_type)]
  SCm <- SC
  for (j in seq_along(cts)) {
    lin_ok <- if (ct_lin[j] %in% colnames(LG)) LG[, ct_lin[j]] else rep(level1 == "none", n)
    SCm[!lin_ok | is.na(SCm[, j]), j] <- -1
  }
  EVm <- EV; EVm[SCm < min_score] <- -Inf; EVm[is.na(EVm)] <- -Inf
  hasc <- rowSums(is.finite(EVm)) > 0
  # rank key: net evidence for passing gates, otherwise the score (offset below them)
  key <- ifelse(is.finite(EVm), EVm + 1e6, SCm)
  b1 <- max.col(key, ties.method = "first")
  best <- SCm[cbind(seq_len(n), b1)]
  key2 <- key; key2[cbind(seq_len(n), b1)] <- -Inf
  b2 <- max.col(key2, ties.method = "first"); second <- SCm[cbind(seq_len(n), b2)]
  ev_gap <- ifelse(hasc & is.finite(EVm[cbind(seq_len(n), b2)]),
                   EVm[cbind(seq_len(n), b1)] - EVm[cbind(seq_len(n), b2)], NA)
  ct_best <- cts[b1]; ct_second <- cts[b2]
  ord <- seq_along(cts)

  # lineage call = lineage of best-scoring gate, or best lineage gate passed
  lin_call <- ifelse(best >= 0, ct_lin[b1], NA)
  nolin <- is.na(lin_call) & rowSums(LG) > 0
  if (any(nolin)) lin_call[nolin] <- colnames(LG)[max.col(LG[nolin, , drop = FALSE], ties.method = "first")]

  assigned <- best >= min_score
  label <- ifelse(assigned, ct_best,
           ifelse(!is.na(lin_call), paste0(lin_call, " (unresolved)"),
           ifelse(!is.na(L1), paste0(L1, " (unresolved)"), "Unresolved")))
  margin <- ifelse(assigned, ev_gap, NA)          # evidence gap to the runner-up gate
  amb <- assigned & !is.na(margin) & margin < ambiguity_margin
  path <- paste(ifelse(is.na(L1), "All cells", ifelse(L1 == "Immune", ifelse(cd45lo, "CD45lo", "CD45+"), "CD45-")),
                ifelse(is.na(lin_call), "", paste0(" > ", lin_call)),
                ifelse(assigned, paste0(" > ", ct_best), ""), sep = "")

  calls <- data.frame(cell = cells, fg_level1 = L1, fg_lineage = lin_call, fg_cell_type = label,
                      fg_score = ifelse(best >= 0, round(best, 3), NA),
                      fg_second = ifelse(second >= 0, ct_second, NA),
                      fg_second_score = ifelse(second >= 0, round(second, 3), NA),
                      fg_margin = round(margin, 3), fg_ambiguous = amb, fg_path = path,
                      stringsAsFactors = FALSE, row.names = cells)
  list(calls = calls, SC = SC, EV = EV, LG = LG, LGraw = LGraw, cov = cov, level1 = level1)
}
