# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Autopilot: run the whole analysis without stopping. The researcher opts in by choosing Autopilot, which is
# their approval for the default decisions below; every decision is recorded (audit origin "autopilot") and
# listed afterwards so it can be reviewed or undone. Identity labels are still only proposed, never applied.

autopilot_infer_species <- function(s) {
  g <- rownames(if (!is.null(s$object)) s$object else s$raw); g <- g[grepl("^[A-Za-z]", g) & !grepl("^(MT-|mt-)", g)]
  if (!length(g)) return("other")
  title <- mean(grepl("^[A-Z][a-z0-9]", g)); upper <- mean(g == toupper(g))
  if (title > .6) "mouse" else if (upper > .6) "human" else "other"
}

# The k-th ranked QC candidate (excluding flag-only) from a fresh comparison, as the current preview.
autopilot_candidate <- function(st, k, try_step) {
  st2 <- try_step(st, "compare_qc_candidates", list()); if (is.null(st2)) return(NULL)
  rk <- st2$playbook$comparison$ranking; ids <- as.character(rk$candidate[order(rk$rank)]); ids <- ids[ids != "flag_only"]
  if (length(ids) < k) return(NULL)
  try_step(st2, "preview_ranked_candidate", list(candidate = ids[k]))
}
# One decision to unblock the analysis. Returns list(state, decision) on success, list(failed = reasons) when every
# attempt failed (so the reason reaches the report and the log), or NULL when nothing needs deciding.
autopilot_decide <- function(s, run_step) {
  lg <- function(...) if (exists("live_log", mode = "function")) live_log(...)
  if (s$stage == "loaded") {
    reasons <- character()
    try_step <- function(st, tool, args) {z <- tryCatch(run_step(st, tool, args), error = function(e) list(result = list(ok = FALSE), local_error = conditionMessage(e)))
      if (!isTRUE(z$result$ok)) {why <- z$local_error %||% z$result$error %||% "failed"; reasons <<- c(reasons, paste0(tool, ": ", why)); lg("autopilot_attempt", tool = tool, ok = FALSE, error = why); NULL} else z$state}
    if (is.null(s$qc_diagnostics)) {ns <- try_step(s, "qc_diagnose", list()); if (!is.null(ns)) s <- ns}
    # Plans to try in order: the current preview, the adaptive plan, the default fixed-threshold plan, the top-ranked candidate.
    plans <- list(list(label = "current preview", make = function(st) if (!is.null(st$qc_preview)) st else NULL),
                  list(label = "adaptive (MAD)", make = function(st) try_step(st, "preview_qc_adaptive", list())),
                  list(label = "ranked candidate 1", make = function(st) autopilot_candidate(st, 1, try_step)),
                  list(label = "ranked candidate 2", make = function(st) autopilot_candidate(st, 2, try_step)),
                  list(label = "ranked candidate 3", make = function(st) autopilot_candidate(st, 3, try_step)),
                  list(label = "default fixed-threshold", make = function(st) try_step(st, "preview_qc_global", list())))
    for (pl in plans) {
      st <- tryCatch(pl$make(s), error = function(e) {reasons <<- c(reasons, paste0(pl$label, ": ", conditionMessage(e))); NULL})
      if (is.null(st) || is.null(st$qc_preview)) next
      p <- st$qc_preview
      z <- dispatch(st, "apply_qc_preview", list(preview_id = as.integer(p$id)), "autopilot")
      if (!isTRUE(z$result$ok)) {why <- z$local_error %||% "failed"; reasons <- c(reasons, paste0("apply ", pl$label, " plan: ", why)); lg("autopilot_attempt", plan = pl$label, ok = FALSE, error = why); next}
      pct <- p$summary$retained_pct
      lg("autopilot_decision", step = "QC", plan = pl$label, kept_pct = pct)
      return(list(state = z$state, decision = list(step = "QC", text = sprintf("Applied the %s QC plan (%s): kept %s of %s cells (%s%%).%s",
        p$summary$mode, pl$label, format(p$summary$retained, big.mark = ","), format(p$summary$before, big.mark = ","), pct,
        if (length(reasons)) paste0(" Earlier attempts failed: ", paste(reasons, collapse = "; "), ".") else ""),
        warn = isTRUE(pct < 50) || length(reasons) > 0, undo = "QC tab: restore the earlier QC version, then preview and apply a different plan.")))
    }
    lg("autopilot_failed", step = "QC", reasons = reasons)
    return(list(failed = paste0("Autopilot could not apply any QC plan: ", if (length(reasons)) paste(reasons, collapse = "; ") else "no plan could be created", ".")))
  }
  if (at_least(s, "clustered") && !isTRUE(s$cell_annotation$context$confirmed)) {
    d <- s$context_draft$fields; sp <- d$organism %||% s$cell_annotation$context$organism %||% "auto"
    inferred <- FALSE
    if (!sp %in% c("human", "mouse", "mixed", "synthetic")) {sp <- autopilot_infer_species(s); inferred <- TRUE}
    spec <- d$specimen %||% s$cell_annotation$context$specimen %||% "unknown"; enr <- d$enrichment %||% s$cell_annotation$context$enrichment %||% "unknown"
    err <- NULL
    ns <- tryCatch(ann_configure(s, sp, spec, enr, model = d$model %||% "Autopilot default context; please review",
      expected = paste(d$expected %||% character(), collapse = ","), unexpected = paste(d$unexpected %||% character(), collapse = ",")), error = function(e) {err <<- conditionMessage(e); NULL})
    if (is.null(ns)) {lg("autopilot_failed", step = "annotation context", error = err); return(list(failed = paste("Autopilot could not confirm the annotation context:", err)))}
    ns <- audit_event(ns, "confirm_annotation_context", list(organism = sp, specimen = spec, enrichment = enr), "OK", "autopilot",
                      if (inferred) "Species inferred from gene-symbol case" else "From the methods-text draft or the form")
    lg("autopilot_decision", step = "annotation context", organism = sp, specimen = spec, enrichment = enr, inferred = inferred)
    return(list(state = ns, decision = list(step = "Annotation context", text = sprintf("Confirmed the annotation context: species %s%s, specimen %s, sorting %s.",
      sp, if (inferred) " (inferred from gene symbols)" else "", spec, enr), warn = inferred || spec == "unknown" || enr == "unknown",
      undo = "Annotation tab: correct species, specimen or sorting and save; then run the survey again.")))
  }
  NULL
}

# 10x Genomics guidance: about 0.8% multiplets per 1,000 cells recovered per capture.
autopilot_doublet_rate <- function(s) {
  g <- s$qc_diagnostics$cells$group; n <- if (!is.null(g)) max(table(g)) else ncol(s$raw)
  round(min(.3, max(.005, .008 * n / 1000)), 3)
}
# Before the first survey: QC settings and doublet scoring (decisions the survey would otherwise stop for).
autopilot_prepare <- function(s, run_step) {
  lg <- function(...) if (exists("live_log", mode = "function")) live_log(...)
  dec <- list(); cfg <- s$qc_config %||% list(group_field = "", preparation = "unknown", data_kind = "unknown", doublet_rate = 0)
  if (identical(cfg$data_kind, "unfiltered_droplets")) return(list(state = s, decisions = dec, failed = "The input is marked as raw droplets (unfiltered). Autopilot needs called cells: run cell calling first, or set Input status to Called cells in the QC settings if the matrix is already filtered."))
  if (!identical(cfg$data_kind, "called_cells")) {
    s <- qc_configure(s, cfg$group_field %||% "", cfg$preparation %||% "unknown", "called_cells", cfg$doublet_rate %||% 0)
    dec[[length(dec) + 1L]] <- list(step = "QC settings", text = "Treated the input as called cells (a filtered cell matrix, not raw droplets); the input type was not set.", warn = TRUE,
                                    undo = "QC tab: set Input status, then run the survey again.")
    lg("autopilot_decision", step = "QC settings", data_kind = "called_cells"); cfg <- s$qc_config
  }
  if (is.null(s$qc_diagnostics)) {z <- run_step(s, "qc_diagnose", list()); if (isTRUE(z$result$ok)) s <- z$state}
  if (is.null(s$qc_doublets) && !is.null(s$qc_diagnostics)) {
    rate <- cfg$doublet_rate; estimated <- !isTRUE(rate > 0)
    if (estimated) {rate <- autopilot_doublet_rate(s); s$qc_config$doublet_rate <- rate}   # rate only; keeps the diagnostics
    tried <- character(); ok <- FALSE
    for (tool in c("score_doublets", "score_berlin_doubletfinder")) {
      z <- tryCatch(run_step(s, tool, list(expected_rate = rate)), error = function(e) list(result = list(ok = FALSE), local_error = conditionMessage(e)))
      if (isTRUE(z$result$ok)) {s <- z$state; ok <- TRUE; break}
      tried <- c(tried, paste0(if (tool == "score_doublets") "scDblFinder" else "DoubletFinder", ": ", z$local_error %||% "failed"))
      lg("autopilot_attempt", tool = tool, ok = FALSE, error = z$local_error)
    }
    dec[[length(dec) + 1L]] <- list(step = "Doublets",
      text = if (ok) sprintf("Scored doublets with %s at an expected rate of %s%%%s; scores only, no cells removed.", if (length(tried)) "DoubletFinder" else "scDblFinder", 100 * rate,
                             if (estimated) " (estimated from 10x guidance, about 0.8% per 1,000 cells per capture)" else " (from your QC settings)")
             else paste0("Doublet scoring could not run: ", paste(tried, collapse = "; "), "."),
      warn = estimated || !ok, undo = "QC tab: set the confirmed doublet fraction for your protocol and run doublet scoring.")
    lg("autopilot_decision", step = "Doublets", ok = ok, rate = rate, estimated = estimated)
  }
  list(state = s, decisions = dec)
}

run_autopilot <- function(s, run_step = function(s, n, a) dispatch(s, n, a, "survey"), on_step = function(rec, s) NULL,
                          on_decision = function(d) NULL, max_passes = 4) {
  need(s, "loaded"); decisions <- list(); t0 <- Sys.time(); all_steps <- NULL
  failure <- ""
  pr <- autopilot_prepare(s, run_step); s <- pr$state
  for (d in pr$decisions) {decisions[[length(decisions) + 1L]] <- d; on_decision(d)}
  if (!is.null(pr$failed)) {failure <- pr$failed; on_decision(list(step = "Stopped", text = failure, warn = TRUE)); max_passes <- 0}
  for (pass in seq_len(max_passes)) {
    if (exists("live_log", mode = "function")) live_log("autopilot_pass", pass = pass, stage = s$stage)
    s <- run_survey(s, run_step = run_step, on_step = on_step)
    all_steps <- rbind(all_steps, cbind(pass = pass, s$survey$steps))
    if (!nzchar(s$survey$stop_reason)) break
    d <- autopilot_decide(s, run_step)
    if (is.null(d)) break
    if (!is.null(d$failed)) {failure <- d$failed; on_decision(list(step = "Stopped", text = failure, warn = TRUE)); break}
    s <- d$state; decisions[[length(decisions) + 1L]] <- d$decision; on_decision(d$decision)
  }
  if (nzchar(failure)) s$survey$stop_reason <- failure
  skipped <- unique(s$survey$steps[s$survey$steps$status == "skipped" & !grepl("already|waiting|needs clustering|needs PCA|needs normalization", s$survey$steps$note), c("tool", "note")])
  s$survey$mode <- "autopilot"; s$survey$seconds <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
  s$survey$all_steps <- all_steps
  s$autopilot <- list(time = format(Sys.time(), "%Y-%m-%d %H:%M"), decisions = decisions, skipped = skipped,
                      finished = !nzchar(s$survey$stop_reason), stop_reason = s$survey$stop_reason)
  s
}

autopilot_report <- function(s) {
  a <- s$autopilot; if (is.null(a)) return("")
  dec <- if (length(a$decisions)) paste0("Decisions made for you:\n", paste(vapply(a$decisions, function(d)
    paste0(if (isTRUE(d$warn)) "\u26a0 " else "\u2022 ", d$text, " To change: ", d$undo), ""), collapse = "\n")) else if (isTRUE(a$finished)) "No decisions were needed." else "No decision could be made."
  sk <- if (NROW(a$skipped)) paste0("\nNot run: ", paste(sprintf("%s (%s)", vapply(a$skipped$tool, agent_live_label, ""), a$skipped$note), collapse = "; "), ".") else ""
  paste0("Autopilot ", if (isTRUE(a$finished)) "finished" else paste0("stopped: ", a$stop_reason), " (", s$survey$seconds, " s). ", dec, sk,
         if (!isTRUE(a$finished)) "\nDownload the session log (link above) and send it if you need help." else "",
         "\nIdentity labels are proposed only; approve them on the cards above or in the Annotation tab.")
}

# Where the analysis is and the single next thing to do, for the status line in the agent panel.
workflow_next <- function(s) {
  pend <- length(Filter(function(p) identical(p$status, "pending_context_review"), s$cell_annotation$proposals))
  if (identical(s$stage, "empty")) return(list(where = "No dataset", todo = "Load a dataset (or a demo) in step 1."))
  switch(s$stage,
    loaded = if (is.null(s$qc_diagnostics)) list(where = "Loaded", todo = "Run QC diagnostics (QC tab), or press Survey all methods / Autopilot.")
             else if (is.null(s$qc_preview)) list(where = "Loaded \u00b7 QC diagnosed", todo = "Preview a QC plan (QC tab), or use Autopilot.")
             else list(where = "Loaded \u00b7 QC plan previewed", todo = sprintf("Approve the QC plan (keeps %s%% of cells) in the QC tab, or use Autopilot.", s$qc_preview$summary$retained_pct)),
    filtered = list(where = "QC applied", todo = "Normalize & scale (step 3), or press Survey all methods."),
    normalized = list(where = "Normalized", todo = "Run PCA (Embedding tab), or press Survey all methods."),
    embedded = list(where = "PCA done", todo = "Cluster & UMAP (Embedding tab), or press Survey all methods."),
    clustered = if (is.null(s$markers)) list(where = "Clustered", todo = "Find cluster markers (Markers tab), or press Survey all methods.")
                else if (!isTRUE(s$cell_annotation$context$confirmed)) list(where = "Clustered \u00b7 markers ready", todo = "Confirm the annotation context (Annotation tab: species, specimen, sorting), or use Autopilot.")
                else if (pend) list(where = "Annotated", todo = sprintf("Review %d proposed identit%s on the approval card.", pend, if (pend == 1) "y" else "ies"))
                else list(where = "Annotated", todo = "Explore results, draw the dot heatmap, or export the report."),
    list(where = s$stage, todo = ""))
}
friendly_error <- function(msg, s) {
  if (grepl("^Required workflow stage", msg)) { w <- workflow_next(s); return(paste0("Not yet: this step needs the '", sub("^Required workflow stage: ", "", msg), "' stage. Next step: ", w$todo)) }
  msg
}
