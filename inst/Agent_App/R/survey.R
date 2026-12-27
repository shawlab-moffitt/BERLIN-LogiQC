# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Survey first, evaluate afterwards.
# Phase 1 (no model): run every applicable method, in stage order, through the same dispatcher and audit
# log as the agent. Approval-only tools are never called; the survey stops at the QC approval.
# Phase 2 (model, optional): one evaluation request that reads all results at once, limited to
# read-only tools plus proposing identities, so it cannot re-run the methods.

survey_ready_species <- function(s) tryCatch(ann_species(s) %in% c("human", "mouse"), error = function(e) FALSE)
survey_annotation_ready <- function(s) tryCatch({ann_need(s); TRUE}, error = function(e) FALSE)

# Each step: tool, args (function of state), and when (function returning "" to run, or the reason to skip).
survey_plan <- function() list(
  list(phase = "qc", tool = "run_playbook_audit", args = function(s) list(), when = function(s) ""),
  list(phase = "qc", tool = "qc_diagnose", args = function(s) list(), when = function(s) if (s$stage != "loaded") "QC already applied" else if (!is.null(s$qc_diagnostics)) "already run" else ""),
  list(phase = "qc", tool = "score_doublets", args = function(s) list(expected_rate = s$qc_config$doublet_rate),
       when = function(s) if (!is.null(s$qc_doublets)) "already run" else if (!isTRUE(s$qc_config$doublet_rate > 0)) "needs the expected doublet fraction for your capture protocol (QC settings), or use Autopilot"
         else if (!identical(s$qc_config$data_kind, "called_cells")) "needs the input marked as called cells (QC settings)" else ""),
  list(phase = "qc", tool = "compare_qc_candidates", args = function(s) list(), when = function(s) if (s$stage != "loaded") "QC already applied" else ""),
  list(phase = "qc", tool = "preview_qc_adaptive", args = function(s) list(), when = function(s) if (s$stage != "loaded") "QC already applied" else ""),
  list(phase = "clustering", tool = "normalize", args = function(s) s$pending_norm_settings %||% list(), when = function(s) if (s$stage == "loaded") "waiting for your QC approval" else if (s$stage != "filtered") "already done" else ""),
  list(phase = "clustering", tool = "pca", args = function(s) s$pending_pca_settings %||% list(), when = function(s) if (stage_rank(s$stage) < stage_rank("normalized")) "needs normalization" else if (s$stage != "normalized") "already done" else ""),
  list(phase = "clustering", tool = "cluster_umap", args = function(s) s$pending_cluster_settings %||% list(), when = function(s) if (stage_rank(s$stage) < stage_rank("embedded")) "needs PCA" else if (s$stage != "embedded") "already done" else ""),
  list(phase = "clustering", tool = "run_cluster_level_markers", args = function(s) list(resolution = "all", top_n = 5),
       when = function(s) if (!at_least(s, "clustered")) "needs clustering" else if (is.null(s$clustering)) "no clustering levels (recluster)" else if (length(s$clustering$markers) >= length(s$clustering$levels)) "already run" else ""),
  list(phase = "clustering", tool = "find_markers", args = function(s) list(), when = function(s) if (!at_least(s, "clustered")) "needs clustering" else if (!is.null(s$markers)) "already run" else ""),
  list(phase = "clustering", tool = "run_marker_dotplot", args = function(s) list(top_n = 3),
       when = function(s) if (!at_least(s, "clustered")) "needs clustering" else if (is.null(s$markers)) "needs markers" else if (identical(s$berlin$dotplot$source, "Top 3 upregulated markers per cluster")) "already drawn" else ""),
  list(phase = "clustering", tool = "review_cluster_qc", args = function(s) list(), when = function(s) if (!at_least(s, "clustered")) "needs clustering" else ""),
  list(phase = "annotation", tool = "run_scflowgate", args = function(s) list(context = "auto", restrict_to_sort = "no", k = 10),
       when = function(s) if (!at_least(s, "clustered")) "needs clustering" else if (!survey_annotation_ready(s) || !survey_ready_species(s)) "needs confirmed human or mouse species" else ""),
  list(phase = "annotation", tool = "load_scgate_database", args = function(s) list(),
       when = function(s) if (!at_least(s, "clustered")) "needs clustering" else if (!survey_annotation_ready(s) || !survey_ready_species(s)) "needs confirmed human or mouse species" else
         if (!requireNamespace("scGate", quietly = TRUE)) "scGate not installed" else if (!ref_gate_db_cached() && !isTRUE(s$reference$allow_download)) "official models not downloaded yet (authorize downloads in Reference)" else
         if (identical(s$reference$gate_db_species, ann_species(s))) "already loaded" else ""),
  list(phase = "annotation", tool = "run_scgate_database_collection", args = function(s) list(collection = ref_gate_recommended(ann_species(s))),
       when = function(s) if (!at_least(s, "clustered")) "needs clustering" else if (!survey_annotation_ready(s) || !survey_ready_species(s) || !identical(s$reference$gate_db_species, ann_species(s))) "official scGate models not loaded" else ""),
  list(phase = "annotation", tool = "run_singler", args = function(s) list(reference_id = ref_default_singler(s), level = "main", scope = if (ncol(s$object) > 150000) "cluster" else "cell"),
       when = function(s) if (!at_least(s, "clustered")) "needs clustering" else if (!survey_annotation_ready(s) || !survey_ready_species(s)) "needs confirmed human or mouse species" else
         if (!requireNamespace("SingleR", quietly = TRUE) || !requireNamespace("celldex", quietly = TRUE)) "SingleR/celldex not installed" else
         if (is.na(ref_default_singler(s))) "no reference downloaded yet (run predownload_references.R)" else ""),
  list(phase = "annotation", tool = "rank_cell_identities", args = function(s) list(), when = function(s) if (!at_least(s, "clustered")) "needs clustering" else if (!survey_annotation_ready(s)) "confirm the annotation context (species, specimen, sorting) first" else ""),
  list(phase = "annotation", tool = "score_functional_programs", args = function(s) list(groups = "default", custom = "none"),
       when = function(s) if (!at_least(s, "clustered")) "needs clustering" else if (!is.null(s$programs)) "already run" else ""),
  list(phase = "annotation", tool = "score_tam_subtypes", args = function(s) list(clusters = "auto"),
       when = function(s) if (!at_least(s, "clustered")) "needs clustering" else if (!is.null(s$tam)) "already run" else
         {z <- tryCatch(tam_auto_clusters(s), error = function(e) list(clusters = character(), reason = "check failed")); if (length(z$clusters)) "" else paste0("no macrophage-like clusters (", z$reason, ")")}),
  list(phase = "annotation", tool = "compare_annotation_methods", args = function(s) list(cluster = "all"), when = function(s) if (!at_least(s, "clustered")) "needs clustering" else if (!length(s$reference$runs)) "no annotation methods ran" else ""),
  list(phase = "annotation", tool = "harmonize_annotation", args = function(s) list(stage = "yes"),
       when = function(s) if (!at_least(s, "clustered")) "needs clustering" else if (is.null(s$cell_annotation$ranking) && !length(s$reference$runs)) "no annotation methods ran" else ""),
  list(phase = "annotation", tool = "harmonize_all_levels", args = function(s) list(levels = "others", mode = "full"),
       when = function(s) if (!at_least(s, "clustered")) "needs clustering" else if (!cl_levels_available(s) || length(s$clustering$levels) < 2) "only one resolution kept"
         else if (!isTRUE(s$cell_annotation$context$confirmed)) "annotation context not confirmed" else if (length(s$cell_annotation$harmonized_levels) >= length(s$clustering$levels)) "already run" else ""),
  list(phase = "annotation", tool = "run_composition", args = function(s) list(group_by = "cluster", bars_by = "replicate"),
       when = function(s) if (!at_least(s, "clustered")) "needs clustering" else if (is.null(s$condition$design)) "no comparison design confirmed (Condition comparison tab)" else ""),
  list(phase = "annotation", tool = "run_condition_de", args = function(s) list(group_by = "cluster", method = if (isTRUE(cmp_design_check(s)$pseudobulk_possible)) "pseudobulk" else "wilcox"),
       when = function(s) if (!at_least(s, "clustered")) "needs clustering" else if (is.null(s$condition$design)) "no comparison design confirmed (Condition comparison tab)" else ""),
  list(phase = "final", tool = "run_playbook_audit", args = function(s) list(), when = function(s) ""))

stage_rank <- function(x) match(x, c("empty", "loaded", "filtered", "normalized", "embedded", "clustered"))

# run_step(state, tool, args) must return list(state=, result=) like dispatch(); on_step(record, state) is called after each step.
# after_phase(state, phase, steps) is called when a phase (qc, clustering, annotation) ends with at least one step run;
# it returns list(state=, stop=TRUE/FALSE, note=) so a step-by-step evaluation can halt the survey.
survey_phase_names <- c(qc = "QC", clustering = "Clustering", annotation = "Annotation", final = "Final audit")
run_survey <- function(s, run_step = function(s, n, a) dispatch(s, n, a, "survey"), on_step = function(rec, s) NULL,
                       after_phase = NULL, mode = if (is.null(after_phase)) "after" else "each") {
  need(s, "loaded")
  steps <- list(); t_start <- Sys.time(); rev0 <- s$revision; evals <- list(); halted <- ""
  add <- function(phase, tool, status, note, secs = NA_real_) {
    rec <- data.frame(step = length(steps) + 1L, phase = phase, tool = tool, status = status, seconds = round(secs, 1), note = note, stringsAsFactors = FALSE)
    steps[[length(steps) + 1L]] <<- rec; on_step(rec, s)
    if (status != "done" && exists("live_log", mode = "function")) live_log("survey_step", tool = tool, status = status, note = note)
    rec
  }
  plan <- survey_plan(); phases <- vapply(plan, function(p) p$phase, "")
  for (i in seq_along(plan)) {
    p <- plan[[i]]
    if (nzchar(halted)) {add(p$phase, p$tool, "skipped", "survey stopped by the step evaluation"); next}
    if (!isTRUE(registry[[p$tool]]$agent_allowed)) add(p$phase, p$tool, "skipped", "requires a human decision")
    else {
      why <- tryCatch(p$when(s), error = function(e) conditionMessage(e))
      if (nzchar(why)) add(p$phase, p$tool, "skipped", why)
      else {
        t0 <- Sys.time()
        z <- tryCatch(run_step(s, p$tool, p$args(s)), error = function(e) list(state = s, result = list(ok = FALSE), local_error = conditionMessage(e)))
        secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        if (isTRUE(z$result$ok)) {s <- z$state; add(p$phase, p$tool, "done", "", secs)}
        else add(p$phase, p$tool, "failed", substr(gsub("\\s+", " ", z$local_error %||% z$result$error %||% "failed"), 1, 200), secs)
      }
    }
    last_of_phase <- i == length(plan) || phases[i + 1] != p$phase
    if (last_of_phase && !is.null(after_phase) && p$phase != "final") {
      tab <- do.call(rbind, steps); tab <- tab[tab$phase == p$phase, , drop = FALSE]
      if (any(tab$status == "done")) {
        r <- after_phase(s, p$phase, tab); if (!is.null(r$state)) s <- r$state
        evals[[length(evals) + 1L]] <- list(phase = p$phase, verdict = if (isTRUE(r$stop)) "STOP" else "CONTINUE", note = substr(r$note %||% "", 1, 600))
        if (isTRUE(r$stop)) halted <- paste0("The step evaluation stopped the survey after the ", survey_phase_names[[p$phase]], " phase: ", substr(r$note %||% "", 1, 300))
      }
    }
  }
  tab <- do.call(rbind, steps)
  stop_reason <- if (nzchar(halted)) halted
                 else if (s$stage == "loaded") "Stopped before filtering: review the QC previews and approve one in the QC tab, then run the survey again for clustering and annotation."
                 else if (any(tab$tool == "rank_cell_identities" & grepl("annotation context", tab$note))) "Confirm the annotation context (species, specimen, sorting), then run the survey again for annotation."
                 else ""
  s$survey <- list(mode = mode, time = format(Sys.time(), "%Y-%m-%d %H:%M"), seconds = round(as.numeric(difftime(Sys.time(), t_start, units = "secs"))),
                   revision_start = rev0, revision = s$revision, stage = s$stage, steps = tab, evaluations = evals, stop_reason = stop_reason)
  s
}

# Step-by-step mode: a short, read-only evaluation of one phase. The first line must be [CONTINUE] or [STOP].
survey_phase_prompt <- function(s, phase, tab) {
  done <- unique(tab$tool[tab$status == "done"])
  focus <- switch(phase,
    qc = "data quality: low complexity or depth, high mitochondrial or ambient RNA, failed or outlier captures, doublet risk, and whether the QC previews would remove too much or too little",
    clustering = "whether clusters are driven by QC metrics, depth or a single capture rather than biology, and which resolution is stable",
    annotation = "agreement between annotation methods per cluster, REVIEW or mixed-lineage clusters, possible doublets, and identities outside a declared sort")
  paste0("STEP EVALUATION, ", survey_phase_names[[phase]], " phase. The local survey has just run: ", paste(done, collapse = ", "),
    ". Evaluate only these results, focusing on ", focus, ".
",
    "Your first line must be exactly [CONTINUE] or [STOP]. Use [STOP] only when a problem would make the next steps misleading (for example a failed capture, ",
    "most cells low quality, or clusters that are mostly technical), and say what to fix first. Then give at most 8 short bullets with the measured values. ",
    "Do not re-run methods or apply anything; use read-only inspection tools only if a needed detail is missing.")
}
survey_phase_tools <- function() Filter(function(n) isTRUE(registry[[n]]$agent_allowed) && isFALSE(registry[[n]]$mutates), ls(registry))
survey_verdict_stop <- function(answer) grepl("^\\s*\\[STOP\\]", as.character(answer))

# Aggregate record for the model (tool names, status and reasons only).
survey_context <- function(s) {
  v <- s$survey; if (is.null(v)) return(NULL)
  list(mode = v$mode, time = v$time, stage_after = v$stage, current = identical(v$revision, s$revision), stop_reason = v$stop_reason,
       steps = v$steps[, c("phase", "tool", "status", "note")],
       step_evaluations = lapply(v$evaluations, function(e) e[c("phase", "verdict")]))
}

survey_eval_prompt <- function(s, consolidation = "single") {
  v <- s$survey; done <- v$steps$tool[v$steps$status == "done"]
  paste0("EVALUATION PASS. A local survey (no model) has just run these methods: ", paste(unique(done), collapse = ", "),
    ". Their results are in the aggregate context; the survey record says what was skipped and why. Evaluate everything together in one answer:\n",
    "1) QC: if QC is not yet applied, compare the candidate plans and previews and recommend one with reasons (approval stays with me).\n",
    "2) Clustering: call compare_cluster_levels once and say which kept resolution best fits the biology (over-split or under-split clusters, using the markers per level), and why. Changing the active level stays with me.\n",
    if (identical(consolidation, "debate")) "3) Identity: a three-agent debate has already proposed an identity for every cluster. Call get_annotation_debate once and get_harmonized_annotation once; comment on split or low-agreement clusters and on any disagreement with the method consensus. Do not propose identities again.\n" else
    "3) Identity: a harmonized annotation (identity from the consensus of methods and the declared sort, state from the enriched functional program, reviewed by a model when available) is already staged for every cluster. Call get_harmonized_annotation once; comment on low-confidence or flagged clusters and on any label the markers do not support. Do not propose identities again.\n",
    "End with a final annotation table: cluster, proposed identity, agreement, key markers, caveats. The labels stay proposals until I approve them.\n",
    "4) What is still missing or worth checking next.\n",
    "Do not re-run analysis methods. Start from compare_annotation_methods with cluster all; inspect individual clusters only where methods disagree, and request several inspections in the same round rather than one per round.",
    if (nzchar(v$stop_reason)) paste0("\nNote: ", v$stop_reason) else "")
}
survey_eval_tools <- function() c(Filter(function(n) isTRUE(registry[[n]]$agent_allowed) && isFALSE(registry[[n]]$mutates), ls(registry)),
                                  "propose_cell_identity", "record_playbook_decision")
