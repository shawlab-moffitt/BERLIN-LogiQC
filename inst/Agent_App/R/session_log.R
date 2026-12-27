# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# A readable session log (Markdown) to send to whoever helps debug the app: what ran, in what order,
# what failed or was skipped and why, which mode and settings were used, and where the analysis stopped.
# It contains no expression values, no cell barcodes and no API key.

sl_trunc <- function(x, n) {x <- gsub("[\r\n\t|]+", " ", as.character(x)); ifelse(nchar(x) > n, paste0(substr(x, 1, n), "\u2026"), x)}
sl_table <- function(df, widths = NULL) {
  if (is.null(df) || !NROW(df)) return("_(none)_\n")
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  for (j in seq_along(df)) df[[j]] <- sl_trunc(ifelse(is.na(df[[j]]), "", df[[j]]), if (!is.null(widths[[names(df)[j]]])) widths[[names(df)[j]]] else 120)
  paste0("| ", paste(names(df), collapse = " | "), " |\n|", paste(rep("---", ncol(df)), collapse = "|"), "|\n",
         paste0("| ", apply(df, 1, paste, collapse = " | "), " |", collapse = "\n"), "\n")
}
sl_git <- function() {
  for (root in c("../..", ".", "..")) {
    h <- file.path(root, ".git", "HEAD"); if (!file.exists(h)) next
    ref <- trimws(readLines(h, warn = FALSE)[1])
    if (startsWith(ref, "ref: ")) {f <- file.path(root, ".git", sub("^ref: ", "", ref)); if (file.exists(f)) return(paste(sub(".*/", "", sub("^ref: ", "", ref)), substr(readLines(f, warn = FALSE)[1], 1, 10)))}
    return(substr(ref, 1, 10))
  }
  "unknown"
}
sl_pkgs <- function() {
  p <- c("shiny", "Seurat", "SeuratObject", "httr2", "scGate", "UCell", "SingleR", "celldex", "Azimuth", "SeuratData", "scDblFinder", "DoubletFinder", "harmony", "glmGamPoi", "presto", "openxlsx", "scFlowGate")
  v <- vapply(p, function(x) if (length(find.package(x, quiet = TRUE))) as.character(utils::packageVersion(x)) else "not installed", "")
  if (identical(v[["scFlowGate"]], "not installed") && exists("sfg_version")) v[["scFlowGate"]] <- sfg_version() %||% "not installed"
  paste(sprintf("%s %s", p, v), collapse = "; ")
}

session_log_text <- function(s, chat = list(), ui = list()) {
  L <- character(); add <- function(...) L <<- c(L, paste0(...))
  add("# BERLIN-LogiQC session log\n")
  add("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), " \u00b7 app ", sl_git(), " \u00b7 ", R.version.string, " \u00b7 ", utils::sessionInfo()$running %||% Sys.info()[["sysname"]], "\n")
  add("Packages: ", sl_pkgs(), "\n")
  add("\n## Settings\n")
  add(sl_table(data.frame(setting = names(ui), value = vapply(ui, function(v) paste(v, collapse = ", "), ""), stringsAsFactors = FALSE)))
  add("\n## Where the analysis is\n")
  w <- workflow_next(s); ctx <- s$cell_annotation$context
  add(sl_table(data.frame(item = c("Stage", "Revision", "Cells", "Genes", "Next step", "QC applied", "QC plan waiting for approval", "Annotation context confirmed",
                                   "Species / specimen / sorting", "Identity proposals waiting", "Clusters"),
    value = c(s$stage, s$revision %||% 0, if (!is.null(s$object)) ncol(s$object) else "", if (!is.null(s$object)) nrow(s$object) else "", w$todo,
              if (!is.null(s$qc)) sprintf("%s: kept %s of %s", s$qc$mode, s$qc$after, s$qc$before) else "no",
              if (!is.null(s$qc_preview)) sprintf("yes (%s plan, keeps %s%%)", s$qc_preview$summary$mode, s$qc_preview$summary$retained_pct) else "no",
              if (isTRUE(ctx$confirmed)) "yes" else "no", paste(ctx$organism %||% "", ctx$specimen %||% "", ctx$enrichment %||% "", sep = " / "),
              length(Filter(function(p) identical(p$status, "pending_context_review"), s$cell_annotation$proposals)),
              if (!is.null(s$object) && "seurat_clusters" %in% names(s$object[[]])) length(unique(s$object$seurat_clusters)) else ""), stringsAsFactors = FALSE)))
  v <- s$survey
  if (!is.null(v)) {
    add("\n## Last survey / Autopilot run\n")
    add("Mode: **", v$mode %||% "", "** \u00b7 started ", v$time %||% "", " \u00b7 ", v$seconds %||% "", " s \u00b7 stage after: ", v$stage %||% "", "\n")
    add("Stop reason: ", if (nzchar(v$stop_reason %||% "")) v$stop_reason else "none (ran to the end)", "\n\n")
    st <- if (!is.null(v$all_steps)) v$all_steps else v$steps
    add(sl_table(st, list(note = 160)))
    if (length(v$evaluations)) add("\nStep evaluations: ", paste(vapply(v$evaluations, function(e) paste0(e$phase, " \u2192 ", e$verdict, ": ", sl_trunc(e$note, 200)), ""), collapse = "; "), "\n")
  }
  if (!is.null(s$autopilot)) {
    add("\n## Autopilot decisions\n")
    add(sl_table(if (length(s$autopilot$decisions)) do.call(rbind, lapply(s$autopilot$decisions, function(d) data.frame(step = d$step, decision = d$text, check = if (isTRUE(d$warn)) "check" else "", stringsAsFactors = FALSE))) else NULL, list(decision = 300)))
  }
  add("\n## Executed analysis log (all runs, oldest first)\n")
  au <- s$audit
  add(sl_table(if (length(au)) do.call(rbind, lapply(au, function(a) data.frame(time = sub(" UTC$", "", a$time %||% ""), origin = a$origin %||% "", tool = a$tool %||% "",
    status = a$status %||% "", rev = a$revision %||% "", args = sl_trunc(tryCatch(jsonlite::toJSON(a$args, auto_unbox = TRUE), error = function(e) ""), 140),
    message = sl_trunc(a$message %||% "", 300), stringsAsFactors = FALSE))) else NULL, list(message = 300, args = 140)))
  tr <- s$agent$steps
  if (length(tr)) {
    add("\n## Agent steps (model requests, tool calls and results)\n")
    add(sl_table(do.call(rbind, lapply(tr, function(t) data.frame(step = t$step, time = sub(".* ", "", sub(" UTC$", "", t$time %||% "")), request = t$request_id %||% "", round = t$round %||% "",
      kind = t$kind %||% "", tool = t$tool %||% "", ok = t$ok %||% "", content = sl_trunc(if (identical(t$kind, "tool_call")) t$arguments else t$content, 260), stringsAsFactors = FALSE))),
      list(content = 260)))
  }
  tl <- if (exists("live_log_tail", mode = "function")) live_log_tail(400) else character()
  if (length(tl)) {
    add("\n## Real-time event log (last ", length(tl), " events)\n")
    add("File: `", getOption("berlin.live_log", ""), "`\n\n```\n", paste(tl, collapse = "\n"), "\n```\n")
  }
  if (length(chat)) {
    add("\n## Chat\n")
    for (m in chat) add("**", if (identical(m$role, "user")) "You" else "Agent", ":** ", sl_trunc(m$content, 1500), "\n")
  }
  paste(L, collapse = "")
}
