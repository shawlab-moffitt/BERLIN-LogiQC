# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Real-time event log: one line per event, appended to a file as it happens, so a run that stops or hangs
# still leaves a record. Records button presses (with mode and settings), every tool run (origin, status,
# exact local error), every prompt sent to the model, Autopilot attempts and survey skips.
# Kept on this computer (see live_log_dir()). No expression data, barcodes or API key.
# Logs go to <repository>/log when the app runs from a clone (inst/Agent_App), else to BERLIN's data folder.
# Override with Sys.setenv(BERLIN_LOG_DIR = "/path/to/folder").
live_log_dir <- function() {
  env <- Sys.getenv("BERLIN_LOG_DIR"); if (nzchar(env)) return(path.expand(env))
  for (root in c("../..", ".", "..")) if (file.exists(file.path(root, ".git")) || file.exists(file.path(root, "inst", "Agent_App", "app.R")))
    return(file.path(normalizePath(root, mustWork = FALSE), "log"))
  file.path(tools::R_user_dir("BERLIN", "data"), "logs")
}
live_log_start <- function() {
  d <- live_log_dir(); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  # keep the 30 most recent logs
  old <- sort(list.files(d, pattern = "^session_.*\\.log$", full.names = TRUE), decreasing = TRUE); if (length(old) > 30) unlink(old[-(1:30)])
  f <- file.path(d, paste0("session_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_", Sys.getpid(), ".log"))
  options(berlin.live_log = f); live_log("session_start", app_dir = basename(getwd()), r = R.version.string); f
}
live_log <- function(event, ...) {
  f <- getOption("berlin.live_log"); if (is.null(f)) return(invisible())
  x <- list(...); if (length(x)) x <- x[!vapply(x, is.null, TRUE)]
  val <- function(v) {v <- if (is.list(v) || length(v) > 1) tryCatch(as.character(jsonlite::toJSON(v, auto_unbox = TRUE)), error = function(e) paste(unlist(v), collapse = ",")) else as.character(v)
    v <- gsub("[\r\n\t]+", " \u21b5 ", v); if (nchar(v) > 4000) paste0(substr(v, 1, 4000), "\u2026") else v}
  line <- paste0(format(Sys.time(), "%H:%M:%OS2"), "\t", event, if (length(x)) paste0("\t", paste(names(x), vapply(x, val, ""), sep = "=", collapse = "\t")) else "")
  tryCatch(cat(line, "\n", file = f, append = TRUE, sep = ""), error = function(e) NULL)
  invisible()
}
live_log_tail <- function(n = 400) {
  f <- getOption("berlin.live_log"); if (is.null(f) || !file.exists(f)) return(character())
  utils::tail(readLines(f, warn = FALSE), n)
}
