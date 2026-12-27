# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Internal helpers ---------------------------------------------------------------

# Path to a file shipped in inst/extdata. Falls back to options(scFlowGate.extdata)
# or a local inst/extdata folder, so the code also works when sourced from a clone.
.fg_extdata <- function(file) {
  p <- system.file("extdata", file, package = "scFlowGate")
  if (nzchar(p) && file.exists(p)) return(p)
  dirs <- c(getOption("scFlowGate.extdata", ""), "inst/extdata", "extdata", "../inst/extdata")
  for (d in dirs) if (nzchar(d) && file.exists(file.path(d, file))) return(file.path(d, file))
  stop("Cannot find '", file, "'. Install the package, or set ",
       "options(scFlowGate.extdata = '<path to inst/extdata>').")
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# "CD3E" -> "Cd3e" (mouse-style symbol), used to detect a species mix-up
.fg_title <- function(x) paste0(substr(x, 1, 1), tolower(substring(x, 2)))

.fg_msg <- function(verbose, ...) if (isTRUE(verbose)) message(...)
