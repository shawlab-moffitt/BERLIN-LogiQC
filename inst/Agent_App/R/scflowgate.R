# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# scFlowGate (Shaw Lab): flow-cytometry-style hierarchical gating, CD45 > lineage > cell type,
# with human and mouse gate tables. Runs on a copy of the active object; never removes cells or
# applies labels. Uses an installed scFlowGate >= 0.4.0 if present, otherwise the bundled copy.

# Bundled copy: look next to the app (option berlin.app_dir, the working directory, BERLIN_APP_DIR, the installed BERLIN package).
sfg_bundled_dir <- function() {
  cand <- c(getOption("berlin.app_dir", NA), ".", Sys.getenv("BERLIN_APP_DIR", NA), system.file("Agent_App", package = "BERLIN"))
  cand <- cand[!is.na(cand) & nzchar(cand)]
  d <- file.path(cand, "scFlowGate"); d <- d[dir.exists(d)]
  normalizePath(if (length(d)) d[1] else file.path(cand[1], "scFlowGate"), mustWork = FALSE)
}
sfg_install_hint <- 'remotes::install_github("shawlab-moffitt/scFlowGate")'
sfg_url <- "https://github.com/shawlab-moffitt/scFlowGate"
# Version used for a run (from its provenance), or what the app would use now: installed package, else the bundled copy.
sfg_version <- function(source = NULL) {
  if (!is.null(source) && nzchar(source)) return(sub("^.*scFlowGate ", "", source))
  if (requireNamespace("scFlowGate", quietly = TRUE) && utils::packageVersion("scFlowGate") >= "0.4.0") return(as.character(utils::packageVersion("scFlowGate")))
  d <- file.path(sfg_bundled_dir(), "DESCRIPTION")
  if (file.exists(d)) paste0(read.dcf(d, fields = "Version")[1, 1], " (bundled copy)") else NA_character_
}
sfg_available <- function() (requireNamespace("scFlowGate", quietly = TRUE) && utils::packageVersion("scFlowGate") >= "0.4.0") || dir.exists(sfg_bundled_dir())
.sfg <- new.env(parent = emptyenv())
sfg_env <- function() {
  if (!is.null(.sfg$env)) return(.sfg$env)
  if (requireNamespace("scFlowGate", quietly = TRUE) && utils::packageVersion("scFlowGate") >= "0.4.0") {
    .sfg$env <- asNamespace("scFlowGate"); .sfg$source <- paste("installed scFlowGate", utils::packageVersion("scFlowGate"))
  } else {
    d <- sfg_bundled_dir()
    if (!dir.exists(d)) stop("scFlowGate is not available. Install it with ", sfg_install_hint,
      if (requireNamespace("scFlowGate", quietly = TRUE)) paste0(" (installed version ", utils::packageVersion("scFlowGate"), " is older than 0.4.0)") else "",
      ", or keep the scFlowGate folder in the app folder.")
    e <- new.env(parent = globalenv())
    for (f in sort(list.files(d, pattern = "\\.R$", full.names = TRUE))) eval(parse(f, encoding = "UTF-8"), envir = e)
    old <- options(scFlowGate.extdata = file.path(d, "extdata")); e$.berlin_extdata <- file.path(d, "extdata")
    .sfg$env <- e; .sfg$source <- "bundled scFlowGate 0.4.0"
  }
  .sfg$env
}
sfg_fun <- function(name) {
  e <- sfg_env()
  if (!is.null(e$.berlin_extdata)) options(scFlowGate.extdata = e$.berlin_extdata)
  get(name, envir = e)
}
sfg_contexts <- c("All cell types" = "all", "Blood" = "blood", "Bone marrow" = "bone_marrow",
                  "Tissue / tumour (no marrow-only progenitors)" = "skin_cancer")
sfg_default_context <- function(s) {
  sp <- tryCatch(ann_context(s)$specimen, error = function(e) "unknown")
  switch(sp %||% "unknown", blood = "blood", marrow = "bone_marrow", "all")
}

run_scflowgate <- function(s, context = "auto", restrict_to_sort = FALSE, k = 10) {
  ann_need(s)
  sp <- ann_species(s)
  if (!sp %in% c("human", "mouse")) stop("scFlowGate has human and mouse gate tables; confirm the species in the Annotation context first.")
  if (identical(context, "auto")) context <- sfg_default_context(s)
  if (!context %in% sfg_contexts) stop("Unknown scFlowGate context.")
  gates <- sfg_fun("fg_load_gates")(species = sp); lgates <- sfg_fun("fg_lineage_gates")(species = sp)
  cts <- NULL; so <- ann_sort(ann_context(s))
  if (isTRUE(restrict_to_sort)) {
    if (is.null(so)) stop("No sorted population is declared in the Annotation context, so there is nothing to restrict to.")
    u <- unique(gates$cell_type); cts <- u[ann_label_in_sort(u, ann_context(s)) %in% TRUE]
    if (!length(cts)) stop("No scFlowGate cell types fall inside the declared sort.")
  }
  q <- s$object; Seurat::DefaultAssay(q) <- "RNA"
  red <- if ("pca" %in% names(q@reductions)) "pca" else NULL
  res <- sfg_fun("fg_gate")(q, gates = gates, lineage_gates = lgates, species = sp, context = context, cell_types = cts,
                            reduction = red, k = k, clusters = as.character(q$seurat_clusters), verbose = FALSE)
  cl <- res$calls
  raw <- cl$fg_cell_type
  keep <- ifelse(grepl("nresolved", raw), NA_character_, raw)
  rows <- ref_cell_rows(s, rownames(cl), raw, keep, score = cl$fg_score, aux = as.numeric(cl$fg_margin))
  ct <- res$clusters
  ctab <- data.frame(cluster = as.character(ct$cluster), n_cells = ct$n_cells, cluster_call = ct$cluster_cell_type,
    majority_cell_call = ct$vote_cell_type, majority_frac = ct$vote_frac, lineage_purity = ct$lineage_purity,
    multi_lineage_pct = round(100 * ct$pct_multi_lineage, 1), unresolved_pct = round(100 * ct$pct_unresolved, 1),
    qc_status = ct$qc_status, qc_flags = ct$qc_flags, stringsAsFactors = FALSE)
  if (!is.null(so)) {
    ins <- ann_label_in_sort(ctab$cluster_call, ann_context(s))
    ctab$sort_check <- ifelse(is.na(ins), "", ifelse(ins, "inside sorted population", "OUTSIDE SORTED POPULATION \u2014 potentially false"))
  }
  lin <- round(100 * prop.table(table(cl$fg_lineage, useNA = "ifany")), 1); names(lin)[is.na(names(lin))] <- "No lineage gate passed"
  prov <- list(model = "scFlowGate hierarchical gating (CD45 > lineage > cell type)", source = .sfg$source,
    species = sp, context = context, restricted_to_sort = isTRUE(restrict_to_sort), cell_types_tested = length(unique(gates$cell_type[if (is.null(cts)) TRUE else gates$cell_type %in% cts])),
    gate_genes_missing = length(res$missing_genes), k = k, cut_offs = "positive >= 0.2, bright >= 0.5 of kNN-smoothed pseudo-intensity",
    lineage_composition_pct = as.list(lin), multi_lineage_pct = round(100 * mean(cl$fg_qc_multi_lineage), 1),
    cluster_qc = ctab, auxiliary = "Net-evidence margin to the runner-up gate", score_type = "Fraction of the gate's weighted markers met",
    caution = paste0("Gates read RNA as flow-style pseudo-intensities; sparse markers (e.g. Tcf7) and protein-only markers are under-read. ",
      if (sp == "mouse") "Mouse table: orthologs with curated mouse markers; human-only populations removed (see scFlowGate/extdata/mouse_gates_dropped.md). " else "",
      "Cells failing every cell-type gate stay unresolved. No cells were removed."))
  s <- ref_store(s, paste0("scflowgate_", sp, "_", context, if (isTRUE(restrict_to_sort)) "_sorted" else ""), "scFlowGate",
                 paste("scFlowGate", sp, names(sfg_contexts)[sfg_contexts == context]), rows, "cell", prov)
  s
}
# Aggregate view for the agent and the UI (no per-cell data).
scflowgate_summary <- function(s) {
  ids <- names(s$reference$runs)[vapply(s$reference$runs, function(r) identical(r$method, "scFlowGate"), TRUE)]
  if (!length(ids)) return(list(runs = list()))
  r <- s$reference$runs[[tail(ids, 1)]]
  list(run_id = r$id, species = r$provenance$species, context = r$provenance$context,
       lineage_composition_pct = r$provenance$lineage_composition_pct, multi_lineage_pct = r$provenance$multi_lineage_pct,
       clusters = r$provenance$cluster_qc, caution = r$provenance$caution)
}
