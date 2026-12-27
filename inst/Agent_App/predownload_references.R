# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Pre-download every public model and reference BERLIN-LogiQC can use (into <repository>/references), once, so later analyses
# need no internet and no download permission. Safe to re-run: anything already present is skipped.
#
#   setwd("~/Documents/GitHub/BERLIN-LogiQC/inst/Agent_App")
#   source("predownload_references.R")
#
# Edit the choices below first if you want less. Sizes are approximate; Azimuth references are the large ones.
SPECIES      <- c("human", "mouse")       # which species' references to fetch
GET_SCGATE   <- TRUE                       # official scGate models, human + mouse (~10 MB)
GET_CELLDEX  <- TRUE                       # SingleR references from celldex (~1.5 GB in total)
GET_AZIMUTH  <- c("pbmcref", "bonemarrowref", "tonsilref", "lungref", "kidneyref", "heartref",
                  "pancreasref", "adiposeref", "humancortexref", "mousecortexref")   # ~0.3-3 GB each; set to character() to skip

options(timeout = max(3600, getOption("timeout")))
# Same folder the app reads: <repository>/references (or BERLIN_REF_DIR). celldex files are cached by ExperimentHub
# and Azimuth references are installed as R packages; both are recorded in predownloaded.json here.
source("R/reference.R", local = (ref_env <- new.env())); cache <- ref_env$ref_cache_dir()
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
log <- data.frame(item = character(), status = character(), detail = character(), stringsAsFactors = FALSE)
note <- function(item, status, detail = "") {
  log[nrow(log) + 1, ] <<- list(item, status, detail)
  message(sprintf("[%s] %s %s", status, item, detail))
}
have <- function(p) requireNamespace(p, quietly = TRUE)

# 1. scGate official models (same folder the app reads)
if (GET_SCGATE) {
  if (!have("scGate")) note("scGate models", "skipped", "install scGate first (install_reference_optional.R)")
  else tryCatch({
    db <- scGate::get_scGateDB(destination = cache, version = "latest", force_update = TRUE, verbose = FALSE)
    note("scGate models", "ok", paste(vapply(names(db), function(sp) paste0(sp, ": ", length(unlist(db[[sp]], recursive = FALSE))), ""), collapse = ", "))
  }, error = function(e) note("scGate models", "failed", conditionMessage(e)))
}

# 2. celldex SingleR references (cached by ExperimentHub; reused offline)
celldex_refs <- list(human = c(hpca = "HumanPrimaryCellAtlasData", monaco = "MonacoImmuneData", blueprint = "BlueprintEncodeData",
                               dice = "DatabaseImmuneCellExpressionData", novershtern = "NovershternHematopoieticData"),
                     mouse = c(immgen = "ImmGenData", mouse_rnaseq = "MouseRNAseqData"))
done_ids <- character()
if (GET_CELLDEX) {
  if (!have("celldex")) note("celldex references", "skipped", "install celldex first (install_reference_optional.R)")
  else {
    if (have("ExperimentHub")) try(ExperimentHub::setExperimentHubOption("ASK", FALSE), silent = TRUE)
    for (sp in intersect(SPECIES, names(celldex_refs))) for (id in names(celldex_refs[[sp]])) {
      fn <- celldex_refs[[sp]][[id]]
      tryCatch({
        r <- ref_env$ref_celldex_load(id, fn)   # ExperimentHub, then celldex::fetchReference() as a fallback
        note(paste0("SingleR ", id, " (", fn, ")"), "ok", sprintf("%d reference samples", ncol(r))); done_ids <- c(done_ids, id); rm(r); gc(FALSE)
      }, error = function(e) note(paste0("SingleR ", id), "failed", conditionMessage(e)))
    }
  }
}

# 3. Azimuth references (installed as SeuratData packages)
az_species <- c(pbmcref = "human", bonemarrowref = "human", tonsilref = "human", lungref = "human", kidneyref = "human", heartref = "human",
                pancreasref = "human", adiposeref = "human", humancortexref = "human", mousecortexref = "mouse")
GET_AZIMUTH <- GET_AZIMUTH[az_species[GET_AZIMUTH] %in% SPECIES]
if (length(GET_AZIMUTH)) {
  if (!have("SeuratData")) note("Azimuth references", "skipped", "install SeuratData and Azimuth first (install_reference_optional.R)")
  else for (id in GET_AZIMUTH) {
    pkg <- paste0(id, ".SeuratData")
    if (have(pkg)) {note(paste("Azimuth", id), "ok", "already installed"); done_ids <- c(done_ids, id); next}
    if (any(grepl("No access to remote SeuratData", log$detail))) {note(paste("Azimuth", id), "skipped", "SeuratData server unreachable (see above)"); next}
    tryCatch({
      SeuratData::InstallData(id)
      if (have(pkg)) {note(paste("Azimuth", id), "ok", "installed"); done_ids <- c(done_ids, id)} else note(paste("Azimuth", id), "failed", "package not found after install")
    }, error = function(e) note(paste("Azimuth", id), "failed", conditionMessage(e)))
  }
}

# Record what is available locally; the app uses these without asking for download permission.
mf <- file.path(cache, "predownloaded.json")
old <- if (file.exists(mf)) tryCatch(as.character(unlist(jsonlite::fromJSON(mf)$references)), error = function(e) character()) else character()
jsonlite::write_json(list(updated = format(Sys.time(), "%Y-%m-%d %H:%M"), references = I(sort(unique(as.character(c(old, done_ids)))))), mf, auto_unbox = TRUE, pretty = TRUE)
message("\nCache folder: ", cache)
print(log, row.names = FALSE)
if (any(log$status == "failed")) message("Some downloads failed; re-run this script to retry only those.\n",
  "If every celldex download fails, test the servers from R:\n",
  "  curl::curl_fetch_memory('https://experimenthub.bioconductor.org/metadata/experimenthub.sqlite3')$status_code\n",
  "  curl::curl_fetch_memory('https://gypsum.artifactdb.com')$status_code\n",
  "Azimuth references come from the SeuratData server (seurat.nygenome.org); 'No access to remote SeuratData repository' means it is unreachable from this network.")
