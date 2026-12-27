# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Consensus across annotation methods, per cluster: marker ranking, scFlowGate (cluster call + QC status),
# scGate, SingleR, Azimuth and any other reference run. Labels are mapped to a coarse lineage so methods that use
# different names can be compared; the agent uses this table to propose one identity per cluster for human approval.

ann_lineage_of <- function(label) {
  l <- tolower(gsub("\u03b3\u03b4", "gammadelta", as.character(label)))
  out <- rep("Other", length(l))
  rules <- list(
    "Unresolved" = "unresolved|unassigned|^multi$|^na$|^$",
    "gd T" = "gammadelta|gamma.?delta|(^|[^a-z])gdt|tgd",
    "Unconventional T" = "mait|nkt",
    "CD8 T" = "cd8|cytotoxic t|(^|[^a-z])ctl|tpex|(^|[^a-z])tex|terminal effector",
    "CD4 T" = "cd4|treg|tfh|th1|th2|th17|helper|regulatory t",
    "T" = "(^|[^a-z])t[ ._-]?cells?|tcell|(^|[^a-z])t$|thymocyte|alphabeta",
    "NK/ILC" = "(^|[^a-z])nk|natural killer|ilc",
    "B/plasma" = "(^|[^a-z])b[ ._-]?cells?|bcell|plasma|germinal",
    "Myeloid" = "mono|macro|momac|(^|[^a-z])dc|dendritic|myeloid|mdsc|langerhans|neutro|granulo|mast|baso|eosin|kupffer|microglia|tam($|[^a-z])",
    "Progenitor" = "progenitor|hsc|mpp|cmp|gmp|mep|(^|[^a-z])clp",
    "Endothelial" = "endothel|venule|hev",
    "Stromal" = "fibro|caf|stromal|pericyte|perivascular|smooth muscle|preadipocyte|adipocyte",
    "Epithelial/tumour" = "epithel|keratin|melano|carcinoma|tumou?r cell|alveolar|hepatocyte")
  done <- rep(FALSE, length(l))
  for (nm in names(rules)) {hit <- !done & grepl(rules[[nm]], l, perl = TRUE); out[hit] <- nm; done <- done | hit}
  out[is.na(label)] <- "Unresolved"; out
}
# "T" is compatible with any T sub-lineage; the consensus uses the most specific lineage that the others are compatible with.
ann_lineage_agree <- function(a, b) a == b || (a == "T" && b %in% c("CD8 T", "CD4 T", "gd T", "Unconventional T")) || (b == "T" && a %in% c("CD8 T", "CD4 T", "gd T", "Unconventional T"))

annotation_consensus <- function(s) {
  need(s, "clustered"); ks <- ann_cluster_ids(s); ctx <- tryCatch(ann_context(s), error = function(e) list())
  rk <- s$cell_annotation$ranking$clusters
  cmp <- tryCatch(ref_compare(s, "all"), error = function(e) data.frame())
  sfg <- NULL; for (r in s$reference$runs) if (identical(r$method, "scFlowGate")) sfg <- r$provenance$cluster_qc
  rows <- lapply(ks, function(k) {
    calls <- character(); notes <- character()
    if (!is.null(rk[[k]])) {calls["Marker ranking"] <- ann_top_label(rk[[k]], with_state = FALSE)}
    if (!is.null(sfg) && k %in% sfg$cluster) {z <- sfg[sfg$cluster == k, ][1, ]; calls["scFlowGate"] <- z$cluster_call; if (z$qc_status != "PASS") notes <- c(notes, paste0("scFlowGate ", z$qc_status, ": ", z$qc_flags))}
    if (NROW(cmp)) for (i in which(as.character(cmp$cluster) == k & cmp$method != "scFlowGate")) {
      lab <- cmp$top_label[i]; pct <- cmp$top_pct[i]
      if (identical(cmp$scope[i], "gate")) next                       # single-model gates: pass rates, not labels
      nm <- paste(cmp$method[i], sub("^(SingleR|scGate|Azimuth|Seurat transfer) ?", "", cmp$reference[i]))
      calls[trimws(nm)] <- if (is.na(pct)) lab else paste0(lab, " (", round(pct), "%)")
    }
    lin <- ann_lineage_of(sub(" \\([0-9]+%\\)$", "", sub(" \\(outside sort.*\\)$", "", calls)))
    called <- lin[lin != "Unresolved"]
    if (!length(called)) return(data.frame(cluster = k, n_cells = sum(as.character(s$object$seurat_clusters) == k), consensus_lineage = "Unresolved",
      agreement = paste0("0/", length(calls)), suggested_label = "Unresolved", calls = paste(names(calls), calls, sep = ": ", collapse = "; "),
      flags = paste(notes, collapse = "; "), stringsAsFactors = FALSE))
    cand <- unique(called); support <- vapply(cand, function(a) sum(vapply(called, function(b) ann_lineage_agree(a, b), TRUE)), 0)
    # Ties: prefer a lineage inside a declared sort, then one called by a reference method (not only marker ranking),
    # then the specific T sub-lineage over generic T.
    in_sort <- vapply(cand, function(a) isTRUE(any(ann_label_in_sort(calls[lin == a], ctx))), TRUE)
    by_ref <- vapply(cand, function(a) any(names(calls)[lin == a] != "Marker ranking"), TRUE)
    spec <- ifelse(cand == "T", 0, 1)
    best <- cand[order(-support, -in_sort, -by_ref, -spec)][1]
    pri <- c("scFlowGate", grep("^scGate", names(calls), value = TRUE), "Marker ranking", names(calls))
    src <- intersect(pri, names(calls)[vapply(lin, function(b) ann_lineage_agree(best, b) && b == best, TRUE)])[1]
    suggested <- if (is.na(src)) best else sub(" \\([0-9]+%\\)$", "", calls[[src]])
    ins <- tryCatch(ann_label_in_sort(suggested, ctx), error = function(e) NA)
    if (isFALSE(ins)) notes <- c(notes, "suggested label is outside the declared sort")
    data.frame(cluster = k, n_cells = sum(as.character(s$object$seurat_clusters) == k), consensus_lineage = best,
      agreement = paste0(max(support), "/", length(calls)), suggested_label = suggested,
      calls = paste(names(calls), calls, sep = ": ", collapse = "; "), flags = paste(notes, collapse = "; "), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows); out[order(suppressWarnings(as.numeric(out$cluster)), out$cluster), ]
}
