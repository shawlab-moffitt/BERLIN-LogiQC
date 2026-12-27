# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Gene symbol matching between human and mouse, used wherever a built-in or typed gene list meets the data.
# Order: exact symbol -> same symbol in another letter case (CD3D -> Cd3d) -> ortholog with a different name
# (HLA-DRA -> H2-Ea, FCGR3A -> Fcgr4), in either direction. The data's own gene names decide the species, so this
# works whether the playbook or annotation context says human or mouse.
# Ortholog table: knowledge/human_mouse_orthologs.csv, human-mouse pairs whose names differ beyond case, supported by
# >= 5 of the orthology databases pooled by babelgene 22.9 (HGNC HCOP: Ensembl, HomoloGene, OMA, Panther, ...).

# Files shipped with the app, found from the app folder even when the working directory differs (tests, Rscript).
rep_app_file <- function(path) {if(file.exists(path)) return(path); d <- Sys.getenv("BERLIN_APP_DIR"); if(nzchar(d) && file.exists(file.path(d,path))) file.path(d,path) else path}
.gene_orth <- new.env()
gene_orthologs <- function() {
  if(is.null(.gene_orth$tab)) {
    f <- rep_app_file(file.path("knowledge","human_mouse_orthologs.csv"))
    .gene_orth$tab <- if(file.exists(f)) utils::read.csv(f,stringsAsFactors=FALSE) else data.frame(human=character(),mouse=character(),support=integer())
  }
  .gene_orth$tab
}

# One row per query: the matched gene in `universe` (NA if none) and how it was matched.
gene_map <- function(genes,universe) {
  genes <- unique(trimws(as.character(genes))); genes <- genes[nzchar(genes) & !is.na(genes)]
  if(!length(genes)) return(data.frame(query=character(),gene=character(),how=character(),stringsAsFactors=FALSE))
  u <- as.character(universe); U <- toupper(u)
  uniq <- !duplicated(U) & !duplicated(U,fromLast=TRUE)            # case-insensitive matches must be unambiguous
  ci <- function(x) {j <- match(toupper(x),U[uniq]); u[uniq][j]}
  o <- gene_orthologs()
  out <- data.frame(query=genes,gene=NA_character_,how="not measured",stringsAsFactors=FALSE)
  for(i in seq_along(genes)) {
    q <- genes[i]
    if(q %in% u) {out$gene[i] <- q; out$how[i] <- "exact"; next}
    g <- ci(q); if(!is.na(g)) {out$gene[i] <- g; out$how[i] <- "case"; next}
    Q <- toupper(q)
    cand <- c(o$mouse[toupper(o$human)==Q],o$human[toupper(o$mouse)==Q])   # best-supported first (file is sorted)
    hit <- ci(cand); hit <- hit[!is.na(hit)]
    if(length(hit)) {out$gene[i] <- hit[1]; out$how[i] <- "ortholog"}
  }
  out
}
# Matched genes only, unique, in query order.
gene_resolve <- function(genes,universe) {m <- gene_map(genes,universe); unique(m$gene[!is.na(m$gene)])}
# Short note for the user about converted or missing genes, e.g. "HLA-DRA -> H2-Ea (mouse ortholog); not measured: GNLY".
gene_map_note <- function(m) {
  conv <- m[m$how %in% c("case","ortholog"),,drop=FALSE]; miss <- m$query[is.na(m$gene)]
  paste(c(if(nrow(conv)) paste0("matched: ",paste0(conv$query," \u2192 ",conv$gene,ifelse(conv$how=="ortholog"," (ortholog)",""),collapse=", ")),
          if(length(miss)) paste0("not measured: ",paste(miss,collapse=", "))),collapse="; ")
}
# Data species from its gene names (mouse: mostly title case, e.g. Cd3e; human: upper case).
gene_species_from_names <- function(universe) {
  g <- head(as.character(universe),5000); g <- g[grepl("^[A-Za-z]",g)]
  if(!length(g)) return("unknown")
  if(mean(grepl("^[A-Z][a-z0-9]",g))>0.5) "mouse" else if(mean(g==toupper(g))>0.5) "human" else "unknown"
}
