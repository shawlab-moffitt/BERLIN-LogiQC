# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Example extension: a deliberately small, transparent ligand-receptor screen.
# No inferred significance, no pathway activation claim, no spatial evidence.
lr_pairs <- data.frame(
 ligand=c("IFNG","CCL5","CXCL10","IL7","CD40LG","CXCL12","TNF","XCL1","TGFB1","PDCD1LG2","CD274"),
 receptor=c("IFNGR1","CCR5","CXCR3","IL7R","CD40","CXCR4","TNFRSF1A","XCR1","TGFBR2","PDCD1","PDCD1"),
 stringsAsFactors=FALSE)
screen_lr <- function(s,min_pct,top_n,group_by="auto",short_labels=TRUE) {
  need(s,"clustered")
  if(identical(group_by,"auto")) group_by <- cc_default_group(s)
  obj <- s$object
  pairs <- lr_pairs
  genes <- rownames(obj)
  ml <- gene_map(pairs$ligand,genes); mr <- gene_map(pairs$receptor,genes)   # case or human<->mouse ortholog
  ix <- match(ml$gene[match(pairs$ligand,ml$query)],genes); jx <- match(mr$gene[match(pairs$receptor,mr$query)],genes)
  valid <- !is.na(ix)&!is.na(jx)
  pairs <- pairs[valid,,drop=FALSE]
  pairs$ligand <- genes[ix[valid]]; pairs$receptor <- genes[jx[valid]]
  if(!nrow(pairs)) stop("None of the built-in ligand/receptor pairs are present.")
  mat <- SeuratObject::LayerData(obj,assay="RNA",layer="data")
  mat <- mat[unique(c(pairs$ligand,pairs$receptor)),,drop=FALSE]
  lab <- cc_cell_labels(s,group_by,min_cells=10,short=short_labels); cl <- as.character(lab); groups <- levels(lab)
  avg <- lapply(groups,function(g) Matrix::rowMeans(mat[,which(cl==g),drop=FALSE])); names(avg) <- groups
  pct <- lapply(groups,function(g) Matrix::rowMeans(mat[,which(cl==g),drop=FALSE]>0)); names(pct) <- groups
  rows <- list()
  for(i in seq_len(nrow(pairs))) for(a in groups) for(b in groups) {
    l <- pairs$ligand[i]; r <- pairs$receptor[i]
    p1 <- pct[[a]][l]; p2 <- pct[[b]][r]
    if(p1>=min_pct && p2>=min_pct) rows[[length(rows)+1L]] <- data.frame(
      sender=a,receiver=b,ligand=l,receptor=r,ligand_pct=as.numeric(p1),
      receptor_pct=as.numeric(p2),score=as.numeric(avg[[a]][l]*avg[[b]][r]))
  }
  z <- if(length(rows)) do.call(rbind,rows) else data.frame(sender=character(),receiver=character(),ligand=character(),
      receptor=character(),ligand_pct=numeric(),receptor_pct=numeric(),score=numeric())
  z <- head(z[order(-z$score),,drop=FALSE],top_n)
  rownames(z) <- NULL
  s$connectivity <- list(method="Curated pilot ligand-receptor coexpression",group_by=group_by,
      table=z, pairs_present=nrow(pairs), min_pct=min_pct,
      caveat="Ranking by product of mean log-normalized expression; detection thresholds applied separately. No significance, protein, spatial or physical interaction evidence. Candidate links only.")
  s
}
register_tool("screen_connectivity","Screen a small built-in ligand-receptor panel for candidate directed cluster links. Descriptive coexpression, not validated communication.","clustered",
 list(min_pct=num("Minimum expressing fraction in sender and receiver",0.1,0.01,1),
      top_n=num("Maximum candidate rows",100,1,1000,TRUE),
      group_by=list(type="string",description="Metadata column with the cell types (auto = harmonized_label, else final_cell_type, else clusters)",maxLength=80,default="auto"),
      short_labels=list(type="string",description="yes = shorten harmonized labels to identity and first program; no = full labels",maxLength=3,default="yes")),
 function(s,a) {a$short_labels <- !identical(tolower(a$short_labels),"no"); do.call(screen_lr,c(list(s),a))})
