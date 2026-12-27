# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Unfiltered differential expression for every cluster, exported to Excel.
# Each cluster vs all other cells (Wilcoxon, Seurat FindAllMarkers) for every gene: no minimum
# detection, fold-change, p-value or cell-count filter, and both up- and down-regulated genes.
# Genes in the marker panel of each cluster's cell type are flagged. Runs locally; nothing is sent
# to the model provider.

de_cluster_identity <- function(s,k) {
  a <- s$cell_annotation; sp <- tryCatch(ann_species(s),error=function(e) "human")
  pick <- function(label,status,id) list(cell_type=label,status=status,panel=id)
  r <- a$active[[k]]
  if(!is.null(r)) {
    if(identical(r$final_label,"Unassigned")) return(pick("Unassigned","Reviewed: unassigned",NULL))
    return(pick(r$final_label,"Human-reviewed",r$proposal$candidate_id))
  }
  p <- a$proposals[[k]]
  if(!is.null(p) && identical(p$status,"pending_context_review")) return(pick(p$cell_type,"Proposed (awaiting review)",p$candidate_id))
  h <- tryCatch(harm_current(s),error=function(e) NULL)
  if(!is.null(h) && k %in% h$cluster) {l <- h$harmonized_label[h$cluster==k][1]
    if(!is.na(l) && nzchar(l)) return(pick(l,paste0("Harmonized, ",s$cell_annotation$harmonized$source," (not reviewed)"),NULL))}
  g <- sfg_cluster_call(s,k)
  if(!is.null(g)) return(pick(g,"scFlowGate (not reviewed)",NULL))
  x <- Filter(function(z) identical(as.character(z$cluster),k),a$ranking$clusters)
  if(length(x) && NROW(x[[1]]$ranking)) {
    lab <- ann_top_label(x[[1]],with_state=FALSE)
    if(identical(lab,"Unresolved")) return(pick("Unresolved","Top-ranked evidence insufficient or conflicting",NULL))
    return(pick(lab,"Top-ranked (not reviewed)",x[[1]]$ranking$candidate_id[1]))
  }
  pick("","Not annotated",NULL)
}

# Starting label from the latest scFlowGate run (cluster call), when it was run on the current clusters.
# Prefers a run restricted to the sorted population (finer states) over the unrestricted one.
sfg_cluster_call <- function(s,k) {
  runs <- Filter(function(r) identical(r$method,"scFlowGate"),s$reference$runs %||% list()); if(!length(runs)) return(NULL)
  runs <- runs[order(vapply(runs,function(r) isTRUE(r$provenance$restricted_to_sort),TRUE),decreasing=TRUE)]
  n <- table(as.character(s$object$seurat_clusters))
  for(r in runs) {q <- r$provenance$cluster_qc; if(is.null(q)) next; i <- match(k,as.character(q$cluster))
    if(is.na(i) || !identical(as.integer(q$n_cells[i]),as.integer(n[[k]] %||% -1L))) next
    lab <- as.character(q$cluster_call[i]); if(length(lab) && !is.na(lab) && nzchar(lab) && !grepl("nresolved|^No |none",lab,ignore.case=TRUE)) return(lab)}
  NULL
}
de_panel_markers <- function(s,panel_id) {
  if(is.null(panel_id) || !panel_id %in% names(ann_panels)) return(list(core=character(),support=character()))
  sp <- tryCatch(ann_species(s),error=function(e) "human"); if(!sp %in% c("human","mouse")) sp <- "human"
  z <- ann_panel_for(ann_panels[[panel_id]],sp)
  list(core=toupper(z$core),support=toupper(setdiff(z$support,z$core)))
}

de_all_genes <- function(s) {
  need(s,"clustered")
  cl <- as.character(s$object$seurat_clusters)
  if(length(unique(cl))<2) stop("Need at least two clusters for differential expression.")
  set.seed(1)
  x <- Seurat::FindAllMarkers(s$object,only.pos=FALSE,min.pct=0,logfc.threshold=0,min.diff.pct=-Inf,
         min.cells.feature=0,min.cells.group=1,max.cells.per.ident=Inf,return.thresh=1.01,random.seed=1,verbose=FALSE)
  x$cluster <- as.character(x$cluster); rownames(x) <- NULL
  ids <- lapply(setNames(sort(unique(cl)),sort(unique(cl))),function(k) de_cluster_identity(s,k))
  x$cell_type <- vapply(x$cluster,function(k) ids[[k]]$cell_type,"")
  x$annotation_status <- vapply(x$cluster,function(k) ids[[k]]$status,"")
  x$cells_in_cluster <- as.integer(table(cl)[x$cluster])
  mk <- lapply(ids,function(i) de_panel_markers(s,i$panel))
  up <- x$avg_log2FC>0; g <- toupper(x$gene)
  core <- mapply(function(k,gg) gg %in% mk[[k]]$core,x$cluster,g); supp <- mapply(function(k,gg) gg %in% mk[[k]]$support,x$cluster,g)
  x$cell_type_marker <- ifelse(core&up,"Key marker (up)",ifelse(supp&up,"Supporting marker (up)",
                         ifelse((core|supp)&!up,"Panel marker, not up","")))
  x <- x[order(suppressWarnings(as.numeric(x$cluster)),x$cluster,-x$avg_log2FC,x$p_val),]
  x[,c("cluster","cell_type","annotation_status","gene","avg_log2FC","pct.1","pct.2","p_val","p_val_adj","cell_type_marker","cells_in_cluster")]
}

de_sheet_name <- function(k,cell_type,used) {
  nm <- cmp_xlsx_sheet(paste0("Cluster ",k,if(nzchar(cell_type) && cell_type!="Unassigned") paste0(" ",cell_type) else ""))
  nm <- substr(trimws(nm),1,31); base <- nm; i <- 2L
  while(tolower(nm) %in% tolower(used)) {nm <- paste0(substr(base,1,28),"_",i); i <- i+1L}
  nm
}

write_de_xlsx <- function(s,file,de=NULL) {
  if(!requireNamespace("openxlsx",quietly=TRUE)) stop("The Excel export needs the openxlsx package: install.packages('openxlsx')")
  if(is.null(de)) de <- de_all_genes(s)
  wb <- openxlsx::createWorkbook()
  hdr <- openxlsx::createStyle(textDecoration="bold",fgFill="#E7F0F2",border="bottom")
  key <- openxlsx::createStyle(fgFill="#D8F0E4"); sup <- openxlsx::createStyle(fgFill="#EEF7F2"); conf <- openxlsx::createStyle(fgFill="#FBEAEA")
  num <- openxlsx::createStyle(numFmt="0.000"); sci <- openxlsx::createStyle(numFmt="0.00E+00")
  put <- function(sheet,d) {
    openxlsx::addWorksheet(wb,sheet)
    openxlsx::writeData(wb,sheet,d,headerStyle=hdr,withFilter=TRUE)
    openxlsx::freezePane(wb,sheet,firstRow=TRUE)
    n <- nrow(d); if(!n) return(invisible())
    cols <- match(c("avg_log2FC","pct.1","pct.2"),names(d)); pc <- match(c("p_val","p_val_adj"),names(d))
    openxlsx::addStyle(wb,sheet,num,rows=2:(n+1),cols=cols,gridExpand=TRUE,stack=TRUE)
    openxlsx::addStyle(wb,sheet,sci,rows=2:(n+1),cols=pc,gridExpand=TRUE,stack=TRUE)
    for(z in list(list("Key marker (up)",key),list("Supporting marker (up)",sup),list("Panel marker, not up",conf))) {
      r <- which(d$cell_type_marker==z[[1]])+1L
      if(length(r)) openxlsx::addStyle(wb,sheet,z[[2]],rows=r,cols=seq_along(d),gridExpand=TRUE,stack=TRUE)
    }
    openxlsx::setColWidths(wb,sheet,cols=seq_along(d),widths=c(9,26,24,14,11,8,8,11,11,22,10)[seq_along(d)])
  }
  put("All clusters",de)
  used <- "All clusters"
  for(k in unique(de$cluster)) {
    d <- de[de$cluster==k,,drop=FALSE]; nm <- de_sheet_name(k,d$cell_type[1],used); used <- c(used,nm); put(nm,d)
  }
  about <- data.frame(item=c("Test","Genes","Comparison","Sorting","cell_type","annotation_status","cell_type_marker","Generated"),
    detail=c("Wilcoxon rank-sum (Seurat FindAllMarkers) on log-normalized expression; p_val_adj is Bonferroni over all genes.",
             "Every gene: no minimum detection (min.pct=0), fold-change (logfc.threshold=0), p-value or cell-count filter; up- and down-regulated.",
             "Each cluster against all other cells (pct.1 = fraction of cells in the cluster expressing the gene; pct.2 = all other cells).",
             "Within each cluster by avg_log2FC, highest first.",
             "Human-reviewed label if approved; otherwise the pending proposal or the top-ranked candidate (see annotation_status).",
             "Whether the cell type was approved by a researcher, proposed, or only top-ranked. Only human-reviewed labels are annotations.",
             "Genes from the identity panel of that cell type: 'Key marker (up)' = core panel gene with avg_log2FC > 0 (green); 'Supporting marker (up)' = supporting panel gene (light green); 'Panel marker, not up' = panel gene not upregulated (red, conflicting evidence).",
             paste("BERLIN-LogiQC,",format(Sys.time(),"%Y-%m-%d %H:%M"),"| cells:",ncol(s$object),"| clusters:",length(unique(de$cluster)),"| genes:",length(unique(de$gene)))))
  openxlsx::addWorksheet(wb,"About"); openxlsx::writeData(wb,"About",about,headerStyle=hdr); openxlsx::setColWidths(wb,"About",cols=1:2,widths=c(20,120))
  openxlsx::saveWorkbook(wb,file,overwrite=TRUE)
  invisible(de)
}
