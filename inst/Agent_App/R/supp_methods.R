# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Supplementary methods workbook (Report tab): every gene list that went into the analyses in this session's reports:
# QC gene patterns, cell-cycle genes, reference-mapping gates and identity panels, functional programs, TAM subtypes,
# UCell pathway scores, annotation gene evidence, marker dot plots, biological-findings themes, GSEA gene sets and
# leading edges, CellChat ligand-receptor pairs, cluster markers, subset rules and the genes in figures added to the report.
# Only gene lists and settings go into the file; no expression values or cell barcodes.

sm_measured <- function(s,genes) {genes <- unique(stats::na.omit(as.character(genes))); genes <- genes[nzchar(genes)]
  if(!length(genes)) return(character()); u <- rownames(s$object %||% s$raw)
  tryCatch(gene_resolve(genes,u),error=function(e) intersect(genes,u))}
sm_split <- function(x) {x <- unlist(strsplit(as.character(x),"[;,/]+")); x <- trimws(x); x[nzchar(x)]}
sm_row <- function(analysis,set,listed,s,used=NULL,source="",note="") {
  listed <- unique(as.character(listed)); used <- if(is.null(used)) sm_measured(s,listed) else unique(as.character(used))
  data.frame(analysis=analysis,gene_set=set,source=source,n_listed=length(listed),n_measured=length(used),
    genes_measured=paste(used,collapse=", "),genes_listed=paste(listed,collapse=", "),note=note,stringsAsFactors=FALSE)
}
sm_species <- function(s) tryCatch(lineage_species(s),error=function(e) "unknown")

# One row per gene set.
supp_gene_sets <- function(s) {
  need(s,"loaded"); out <- list(); add <- function(x) if(!is.null(x) && nrow(x)) out[[length(out)+1L]] <<- x
  obj <- s$object %||% s$raw; md <- obj[[]]; sp <- sm_species(s)
  # 1. QC gene patterns (as computed in R/qc.R)
  g <- rownames(s$raw %||% obj); G <- toupper(g)
  qc <- list("Mitochondrial (percent.mt)"=g[grepl("^MT-",G)],"Ribosomal (percent.ribo)"=g[grepl("^RP[SL][0-9]",G)],
    "Hemoglobin"=g[G %in% c("HBA1","HBA2","HBA-A1","HBA-A2","HBB","HBB-BS","HBB-BT","HBB-B1","HBB-B2","HBD","HBG1","HBG2","HBE1","HBZ")],
    "Dissociation / stress"=g[G %in% c("FOS","FOSB","JUN","JUNB","JUND","ATF3","DUSP1","HSPA1A","HSPA1B","HSP90AA1","IER2","IER3","EGR1","DNAJB1","BTG2")])
  for(k in names(qc)) add(sm_row("Quality control",k,qc[[k]],s,used=qc[[k]],source="Pattern match on gene symbols (^MT-, ^RP[SL][0-9], fixed lists)"))
  # 2. Cell cycle
  if(any(c("S.Score","G2M.Score") %in% names(md)) || !is.null(s$qc_diagnostics$cell_cycle)) {
    e <- new.env(parent=baseenv()); utils::data("cc.genes.updated.2019",package="Seurat",envir=e); db <- e$cc.genes.updated.2019
    src <- "Seurat cc.genes.updated.2019 (Tirosh et al. 2016), symbols converted to this species"
    add(sm_row("Cell-cycle scoring","S phase",db$s.genes,s,source=src)); add(sm_row("Cell-cycle scoring","G2/M phase",db$g2m.genes,s,source=src))
  }
  # 3. Functional programs
  if(!is.null(s$programs$genes)) {pr <- s$programs
    for(k in names(pr$genes)) {lab <- unname(pr$labels[k] %||% k); kb <- lineage_kb[lineage_kb$group==lab,,drop=FALSE]
      listed <- if(nrow(kb)) sm_split(kb[[if(identical(sp,"human")) "human" else "mouse"]][1]) else pr$genes[[k]]
      add(sm_row("Functional programs (functional_program column)",lab,listed,s,used=pr$genes[[k]],
        source=if(nrow(kb)) paste0("knowledge/lineage_gene_sets.csv (",kb$category[1],")") else "Custom program",note=paste("Scored with",pr$method %||% "UCell")))}}
  # 4. Macrophage (TAM) subtypes
  if(!is.null(s$tam$genes_listed)) for(k in names(s$tam$genes_listed)) {lab <- unname(s$tam$labels[k] %||% k)
    add(sm_row("Macrophage (TAM) subtypes",lab,s$tam$genes_listed[[k]],s,source=s$tam$reference %||% "",note=paste("Scored with",s$tam$method %||% "")))}
  # Sex-gene check
  if(!is.null(s$sex_check)) {sx <- s$sex_check; cv <- function(g) if(identical(sp,"mouse")) paste0(substr(g,1,1),tolower(substring(g,2))) else g
    add(sm_row("Sex-gene check","Female (X-inactivation)",cv(c("XIST","TSIX")),s,used=sx$genes$female,source="Xist / Tsix, raw counts",note="female-like = UMI >= 1 here and none of the Y genes"))
    add(sm_row("Sex-gene check","Male (Y chromosome)",cv(sex_gene_panel$male),s,used=sx$genes$male,source="Y-chromosome genes, raw counts",note="male-like = UMI >= 1 here and no Xist/Tsix"))}
  # 5. UCell pathway scores
  if(!is.null(s$ucell$table)) {tb <- s$ucell$table; L <- tryCatch(gsea_library(gsea_org(s)),error=function(e) NULL)
    for(i in seq_len(nrow(tb))) {col <- tb$column[i]; nm <- tb$gene_set[i]
      used <- s$ucell$genes[[col]]; listed <- s$ucell$listed[[col]] %||% (if(!is.null(L) && nm %in% names(L$sets)) L$sets[[nm]]) %||% used
      src <- if(!is.null(L) && nm %in% names(L$sets)) paste0("MSigDB gene-set library (",L$file %||% "knowledge/gsea",")") else "Custom gene set"
      note <- paste0("Metadata column ",col,"; ",tb$method[i]); if(is.null(listed)) note <- paste0(note,"; genes not recorded (scored with an earlier version; score again to record them)")
      add(sm_row("UCell pathway scores",nm,listed %||% character(),s,used=used %||% sm_measured(s,listed),source=src,note=note))}}
  # 6. Harmonized annotation: genes checked against each label
  ev <- s$cell_annotation$harmonized$gene_evidence$genes
  if(is.data.frame(ev) && nrow(ev)) {blk <- if("block" %in% names(ev)) ev$block else ev[[2]]
    for(b in unique(blk)) {gg <- ev$gene[blk==b]; kd <- if("kind" %in% names(ev)) unique(ev$kind[blk==b])[1] else ""
      add(sm_row("Harmonized annotation: genes that support each label",b,gg,s,source="Identity markers and program genes of the harmonized labels",note=kd))}}
  # 7. Marker dot heatmap and genes on UMAP
  dp <- s$berlin$dotplot; if(length(dp$genes)) add(sm_row("Marker dot heatmap","Genes shown",dp$genes,s,source=dp$source %||% "",
    note=if(length(dp$marker_of)) paste0("Marker of cluster: ",paste(names(dp$marker_of) %||% dp$genes,"=",dp$marker_of,collapse="; ")) else ""))
  if(length(s$feature$genes)) add(sm_row("Genes on UMAP (Expression plots)","Genes shown",s$feature$genes,s,source="Chosen by the user"))
  # 8. Biological findings themes (condition comparison)
  if(!is.null(s$condition$design) && exists("bf_themes")) for(k in names(bf_themes)) {th <- bf_themes[[k]]
    add(sm_row("Biological findings: themes checked between conditions",th$label,th$genes,s,source="BERLIN-LogiQC theme gene lists (R/bio_findings.R)",
      note=paste0("Matched GSEA pathways: /",th$gsea,"/; programs: /",th$prog,"/")))}
  # 9. GSEA gene sets tested
  if(length(s$gsea$results$sets)) {L <- tryCatch(gsea_library(gsea_org(s)),error=function(e) NULL)
    for(nm in s$gsea$results$sets) add(sm_row("GSEA (pre-ranked, per cell type)",nm,if(!is.null(L)) L$sets[[nm]] %||% character() else character(),s,
      source=paste0("MSigDB (",if(!is.null(L)) L$file else "gene-set library not found on this computer",")")))}
  # 10. Report figures: genes in their settings
  for(f in s$report_figs %||% list()) {gx <- regmatches(f$settings %||% "",regexpr("genes?: [^;]+",f$settings %||% ""))
    if(length(gx)) add(sm_row("Figures added to the report",paste0("Figure ",f$uid %||% f$id,": ",f$title),sm_split(sub("^genes?: ","",gx)),s,source="Chosen by the user"))}
  if(!length(out)) return(data.frame(analysis=character(),gene_set=character(),source=character(),n_listed=integer(),n_measured=integer(),
    genes_measured=character(),genes_listed=character(),note=character()))
  x <- do.call(rbind,out); rownames(x) <- NULL; x
}

# One row per gene and gene set.
supp_members <- function(gs) {
  if(!nrow(gs)) return(data.frame(analysis=character(),gene_set=character(),gene=character(),measured=logical()))
  do.call(rbind,lapply(seq_len(nrow(gs)),function(i) {l <- sm_split(gs$genes_listed[i]); m <- sm_split(gs$genes_measured[i]); g <- unique(c(m,l))
    if(!length(g)) return(NULL); data.frame(analysis=gs$analysis[i],gene_set=gs$gene_set[i],gene=g,measured=g %in% m,stringsAsFactors=FALSE)}))
}

supp_parameters <- function(s) {
  st <- tryCatch(flow_steps(s),error=function(e) list()); if(!length(st)) return(data.frame(step=character(),settings=character()))
  do.call(rbind,lapply(seq_along(st),function(i) {z <- st[[i]]
    data.frame(order=i,stage=z$stage %||% "",step=z$title %||% "",program=z$program %||% "",settings=paste(z$params %||% character(),collapse="; "),
      user_input=paste(z$inputs %||% character(),collapse="; "),stringsAsFactors=FALSE)}))
}

supp_extra_sheets <- function(s) {
  out <- list(); sp <- sm_species(s)
  # scFlowGate gates for the cell types tested
  run <- Filter(function(r) identical(r$method,"scFlowGate"),s$reference$runs %||% list())
  if(length(run) && sp %in% c("human","mouse")) {r <- run[[length(run)]]; g <- tryCatch(sfg_fun("fg_load_gates")(species=sp),error=function(e) NULL)
    if(!is.null(g)) {ct <- r$provenance$cell_types_tested; if(is.character(ct) && length(ct)) g <- g[g$cell_type %in% ct,,drop=FALSE]
      keep <- intersect(c("lineage","group","cell_type","marker","genes","expression","marker_kind","key_paper_doi"),names(g))
      out$scFlowGate_gates <- g[,keep,drop=FALSE]}}
  # identity marker panels used to rank candidate cell types
  if(!is.null(s$cell_annotation$ranking) && exists("ann_kb")) {spp <- if(identical(sp,"human")) "human" else "mouse"
    out$Identity_panels <- do.call(rbind,lapply(ann_kb$panels,function(p) {q <- p$species_panels[[spp]] %||% p$species_panels[[1]]
      data.frame(panel=p$label,lineage=p$lineage %||% "",core_markers=paste(sm_measured(s,unlist(q$core)),collapse=", "),
        support_markers=paste(sm_measured(s,unlist(q$support)),collapse=", "),listed_core=paste(unlist(q$core),collapse=", "),
        caution=p$caution %||% "",stringsAsFactors=FALSE)}))}
  # GSEA leading edges (FDR < 0.25)
  ga <- tryCatch(gsea_all(s),error=function(e) data.frame())
  if(nrow(ga)) {ga <- ga[is.finite(ga$FDR) & ga$FDR<0.25,,drop=FALSE]
    if(nrow(ga)) out$GSEA_leading_edge <- ga[order(ga$FDR,-abs(ga$NES)),intersect(c("cell_type","pathway","set_size","NES","pval","FDR","leading_edge_n","leading_edge"),names(ga)),drop=FALSE]}
  # CellChat significant ligand-receptor pairs
  if(!is.null(s$cellchat$all) && cc_available()) {lr <- tryCatch(cc_lr_table(s$cellchat$all),error=function(e) NULL)
    if(!is.null(lr) && nrow(lr)) out$CellChat_LR_pairs <- lr}
  # top cluster markers
  mk <- s$markers; if(is.data.frame(mk) && nrow(mk)) {mk <- mk[order(mk$cluster,-mk$avg_log2FC),,drop=FALSE]
    mk <- do.call(rbind,lapply(split(mk,mk$cluster),function(z) utils::head(z[z$avg_log2FC>0,,drop=FALSE],25)))
    out$Cluster_markers_top25 <- data.frame(cluster=as.character(mk$cluster),gene=mk$gene,avg_log2FC=round(mk$avg_log2FC,3),pct_in=mk$pct.1,pct_out=mk$pct.2,
      p_adj=signif(mk$p_val_adj,3),stringsAsFactors=FALSE)}
  # subset rules
  h <- s$subset$history; if(length(h)) out$Cell_subset_rules <- do.call(rbind,lapply(h,function(z) data.frame(rule=z$text %||% "",combine=z$combine %||% "",
    mode=z$mode %||% "",cells_before=z$n_before %||% NA,cells_kept=z$n_kept %||% NA,stringsAsFactors=FALSE)))
  out
}

write_supp_methods_xlsx <- function(s,file) {
  need(s,"loaded"); gs <- supp_gene_sets(s); mem <- supp_members(gs); par <- supp_parameters(s); ex <- supp_extra_sheets(s)
  obj <- s$object %||% s$raw
  readme <- data.frame(Item=c("Title","Dataset","Species","Cells x genes","Expression assay","Created","Sheets",names(ex) %||% character(),"Note"),
    Value=c("Supplementary methods: gene lists and settings used in the analysis",s$upload_name %||% s$source %||% "dataset",sm_species(s),
      paste0(ncol(obj)," x ",nrow(obj)),tryCatch(expr_assay_label(s),error=function(e) "RNA"),format(Sys.time(),"%Y-%m-%d %H:%M %Z"),
      paste0("Gene_sets: one row per gene set (genes listed in the source and genes measured in this dataset); Gene_set_members: one row per gene; ",
        "Parameters: each analysis step with its settings",if(length(ex)) "; then the sheets below" else ""),
      vapply(names(ex),function(k) switch(k,scFlowGate_gates="scFlowGate flow-cytometry gates (marker, genes, + / - expression) for the cell types tested",
        Identity_panels="Cell-identity marker panels used to rank candidate cell types",GSEA_leading_edge="GSEA pathways with FDR < 0.25 and their leading-edge genes",
        CellChat_LR_pairs="Significant CellChat ligand-receptor pairs (p < 0.05) between annotated cell types",Cluster_markers_top25="Top 25 up-regulated markers per cluster",
        Cell_subset_rules="Rules used to subset cells before the analysis",k),""),
      "Only gene lists and settings are included; no expression values or cell barcodes. 'Measured' means the gene is in this dataset; scores use measured genes only."),
    stringsAsFactors=FALSE)
  wb <- openxlsx::createWorkbook(); hs <- openxlsx::createStyle(textDecoration="bold",fgFill="#E8EEF2",border="bottom")
  put <- function(name,d,widths=NULL) {openxlsx::addWorksheet(wb,name); if(!nrow(d)) d <- data.frame(Status="Not run in this session.")
    openxlsx::writeData(wb,name,d,headerStyle=hs); openxlsx::freezePane(wb,name,firstRow=TRUE)
    openxlsx::setColWidths(wb,name,seq_len(ncol(d)),widths %||% pmin(60,pmax(10,mapply(function(v,h) max(nchar(c(h,utils::head(as.character(v),200))),na.rm=TRUE),d,names(d))+2)))
    if(nrow(d)>1) openxlsx::addFilter(wb,name,rows=1,cols=seq_len(ncol(d)))}
  put("README",readme,c(22,120)); put("Gene_sets",gs); put("Gene_set_members",mem); put("Parameters",par)
  for(k in names(ex)) put(substr(k,1,31),ex[[k]])
  openxlsx::saveWorkbook(wb,file,overwrite=TRUE); invisible(file)
}
