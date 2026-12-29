# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Shared analysis engine. All analysis functions return a new session state.
new_state <- function() list(object=NULL, raw=NULL, stage="empty", source=NULL,
  qc=NULL, qc_config=list(group_field="",preparation="unknown",data_kind="unknown",doublet_rate=0),
  qc_diagnostics=NULL,qc_preview=NULL,qc_applied=NULL,qc_doublets=NULL,qc_post=NULL, markers=NULL, feature=NULL, connectivity=NULL, annotation=NULL,
  audit=list(), revision=0L, narrative=NULL,qc_narrative=NULL,playbook=pb_default(),cell_annotation=ann_default(),reference=ref_default(),berlin=be_default(),condition=cmp_default(),
  agent=list(steps=list(),requests=list(),memory_start=1L))
stages <- c("empty","loaded","filtered","normalized","embedded","clustered")
at_least <- function(s, stage) match(s$stage, stages) >= match(stage, stages)
need <- function(s, stage) if (!at_least(s,stage)) stop("Required workflow stage: ",stage, call.=FALSE)
seed <- 42L
get_counts <- function(s) SeuratObject::LayerData(s$object, assay="RNA", layer="counts")
# Named choices for a menu; empty when there are none (setNames on an empty vector with a pasted prefix fails).
labelled <- function(x,labels) if(!length(x)) character() else setNames(x,labels)
# Columns written by the functional-program step; stale once clusters change.
prog_cols_pattern <- "^prog_|^functional_program|^final_cell_type|^final_identity_program|^tam_|^harmonized_"
# all_levels=FALSE keeps the per-resolution annotation columns (..._res_0.5), which stay valid when only the active level changes.
strip_program_cols <- function(obj,all_levels=TRUE) {k <- grep(prog_cols_pattern,names(obj[[]]),value=TRUE)
  if(!all_levels) k <- k[!grepl("_res_[0-9.]+$",k)]; for(x in k) obj[[x]] <- NULL; obj}
# Expression values for markers, dot heatmaps, violins and per-cluster FindMarkers: the RNA assay (log-normalized, default)
# or the SCT assay (VST-corrected; prepared with PrepSCTFindMarkers when SCTransform ran per batch). Pseudobulk always uses raw RNA counts.
expr_assay <- function(s) if(identical(s$expr_values,"SCT") && !is.null(s$object) && "SCT" %in% SeuratObject::Assays(s$object)) "SCT" else "RNA"
expr_genes <- function(s) rownames(s$object[[expr_assay(s)]])   # genes measured in the chosen assay (SCT drops very rare genes)
expr_assay_label <- function(a) if(identical(a,"SCT")) "SCT assay (VST-corrected)" else "RNA assay (log-normalized)"
set_expression_values <- function(s,values) {
  if(!values %in% c("RNA","SCT")) stop("Expression values must be RNA or SCT.")
  if(identical(values,"SCT") && !(at_least(s,"normalized") && "SCT" %in% SeuratObject::Assays(s$object))) stop("SCT values need SCTransform normalization (step 3).")
  s$expr_values <- values; s
}
mt_genes <- function(x, pattern="^(MT-|mt-)") grep(pattern, rownames(x), value=TRUE)
qc_summary <- function(obj) {
  m <- obj[[]]
  list(cells=ncol(obj), genes=nrow(obj),
       median_umis=round(median(m$nCount_RNA),1),
       median_features=round(median(m$nFeature_RNA),1),
       median_mt=if(!length(mt_genes(obj))) NA_real_ else round(median(m$percent.mt,na.rm=TRUE),2),
       features_p05_p95=unname(round(quantile(m$nFeature_RNA,c(.05,.95)),1)),
       umis_p05_p95=unname(round(quantile(m$nCount_RNA,c(.05,.95)),1)),
       mt_p05_p95=if(!length(mt_genes(obj))) c(NA_real_,NA_real_) else unname(round(quantile(m$percent.mt,c(.05,.95),na.rm=TRUE),2)),
       mt_detected=length(mt_genes(obj)))
}
format_markers <- function(x, limit=8L) {
  if (is.null(x) || !nrow(x)) return(list())
  fc <- intersect(c("avg_log2FC","avg_logFC"), names(x))[1]
  if (is.na(fc)) return(list())
  lapply(split(x,x$cluster), function(z) {
    z <- head(z[order(-z[[fc]]),,drop=FALSE],limit)
    lapply(seq_len(nrow(z)), function(i) list(gene=as.character(z$gene[i]),
        logFC=round(z[[fc]][i],3), pct_in=round(z$pct.1[i],3),
        pct_out=round(z$pct.2[i],3), adjusted_p=z$p_val_adj[i]))
  })
}
aggregate_context <- function(s) {
  if (s$stage=="empty") return(list(stage="empty"))
  out <- list(stage=s$stage, revision=s$revision, qc=qc_summary(s$object))
  if (!is.null(s$imported)) out$imported <- list(cluster_col=s$imported$cluster_col,annotation_cols=s$imported$annotation_cols,reductions=s$imported$reductions,
    note="Embeddings, clusters and annotations were imported from a processed Seurat object; QC, normalization and clustering were not rerun.",
    quick_qc_flagged=if(!is.null(s$imported$qc)) s$imported$qc$flagged else NULL)
  if (!is.null(s$subset)) out$subset <- list(rule=s$subset$text,cells_kept=s$subset$n_kept,cells_full=s$subset$n_full)
  if (!is.null(s$qc)) out$filter <- s$qc
  if (at_least(s,"normalized") && exists("norm_label",mode="function")) out$normalization <- norm_label(s$norm)
  if (at_least(s,"normalized") && length(s$norm$warnings)) out$normalization_warnings <- s$norm$warnings
  if (s$stage=="filtered" && exists("integration_batch_fields",mode="function")) out$normalization_options <- list(methods=names(norm_methods),
      batch_columns=integration_batch_fields(s),suggested_batch=integration_default_batch(s),integration_methods=names(integration_methods()),
      regress_choices=head(norm_regress_choices(s),60),protected_condition=norm_protected(s))
  if (!is.null(s$integration) && exists("integration_summary",mode="function")) out$integration <- integration_summary(s)
  if (!is.null(s$survey) && exists("survey_context",mode="function")) out$survey <- survey_context(s)
  if (exists("qc_agent_summary",mode="function")) out$qc_workbench <- qc_agent_summary(s)
  if (exists("pb_agent_summary",mode="function")) out$playbook <- pb_agent_summary(s)
  if (at_least(s,"embedded")) out$pcs <- ncol(Seurat::Embeddings(s$object,"pca"))
  if (at_least(s,"clustered")) out$clusters <- as.list(table(as.character(s$object$seurat_clusters)))
  if (!is.null(s$markers)) out$top_markers <- format_markers(s$markers)
  if (at_least(s,"normalized")) out$expression_values <- expr_assay_label(expr_assay(s))
  if (!is.null(s$clustering) && exists("cl_agent_summary",mode="function")) out$clustering_levels <- cl_agent_summary(s)
  if (!is.null(s$programs) && exists("prog_summary",mode="function")) out$functional_programs <- prog_summary(s)
  if (!is.null(s$sex_check) && exists("sex_check_summary",mode="function")) out$sex_check <- sex_check_summary(s)
  if (!is.null(s$tam) && exists("tam_summary",mode="function")) out$macrophage_subtypes <- tam_summary(s)
  out$cell_annotation <- ann_agent_summary(s)
  out$reference_mapping <- ref_agent_summary(s)
  out$berlin <- be_summary(s)
  if (exists("cmp_agent_summary",mode="function")) out$condition_comparison <- tryCatch(cmp_agent_summary(s),error=function(e) NULL)
  if (!is.null(s$feature)) out$feature <- s$feature$summary
  if (!is.null(s$connectivity)) out$connectivity <- list(method=s$connectivity$method,
    top=head(s$connectivity$table, 12), caveat=s$connectivity$caveat)
  out
}
clear_downstream <- function(s,keep_cycle=FALSE,keep_df=FALSE,keep_tsne=FALSE) {
  old<-s$berlin
  s <- ann_invalidate(s,"Upstream analysis changed")
  s <- be_invalidate(s)
  if(keep_cycle) s$berlin$cycle<-old$cycle
  if(keep_df) s$berlin$df<-old$df
  if(keep_tsne) s$berlin$tsne<-old$tsne
  s$markers <- s$feature <- s$connectivity <- s$annotation <- s$narrative <- s$qc_narrative <- s$qc_post <- NULL
  s$integration <- NULL   # compared against the previous clustering; stale once upstream changes
  s$clustering <- NULL
  s$programs <- NULL
  s$tam <- NULL
  # Condition comparison results depend on clusters; groupings built on clusters or identities go too.
  if(!is.null(s$condition)) {s$condition$diffexp <- s$condition$composition <- NULL
    s$condition$groupings <- Filter(function(g) !g$source %in% c("cluster","identity") && !startsWith(g$source,"level:"),s$condition$groupings)}
  s
}
# Cell-cycle scores (S, G2M, phase, S - G2M) on log-normalized RNA, for regression at normalization.
# Re-scored on the filtered, log-normalized cells before SCTransform (same method as the QC estimate in R/cell_cycle.R).
norm_score_cell_cycle <- function(s,obj) {o <- cc_score_object(obj,seed); attr(o,"cc_genes") <- NULL; o}
validate_counts <- function(x) {
  if (!is.matrix(x) && !inherits(x,"Matrix")) stop("Supply a numeric genes-by-cells matrix.")
  if (nrow(x)<20 || ncol(x)<30) stop("At least 20 genes and 30 cells are needed.")
  if (is.null(rownames(x)) || is.null(colnames(x)) ||
      anyNA(rownames(x)) || anyNA(colnames(x)) ||
      any(!nzchar(rownames(x))) || any(!nzchar(colnames(x))) ||
      anyDuplicated(rownames(x)) || anyDuplicated(colnames(x)))
    stop("Gene and cell names must be present and unique.")
  x <- methods::as(Matrix::Matrix(x,sparse=TRUE),"dgCMatrix")
  if (any(!is.finite(x@x)) || any(x@x<0) || any(abs(x@x-round(x@x))>1e-6))
    stop("Expected nonnegative integer raw UMI counts, not normalized expression.")
  x
}
# Metadata columns left by an earlier analysis of the same cells (e.g. a subset of a processed object): clusters, embedding
# coordinates, integration/Harmony, cell-type annotation, module/program scores, doublet calls and cell-cycle scores.
# A fresh analysis removes them at load (Step 1 checkbox, on by default) so they cannot be confused with the new results.
# Sample, condition, treatment, genotype, donor and other design columns are kept.
prev_analysis_patterns <- c(
  clustering="^seurat_clusters$|_snn_res\\.|_nn_res\\.|(^|[._])clusters?($|[._])|^cluster|leiden|louvain|^ident$|^active\\.ident$",
  embedding="^(umap|tsne|pca|pc|harmony|diffmap|phate|fdl|lsi|mnn|scvi)[._]?[0-9]+$|^(umap|tsne)[._](x|y)$",
  integration="harmony|integrat|batch[._]?correct",
  annotation="annotation|cell[._]?type|celltype|label|^predicted|singler|scgate|azimuth|scflowgate|^sfg_|^identity|^final_|[._](main|fine)$|immgen|mouserna|hpca|blueprint|monaco|novershtern|^dice",
  scores="^sex_(call|xist_umi|y_umi)$|^prog_|^BERLIN_|^UCell_|_UCell$|^tam_|^slingshot_|functional_program|harmonized|[._]score[0-9]*$",
  doublets="pANN|DF\\.classification|scDblFinder|doublet",
  cell_cycle="^Phase$|S\\.Score|G2M\\.Score|CC\\.Difference|Proliferation")
prev_analysis_cols <- function(meta) {
  if(is.null(meta) || !ncol(meta)) return(character())
  n <- names(meta); keep <- c("orig.ident","nCount_RNA","nFeature_RNA","percent.mt")
  hit <- Reduce(`|`,lapply(prev_analysis_patterns,function(p) grepl(p,n,ignore.case=TRUE)))
  setdiff(n[hit],keep)
}
prev_analysis_groups <- function(cols) {g <- vapply(cols,function(k) names(prev_analysis_patterns)[which(vapply(prev_analysis_patterns,function(p) grepl(p,k,ignore.case=TRUE),TRUE))[1]],"")
  split(cols,factor(g,levels=names(prev_analysis_patterns)),drop=TRUE)}
make_object <- function(counts, meta=NULL) {
  obj <- Seurat::CreateSeuratObject(counts=validate_counts(counts), min.cells=0, min.features=0)
  if (!is.null(meta)) {
    if (!all(colnames(obj) %in% rownames(meta))) stop("Metadata rows must match count matrix cell names.")
    meta <- meta[colnames(obj),,drop=FALSE]
    if ("orig.ident" %in% names(meta) && !"input_orig_ident" %in% names(meta)) meta$input_orig_ident <- meta$orig.ident
    drop <- c("nCount_RNA","nFeature_RNA","percent.mt","seurat_clusters","orig.ident","S.Score","G2M.Score","Phase","Proliferation.Score","CC.Difference",grep(prog_cols_pattern,names(meta),value=TRUE),grep("^BERLIN_",names(meta),value=TRUE),"cluster_label","annotation_state","annotation_status",
              grep("^(RNA|SCT|integrated)_snn_res\\.|^cluster_res_",names(meta),value=TRUE))
    meta <- meta[,setdiff(names(meta),drop),drop=FALSE]
    if(ncol(meta)) obj <- Seurat::AddMetaData(obj, metadata=meta)
  }
  obj$percent.mt <- if (length(mt_genes(obj))) Seurat::PercentageFeatureSet(obj,features=mt_genes(obj)) else rep(NA_real_,ncol(obj))
  obj$percent.mt[obj$nCount_RNA==0] <- NA_real_
  obj
}
load_counts <- function(s, counts, source="uploaded counts", meta=NULL) {
  obj <- make_object(counts,meta)
  ns <- new_state()
  ns$raw <- ns$object <- obj
  ns$stage <- "loaded"
  ns$source <- source
  ns$audit <- s$audit
  # Keep the full agent decision record; earlier requests about a previous dataset are not replayed to the model.
  if(!is.null(s$agent)) {ns$agent <- s$agent; ns$agent$memory_start <- length(s$agent$requests)+1L}
  ns$revision <- s$revision
  ns
}
# A data file opened in place from this computer (the app runs locally): check it and describe it like an upload.
local_file_spec <- function(path) {
  path <- trimws(gsub('^["\']|["\']$',"",trimws(path %||% "")))
  if(!nzchar(path)) stop("Paste the full path of a file on this computer.")
  path <- normalizePath(path.expand(path),mustWork=FALSE)
  if(!file.exists(path)) stop("File not found: ",path)
  if(dir.exists(path)) stop("That is a folder; give the path of the file itself (.rds, .h5, .csv, .tsv, .txt or .gz).")
  if(!grepl("\\.(rds|h5|csv|tsv|txt|gz)$",tolower(path))) stop("Unsupported file type: use .rds, .h5, .csv, .tsv, .txt or .gz.")
  if(file.access(path,4)!=0) stop("This file cannot be read (check its permissions): ",path)
  list(name=basename(path),datapath=path,size=file.size(path),local=TRUE)
}
format_bytes <- function(b) {b <- as.numeric(b); if(!is.finite(b)) return("size unknown"); u <- c("B","KB","MB","GB","TB"); k <- max(0,min(4,floor(log(max(b,1),1024)))); sprintf("%.1f %s",b/1024^k,u[k+1])}
read_input <- function(file) {
  nm <- tolower(file$name)
  p <- file$datapath
  if (grepl("\\.rds$",nm)) {
    x <- readRDS(p)
    if (inherits(x,"Seurat")) {
      if (!"RNA" %in% names(x@assays)) stop("Seurat RDS needs a raw RNA assay.")
      if (length(grep("^counts",SeuratObject::Layers(x[["RNA"]]))) != 1 ||
          !("counts" %in% SeuratObject::Layers(x[["RNA"]])))
        stop("RNA assay needs one joined counts layer. JoinLayers first.")
      return(list(counts=SeuratObject::LayerData(x,assay="RNA",layer="counts"),meta=x[[]]))
    }
    return(list(counts=x,meta=NULL))
  }
  if(grepl("\\.h5$",nm)) {
    if (!requireNamespace("hdf5r",quietly=TRUE)) stop("Install hdf5r to read 10x H5.")
    x <- Seurat::Read10X_h5(p)
    if (is.list(x)) x <- x[["Gene Expression"]]
    if (is.null(x)) stop("No Gene Expression matrix in this H5 file.")
    return(list(counts=x,meta=NULL))
  }
  if (!grepl("\\.(csv|tsv|txt)(\\.gz)?$",nm)) stop("Unsupported input extension.")
  sep <- if (grepl("\\.csv(\\.gz)?$",nm)) "," else "\t"
  con <- if (grepl("\\.gz$",nm)) gzfile(p,"rt") else base::file(p,"rt")
  on.exit(close(con))
  x <- read.table(con,header=TRUE,sep=sep,row.names=1,check.names=FALSE,quote="\"",comment.char="")
  if (!all(vapply(x,is.numeric,logical(1)))) stop("All count columns must be numeric.")
  list(counts=as.matrix(x),meta=NULL)
}
demo_data <- function() {
  set.seed(seed)
  programs <- list(T=c("CD3D","CD3E","TRAC","IL7R","CCR7","LTB","CD4","LCK"),
    NK=c("NKG7","GNLY","PRF1","GZMB","KLRD1","IFNG","CCL5","XCL1"),
    B=c("MS4A1","CD79A","CD74","HLA-DRA","CD37","CD19","CD40","HLA-DPB1"),
    Mono=c("LYZ","LST1","FCGR3A","S100A8","S100A9","CD14","CTSS","IL1B"))
  lig <- c("CXCL10","CXCR3","CCL5","CCR5","IFNG","IFNGR1","IL7","IL7R","CD40LG","CD40","CXCL12","CXCR4","TNF","TNFRSF1A")
  genes <- unique(c(unlist(programs),lig,paste0("MT-",c("CO1","CO2","ND1","ATP6")),
                   paste0("GENE",seq_len(380))))
  labels <- rep(names(programs),each=100)
  mat <- matrix(rpois(length(genes)*length(labels),lambda=0.16),nrow=length(genes),
                dimnames=list(genes,paste0("demo_",seq_along(labels))))
  for (type in names(programs)) {
    ii <- match(programs[[type]],genes); jj <- which(labels==type)
    mat[ii,jj] <- mat[ii,jj]+matrix(rpois(length(ii)*length(jj),7),nrow=length(ii))
    # Additional unlabelled correlated features make the example clusterable.
    idx <- match(paste0("GENE",seq((match(type,names(programs))-1)*24+1,match(type,names(programs))*24)),genes)
    mat[idx,jj] <- mat[idx,jj]+matrix(rpois(length(idx)*length(jj),2.4),nrow=length(idx))
  }
  mat["CXCR3",labels=="T"] <- mat["CXCR3",labels=="T"]+rpois(sum(labels=="T"),3)
  mat["CCR5",labels=="NK"] <- mat["CCR5",labels=="NK"]+rpois(sum(labels=="NK"),4)
  mat["CXCL10",labels=="Mono"] <- mat["CXCL10",labels=="Mono"]+rpois(sum(labels=="Mono"),4)
  meta <- data.frame(sample_id=rep(c("demo_A","demo_B"),length.out=ncol(mat)),
                     simulated_truth=labels,row.names=colnames(mat))
  list(counts=mat,meta=meta)
}
# Metadata cannot overwrite computed QC/cluster fields. Match by explicit cell barcode.
attach_metadata <- function(s, path) {
  need(s,"loaded")
  m <- read.csv(path,check.names=FALSE,stringsAsFactors=FALSE)
  if (!"cell" %in% names(m) || anyDuplicated(m$cell) || anyNA(m$cell)) stop("Metadata CSV needs unique cell column.")
  if(!all(colnames(s$raw) %in% m$cell)) stop("Metadata must contain every original cell barcode.")
  rownames(m) <- m$cell
  m$cell <- NULL
  if(!ncol(m)) stop("No metadata fields besides cell.")
  if(any(names(m) %in% c("nCount_RNA","nFeature_RNA","percent.mt","seurat_clusters","orig.ident","cluster_label","annotation_state","annotation_status")) ||
     any(grepl("^(RNA|SCT|integrated)_snn_res\\.",names(m)))) stop("Metadata contains reserved computed fields.")
  s$raw <- Seurat::AddMetaData(s$raw,m[colnames(s$raw),,drop=FALSE])
  s$object <- Seurat::AddMetaData(s$object,m[colnames(s$object),,drop=FALSE])
  s$qc_diagnostics <- s$qc_preview <- s$qc_doublets <- s$qc_post <- NULL
  s <- ann_invalidate(s,"Metadata changed",reconfirm=TRUE)
  s
}
normalize_cells <- function(s,nfeatures,scale_factor,method="sct",batch_field="none",integration="cca",regress="none",harmony_vars="none") {
  need(s,"filtered")
  if(is.null(batch_field) || !nzchar(batch_field)) batch_field <- "none"
  norm_validate(s,method,batch_field,integration)
  regress <- norm_parse_vars(regress); harmony_vars <- setdiff(norm_parse_vars(harmony_vars),batch_field)
  bad <- setdiff(regress,norm_regress_choices(s)); if(length(bad)) stop(paste0("Cannot regress out '",bad[1],"': choose cell-cycle scores, a QC metric or a metadata column without missing values."))
  if(length(harmony_vars)) {if(!identical(integration,"harmony") || identical(batch_field,"none")) stop("Extra correction factors need Harmony integration with a batch column (step 3).")
    badh <- setdiff(harmony_vars,integration_batch_fields(s)); if(length(badh)) stop(paste0("Cannot correct for '",badh[1],"' with Harmony: choose a categorical metadata column with 2-60 groups."))}
  # Rebuild from filtered counts so old reductions/graphs never survive re-normalization.
  counts <- get_counts(s)
  obj <- make_object(counts,s$object[[]])
  set.seed(seed)
  # Log-normalized RNA is always computed: markers, annotation and expression plots use it.
  obj <- Seurat::NormalizeData(obj,normalization.method="LogNormalize",scale.factor=scale_factor,verbose=FALSE)
  obj <- Seurat::FindVariableFeatures(obj,selection.method="vst",nfeatures=min(nfeatures,nrow(obj)-1),verbose=FALSE)
  if(length(Seurat::VariableFeatures(obj))<10) stop("Too few variable genes.")
  # Cell-cycle scores are always recomputed on the filtered cells (kept as metadata); they are required only when regressed.
  obj <- if(any(norm_cc_terms %in% regress)) norm_score_cell_cycle(s,obj) else tryCatch(norm_score_cell_cycle(s,obj),error=function(e) obj)
  obj <- Seurat::ScaleData(obj,features=Seurat::VariableFeatures(obj),vars.to.regress=if(length(regress)) regress else NULL,verbose=FALSE)
  if(method=="sct") {
    # SCTransform per batch when integrating (one model per batch), else one model; PCA and integration use it.
    tmp <- Seurat::CreateSeuratObject(counts=counts,min.cells=0,min.features=0)
    if(length(regress)) tmp <- Seurat::AddMetaData(tmp,obj[[regress]])
    if(!identical(batch_field,"none")) tmp[["RNA"]] <- split(tmp[["RNA"]],f=as.character(obj[[batch_field]][,1]))
    tmp <- suppressWarnings(Seurat::SCTransform(tmp,vst.flavor="v2",variable.features.n=min(nfeatures,nrow(obj)-1),seed.use=seed,
      vars.to.regress=if(length(regress)) regress else NULL,verbose=FALSE))
    obj[["SCT"]] <- tmp[["SCT"]]; rm(tmp)
    # Several SCT models (one per batch): make corrected values comparable across batches for markers and plots.
    sct_prepared <- FALSE
    if(length(slot(obj[["SCT"]],"SCTModel.list"))>1) {
      p <- tryCatch(suppressWarnings(Seurat::PrepSCTFindMarkers(obj,assay="SCT",verbose=FALSE)),error=function(e) NULL)
      if(!is.null(p)) {obj <- p; sct_prepared <- TRUE}}
    Seurat::DefaultAssay(obj) <- "RNA"
  }
  s <- clear_downstream(s,keep_df=TRUE); s$object <- obj; s$stage <- "normalized"
  s$norm <- list(method=method,batch_field=batch_field,integration=if(identical(batch_field,"none")) "none" else integration,
                 nfeatures=nfeatures,scale_factor=scale_factor,regress=regress,harmony_vars=harmony_vars,
                 warnings=norm_covariate_warnings(s,regress,harmony_vars),
                 sct_prepared=if(method=="sct") sct_prepared else NA)
  if(any(norm_cc_terms %in% regress)) s$berlin$cycle <- list(table=as.data.frame(table(cluster=rep("all",ncol(obj)),phase=obj$Phase)),
    caveat="Seurat cell-cycle scores computed at normalization for regression.")
  s
}
embed_cells <- function(s,npcs) {
  need(s,"normalized")
  # Use normalized object; explicitly drop old clustering-related metadata/reductions via rebuild not needed:
  # re-embedding invalidates derived state, and re-clustering overwrites Seurat identities.
  obj <- s$object
  for (nm in names(obj@reductions)) obj[[nm]] <- NULL
  for (nm in names(obj@graphs)) obj[[nm]] <- NULL
  for (nm in names(obj@neighbors)) obj[[nm]] <- NULL
  for (nm in intersect(c("seurat_clusters","cluster_label","annotation_state","annotation_status",grep("^(RNA|SCT|integrated)_snn_res\\.",names(obj[[]]),value=TRUE)),names(obj[[]]))) obj[[nm]] <- NULL
  obj <- SeuratObject::`Idents<-`(obj,value="orig.ident")
  sct <- "SCT" %in% SeuratObject::Assays(obj)
  vf <- if(sct) Seurat::VariableFeatures(obj[["SCT"]]) else Seurat::VariableFeatures(obj)
  n <- min(npcs,ncol(obj)-2,length(vf)-2)
  if(n<3) stop("Insufficient cells/features for PCA.")
  set.seed(seed)
  obj <- Seurat::RunPCA(obj,assay=if(sct) "SCT" else "RNA",features=vf,npcs=n,seed.use=seed,verbose=FALSE)
  b <- s$norm$batch_field %||% "none"
  if(sct && !identical(b,"none")) obj <- integrate_reduction(obj,as.character(obj[[b]][,1]),s$norm$integration,s$norm$harmony_vars %||% character())
  Seurat::DefaultAssay(obj) <- "RNA"
  s <- clear_downstream(s,keep_cycle=TRUE,keep_df=TRUE); s$object <- obj; s$stage <- "embedded"; s
}
cluster_cells <- function(s,dims,resolution,k,levels="0.2,0.5,1.0,2.0") {
  lv <- sort(unique(c(cl_parse_levels(levels),round(resolution,3))))
  need(s,"embedded")
  obj <- s$object
  red <- if("integrated" %in% names(obj@reductions)) "integrated" else "pca"
  n <- min(dims,ncol(Seurat::Embeddings(obj,red)))
  if(n<2) stop("At least two PCs are required.")
  k <- min(k,ncol(obj)-1)
  set.seed(seed)
  if(red=="integrated") {
    # Unintegrated clustering of the same SCT PCA, kept only for the integration check.
    q <- Seurat::FindNeighbors(obj,reduction="pca",dims=seq_len(min(n,ncol(Seurat::Embeddings(obj,"pca")))),k.param=k,graph.name=c("unint_nn","unint_snn"),verbose=FALSE)
    q <- Seurat::FindClusters(q,graph.name="unint_snn",resolution=resolution,random.seed=seed,verbose=FALSE)
    q <- Seurat::RunUMAP(q,reduction="pca",dims=seq_len(min(n,ncol(Seurat::Embeddings(obj,"pca")))),n.neighbors=k,seed.use=seed,verbose=FALSE)
    before_cl <- as.character(q$seurat_clusters); umap_before <- Seurat::Embeddings(q,"umap"); rm(q)
  }
  # Graph named RNA_snn whichever space built it, so later steps (resolution sweep) find it.
  obj <- Seurat::FindNeighbors(obj,reduction=red,dims=seq_len(n),k.param=k,graph.name=c("RNA_nn","RNA_snn"),verbose=FALSE)
  obj <- Seurat::FindClusters(obj,graph.name="RNA_snn",resolution=resolution,random.seed=seed,verbose=FALSE)
  obj <- Seurat::RunUMAP(obj,reduction=red,dims=seq_len(n),n.neighbors=k,seed.use=seed,verbose=FALSE)
  # Keep every resolution level; the requested resolution is the active one.
  lvl <- cl_build_levels(obj,lv,round(resolution,3),red,n); obj <- lvl$obj
  for(nm in intersect(c("cluster_label","annotation_state","annotation_status"),names(obj[[]]))) obj[[nm]] <- NULL
  obj <- strip_program_cols(obj)
  s <- clear_downstream(s,keep_cycle=TRUE,keep_df=TRUE,keep_tsne=TRUE); s$object <- obj; s$stage <- "clustered"
  if(red=="integrated") s$integration <- integration_check(s,obj,before_cl,umap_before)
  s$clustering <- lvl$info
  if(!is.null(s$berlin$cycle)) s$berlin$cycle$table<-as.data.frame(table(cluster=as.character(obj$seurat_clusters),phase=obj$Phase))
  s
}
find_markers <- function(s,min_pct,logfc,max_cells) {
  need(s,"clustered")
  if(length(unique(s$object$seurat_clusters))<2) stop("Need at least two clusters for marker discovery.")
  set.seed(seed)
  a <- expr_assay(s)
  x <- Seurat::FindAllMarkers(s$object,assay=a,recorrect_umi=FALSE,only.pos=TRUE,min.pct=min_pct,logfc.threshold=logfc,
       max.cells.per.ident=max_cells,random.seed=seed,return.thresh=0.05,verbose=FALSE)
  s <- ann_invalidate(s,"Cluster markers recomputed")
  s$berlin$overlap <- NULL
  attr(x,"assay") <- a; s$markers <- x; s$narrative <- NULL; s
}
feature_gene <- function(s, gene) {
  need(s,"normalized")
  # Genes are literal validated identifiers, not executable R. One or several (comma separated, up to 9).
  genes <- unique(trimws(strsplit(paste(gene,collapse=","),",",fixed=TRUE)[[1]])); genes <- genes[nzchar(genes)]
  if(!length(genes)) stop("Gene not present. Use exact gene symbol.")
  if(length(genes)>9) stop("Choose at most 9 genes at a time.")
  u <- expr_genes(s); m <- gene_map(genes,u)
  # Same symbol in another case, or the human/mouse ortholog, is used automatically (e.g. CD8A -> Cd8a, HLA-DRA -> H2-Ea).
  if(any(is.na(m$gene))) stop(paste0("Gene not present. Use exact gene symbol: ",paste(m$query[is.na(m$gene)],collapse=", ")))
  conv <- m[m$how!="exact",,drop=FALSE]; genes <- unique(m$gene)
  x <- SeuratObject::LayerData(s$object,assay=expr_assay(s),layer="data")[genes,,drop=FALSE]
  groups <- if(at_least(s,"clustered")) as.character(s$object$seurat_clusters) else rep("all",ncol(x))
  tab <- do.call(rbind,lapply(genes,function(g) {v<-as.numeric(x[g,]); do.call(rbind,lapply(split(v,groups),function(a)
    data.frame(mean=round(mean(a),3),pct_detected=round(mean(a>0)*100,1))))|> (\(d) data.frame(gene=g,cluster=rownames(d),d,row.names=NULL))()}))
  z <- lapply(setNames(genes,genes),function(g) {d<-tab[tab$gene==g,]; setNames(lapply(seq_len(nrow(d)),function(i) list(mean=d$mean[i],pct_detected=d$pct_detected[i])),d$cluster)})
  s$feature <- list(gene=genes[1],genes=genes,table=tab,assay=expr_assay(s),note=if(nrow(conv)) gene_map_note(conv) else NULL,
    summary=if(length(genes)==1) list(gene=genes,by_cluster=z[[1]]) else list(genes=genes,by_cluster=z)); s$narrative <- NULL; s
}
annotate_cluster <- function(s,cluster,label) {
  need(s,"clustered")
  if(!cluster %in% as.character(s$object$seurat_clusters)) stop("Unknown cluster.")
  if(!nzchar(trimws(label))) stop("Label cannot be empty.")
  s$annotation <- c(s$annotation[setdiff(names(s$annotation),cluster)],setNames(list(label),cluster))
  cl <- as.character(s$object$seurat_clusters)
  s$object$cluster_label <- vapply(cl,function(x) if(is.null(s$annotation[[x]])) paste("Cluster",x) else s$annotation[[x]],character(1),USE.NAMES=FALSE)
  s$narrative <- NULL; s
}
