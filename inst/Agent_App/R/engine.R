# Shared analysis engine. All analysis functions return a new session state.
new_state <- function() list(object=NULL, raw=NULL, stage="empty", source=NULL,
  qc=NULL, qc_config=list(group_field="",preparation="unknown",data_kind="unknown",doublet_rate=0),
  qc_diagnostics=NULL,qc_preview=NULL,qc_applied=NULL,qc_doublets=NULL,qc_post=NULL, markers=NULL, feature=NULL, connectivity=NULL, annotation=NULL,
  audit=list(), revision=0L, narrative=NULL,qc_narrative=NULL,playbook=pb_default(),cell_annotation=ann_default(),reference=ref_default(),berlin=be_default(),
  agent=list(steps=list(),requests=list(),memory_start=1L))
stages <- c("empty","loaded","filtered","normalized","embedded","clustered")
at_least <- function(s, stage) match(s$stage, stages) >= match(stage, stages)
need <- function(s, stage) if (!at_least(s,stage)) stop("Required workflow stage: ",stage, call.=FALSE)
seed <- 42L
get_counts <- function(s) SeuratObject::LayerData(s$object, assay="RNA", layer="counts")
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
  if (!is.null(s$qc)) out$filter <- s$qc
  if (exists("qc_agent_summary",mode="function")) out$qc_workbench <- qc_agent_summary(s)
  if (exists("pb_agent_summary",mode="function")) out$playbook <- pb_agent_summary(s)
  if (at_least(s,"embedded")) out$pcs <- ncol(Seurat::Embeddings(s$object,"pca"))
  if (at_least(s,"clustered")) out$clusters <- as.list(table(as.character(s$object$seurat_clusters)))
  if (!is.null(s$markers)) out$top_markers <- format_markers(s$markers)
  out$cell_annotation <- ann_agent_summary(s)
  out$reference_mapping <- ref_agent_summary(s)
  out$berlin <- be_summary(s)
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
  s
}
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
make_object <- function(counts, meta=NULL) {
  obj <- Seurat::CreateSeuratObject(counts=validate_counts(counts), min.cells=0, min.features=0)
  if (!is.null(meta)) {
    if (!all(colnames(obj) %in% rownames(meta))) stop("Metadata rows must match count matrix cell names.")
    meta <- meta[colnames(obj),,drop=FALSE]
    if ("orig.ident" %in% names(meta) && !"input_orig_ident" %in% names(meta)) meta$input_orig_ident <- meta$orig.ident
    drop <- c("nCount_RNA","nFeature_RNA","percent.mt","seurat_clusters","orig.ident","S.Score","G2M.Score","Phase",grep("^BERLIN_",names(meta),value=TRUE),"cluster_label","annotation_state","annotation_status",
              grep("^(RNA|SCT|integrated)_snn_res\\.",names(meta),value=TRUE))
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
normalize_cells <- function(s,nfeatures,scale_factor) {
  need(s,"filtered")
  # Rebuild from filtered counts so old reductions/graphs never survive re-normalization.
  obj <- make_object(get_counts(s),s$object[[]])
  set.seed(seed)
  obj <- Seurat::NormalizeData(obj,normalization.method="LogNormalize",scale.factor=scale_factor,verbose=FALSE)
  obj <- Seurat::FindVariableFeatures(obj,selection.method="vst",nfeatures=min(nfeatures,nrow(obj)-1),verbose=FALSE)
  if(length(Seurat::VariableFeatures(obj))<10) stop("Too few variable genes.")
  obj <- Seurat::ScaleData(obj,features=Seurat::VariableFeatures(obj),verbose=FALSE)
  s <- clear_downstream(s,keep_df=TRUE); s$object <- obj; s$stage <- "normalized"; s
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
  n <- min(npcs,ncol(obj)-2,length(Seurat::VariableFeatures(obj))-2)
  if(n<3) stop("Insufficient cells/features for PCA.")
  set.seed(seed)
  obj <- Seurat::RunPCA(obj,npcs=n,seed.use=seed,verbose=FALSE)
  s <- clear_downstream(s,keep_cycle=TRUE,keep_df=TRUE); s$object <- obj; s$stage <- "embedded"; s
}
cluster_cells <- function(s,dims,resolution,k) {
  need(s,"embedded")
  obj <- s$object
  n <- min(dims,ncol(Seurat::Embeddings(obj,"pca")))
  if(n<2) stop("At least two PCs are required.")
  k <- min(k,ncol(obj)-1)
  set.seed(seed)
  obj <- Seurat::FindNeighbors(obj,dims=seq_len(n),k.param=k,verbose=FALSE)
  obj <- Seurat::FindClusters(obj,resolution=resolution,random.seed=seed,verbose=FALSE)
  obj <- Seurat::RunUMAP(obj,dims=seq_len(n),n.neighbors=k,seed.use=seed,verbose=FALSE)
  for(nm in intersect(c("cluster_label","annotation_state","annotation_status"),names(obj[[]]))) obj[[nm]] <- NULL
  s <- clear_downstream(s,keep_cycle=TRUE,keep_df=TRUE,keep_tsne=TRUE); s$object <- obj; s$stage <- "clustered"
  if(!is.null(s$berlin$cycle)) s$berlin$cycle$table<-as.data.frame(table(cluster=as.character(obj$seurat_clusters),phase=obj$Phase))
  s
}
find_markers <- function(s,min_pct,logfc,max_cells) {
  need(s,"clustered")
  if(length(unique(s$object$seurat_clusters))<2) stop("Need at least two clusters for marker discovery.")
  set.seed(seed)
  x <- Seurat::FindAllMarkers(s$object,only.pos=TRUE,min.pct=min_pct,logfc.threshold=logfc,
       max.cells.per.ident=max_cells,random.seed=seed,return.thresh=0.05,verbose=FALSE)
  s <- ann_invalidate(s,"Cluster markers recomputed")
  s$berlin$overlap <- NULL
  s$markers <- x; s$narrative <- NULL; s
}
feature_gene <- function(s, gene) {
  need(s,"normalized")
  # Gene is always a literal validated identifier, not executable R.
  if(!gene %in% rownames(s$object)) stop("Gene not present. Use exact gene symbol.")
  v <- as.numeric(SeuratObject::LayerData(s$object,assay="RNA",layer="data")[gene,])
  groups <- if(at_least(s,"clustered")) as.character(s$object$seurat_clusters) else rep("all",length(v))
  z <- lapply(split(v,groups),function(a) list(mean=round(mean(a),3),pct_detected=round(mean(a>0)*100,1)))
  s$feature <- list(gene=gene,summary=list(gene=gene,by_cluster=z)); s$narrative <- NULL; s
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
