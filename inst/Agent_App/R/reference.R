# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Reference evidence is advisory and separate from the active Seurat object.
ref_catalog <- data.frame(
  id=c("hpca","monaco","blueprint","dice","novershtern","immgen","mouse_rnaseq",
       "pbmcref","bonemarrowref","tonsilref","lungref","kidneyref","heartref","pancreasref","adiposeref","humancortexref","mousecortexref"),
  method=c(rep("SingleR",7),rep("Azimuth",10)),
  species=c(rep("human",5),rep("mouse",2),rep("human",9),"mouse"),
  tissue=c("broad","immune","immune/stromal","immune","marrow/immune","immune","broad",
    "blood","marrow","lymphoid/tonsil","lung","kidney","heart","pancreas","adipose","brain/cortex","brain/cortex"),
  name=c("Human Primary Cell Atlas","Monaco immune","Blueprint/ENCODE","DICE immune",
    "Novershtern hematopoietic","ImmGen","Mouse RNA-seq","Azimuth PBMC","Azimuth bone marrow",
    "Azimuth tonsil","Azimuth lung","Azimuth kidney","Azimuth heart","Azimuth pancreas","Azimuth adipose",
    "Azimuth human cortex","Azimuth mouse cortex"),
  accessor=c("HumanPrimaryCellAtlasData","MonacoImmuneData","BlueprintEncodeData","DatabaseImmuneCellExpressionData",
    "NovershternHematopoieticData","ImmGenData","MouseRNAseqData",rep("",10)),stringsAsFactors=FALSE)
ref_default <- function() list(allow_download=FALSE,custom=list(),gate_db=list(),gate_db_species=NULL,runs=list(),history=list(),epoch=0L)
ref_installed <- function(p) length(find.package(p,quiet=TRUE))>0
ref_require <- function(pkgs) {
  missing<-pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop("Optional package(s) missing: ",paste(missing,collapse=", "),". Run install_reference_optional.R on the server.")
}
ref_version <- function(p) if(ref_installed(p)) as.character(utils::packageVersion(p)) else "not installed"
ref_meta <- function(r) r[setdiff(names(r),c("counts","logcounts","labels"))]
ref_history_item <- function(r,reason) list(run_id=r$id,method=r$method,reference=r$reference,
  provenance=r$provenance,summary=r$summary,reason=reason)
ref_invalidate <- function(s,reason) {
  r<-s$reference
  if(is.null(r)) return(s)
  if(length(r$runs)) {
    r$history<-c(r$history,lapply(r$runs,ref_history_item,reason=reason))
    r$runs<-list();r$epoch<-r$epoch+1L
  }
  s$reference<-r;s
}
ref_new_evidence <- function(s,reason) {
  s$reference$epoch<-s$reference$epoch+1L
  # Pending decisions based on older evidence cannot be committed. Historical reviews remain.
  for(k in names(s$cell_annotation$proposals)) {
    p<-s$cell_annotation$proposals[[k]]
    if(identical(p$status,"pending_context_review")) {
      s$cell_annotation$invalidations[[length(s$cell_annotation$invalidations)+1L]]<-list(revision=s$revision+1L,reason=reason,cluster=k,proposal_id=p$proposal_id)
      p$status<-"invalidated_new_reference_evidence"
      s$cell_annotation$proposals[[k]]<-p
    }
  }
  if("annotation_status" %in% names(s$object[[]])) {
    cl<-as.character(s$object$seurat_clusters)
    s$object$annotation_status<-vapply(cl,function(k) {
      r<-s$cell_annotation$active[[k]]
      if(is.null(r)) "Unreviewed" else if(ref_review_due(s,k)) "Human review due: new reference evidence" else if(r$final_label=="Unassigned") "Reviewed unassigned" else "Human-reviewed provisional"
    },character(1),USE.NAMES=FALSE)
  }
  s$narrative<-NULL
  s
}
ref_review_due <- function(s,k) {
  x<-s$cell_annotation$active[[k]]
  !is.null(x)&&!identical(as.integer(x$proposal$reference_epoch),as.integer(s$reference$epoch))
}
ref_tissue_fit <- function(s,tissue) {
  ctx<-ann_context(s)
  terms<-tolower(paste(ctx$tissue,ctx$specimen))
  if(tissue=="broad") return("broad reference; verify subtypes")
  if(grepl("immune",tissue)&& (ctx$enrichment %in% c("immune","t_cell","b_cell","myeloid") ||
    ctx$specimen %in% c("blood","marrow","lymphoid","spleen","tumor"))) return("immune compartment fit; verify nonimmune and disease populations")
  tt<-strsplit(tolower(tissue),"/",fixed=TRUE)[[1]]
  if(any(vapply(tt,function(x)grepl(x,terms,fixed=TRUE),logical(1)))) return("tissue clue matches; confirm disease and assay fit")
  if(tissue=="blood"&&grepl("pbmc|blood",terms)) return("tissue clue matches; confirm disease and assay fit")
  "tissue mismatch or unresolved; use only as comparison"
}
ref_list <- function(s) {
  z<-ref_catalog[,setdiff(names(ref_catalog),"accessor")]
  z$downloaded<-z$id %in% ref_predownloaded()
  z$installed<-vapply(z$method,function(m) if(m=="SingleR") all(vapply(c("SingleR","celldex","SummarizedExperiment"),ref_installed,logical(1))) else
    all(vapply(c("Azimuth","SeuratData"),ref_installed,logical(1))),logical(1))
  z$species_match<-z$species==ann_species(s)
  z$context_fit<-vapply(z$tissue,function(t)ref_tissue_fit(s,t),character(1))
  z$download_permission<-isTRUE(s$reference$allow_download)
  z<-z[order(!z$species_match,grepl("mismatch",z$context_fit),!grepl("tissue clue",z$context_fit),z$method,z$id),,drop=FALSE]
  custom<-lapply(s$reference$custom,function(r)c(ref_meta(r),list(species_match=r$species==ann_species(s),context_fit=ref_tissue_fit(s,r$tissue))))
  list(catalog=z,custom=custom,scGate_installed=ref_installed("scGate"),SingleR_installed=ref_installed("SingleR"),
       local_Seurat_transfer=TRUE,gate_ids=as.list(names(ann_panels)),scGate_db_models=if(identical(s$reference$gate_db_species,ann_species(s))) as.list(names(s$reference$gate_db)) else list(),
       scGate_db_collections=ref_gate_collections(s),scGate_db_cached=ref_gate_db_cached(),
       scGate_advice="For human or mouse data prefer the official scGate models (they include negative markers). Run a whole mutually exclusive collection (mouse: HiTME) for one label per cell; local panel gates are positive-only and can pass related lineages.",
       note="Catalog lists documented references, not a guarantee they are currently downloadable. Human/mouse species mismatch is blocked. Tissue match is a clue, not proof. Public reference downloads require separate manual authorization; no query upload.")
}
ref_builtin <- function(s,id,method) {
  ann_need(s)
  i<-match(id,ref_catalog$id)
  if(is.na(i)||ref_catalog$method[i]!=method) stop("Unknown reference ID for this method. Call list_annotation_references.")
  z<-ref_catalog[i,,drop=FALSE]
  if(!identical(z$species[[1]],ann_species(s))) stop("Reference species does not match confirmed query organism.")
  if(!isTRUE(s$reference$allow_download) && !ref_predownloaded(id)) stop("Researcher must authorize public reference downloads in Reference mapping (or run predownload_references.R once).")
  z
}
# References fetched by predownload_references.R are on disk, so using them needs no download permission.
ref_predownloaded <- function(id=NULL) {
  f<-file.path(ref_cache_dir(),"predownloaded.json")
  ids<-if(file.exists(f)) tryCatch(as.character(unlist(jsonlite::fromJSON(f)$references)),error=function(e) character()) else character()
  az<-ref_catalog$id[ref_catalog$method=="Azimuth"]
  ids<-unique(c(ids,az[vapply(paste0(az,".SeuratData"),ref_installed,TRUE)]))
  if(is.null(id)) ids else id %in% ids
}
# Default SingleR reference for the survey: the broad atlas of the confirmed species, immune atlas for blood/marrow.
ref_default_singler <- function(s) {
  sp<-tryCatch(ann_species(s),error=function(e) ""); spec<-tryCatch(ann_context(s)$specimen,error=function(e) "unknown")
  pref<-if(identical(sp,"human")) (if(spec %in% c("blood","marrow","lymphoid","tonsil","spleen")) c("monaco","hpca") else c("hpca","blueprint"))
        else if(identical(sp,"mouse")) c("immgen","mouse_rnaseq") else character()
  ok<-pref[pref %in% ref_predownloaded() | isTRUE(s$reference$allow_download)]
  if(length(ok)) ok[1] else NA_character_
}
ref_custom <- function(s,id) {
  ann_need(s)
  r<-s$reference$custom[[id]]
  if(is.null(r)) stop("Register a trusted labeled local reference in Reference mapping first.")
  if(!identical(r$species,ann_species(s))) stop("Local reference species does not match query organism.")
  r
}
ref_log_counts <- function(counts) {
  x<-log1p(counts %*% Matrix::Diagonal(x=10000/pmax(1,as.numeric(Matrix::colSums(counts)))))
  dimnames(x)<-dimnames(counts);x
}
ref_register <- function(s,path,label_field,species,tissue,description,trusted) {
  need(s,"loaded")
  if(!isTRUE(trusted)) stop("Use only trusted local RDS references.")
  if(!species %in% c("human","mouse","synthetic","other")) stop("Specify the reference organism.")
  if(!nzchar(trimws(tissue))||nchar(tissue)>100||!nzchar(trimws(description))||nchar(description)>300) stop("Supply a tissue and non-identifying reference provenance.")
  if(length(s$reference$custom)>=3L) stop("Register at most three local references per session.")
  x<-readRDS(path)
  if(inherits(x,"Seurat")) {
    if(!"RNA" %in% names(x@assays)||!identical(grep("^counts",SeuratObject::Layers(x[["RNA"]]),value=TRUE),"counts")) stop("Reference Seurat object requires a joined raw RNA counts layer.")
    ct<-SeuratObject::LayerData(x,assay="RNA",layer="counts")
    meta<-x[[]]
  } else if(inherits(x,"SummarizedExperiment")) {
    ref_require("SummarizedExperiment")
    if(!"counts" %in% SummarizedExperiment::assayNames(x)) stop("Reference SummarizedExperiment needs raw counts.")
    ct<-SummarizedExperiment::assay(x,"counts")
    meta<-as.data.frame(SummarizedExperiment::colData(x))
  } else stop("Reference must be a labeled Seurat or SummarizedExperiment RDS with raw RNA counts.")
  ct<-validate_counts(ct)
  if(!label_field %in% names(meta)) stop("Reference label metadata column not found.")
  if(!all(colnames(ct) %in% rownames(meta))) stop("Reference metadata does not match reference barcodes.")
  labs<-as.character(meta[colnames(ct),label_field])
  # Never send reference cell identifiers, label column name, or file path to agent.
  if(anyNA(labs)||any(!nzchar(trimws(labs)))||any(nchar(labs)>100)||any(grepl("[\r\n\t]",labs))) stop("Reference labels must be short, nonempty biological categories.")
  if(length(unique(labs))<2||length(unique(labs))>100||any(table(labs)<3)) stop("Provide 2–100 biological labels with at least three reference cells per label.")
  if(any(Matrix::colSums(ct)==0)) stop("Reference contains zero-count cells. QC the reference first.")
  id<-paste0("custom",length(s$reference$custom)+1L)
  r<-list(id=id,species=species,tissue=trimws(tissue),description=trimws(description),n_cells=ncol(ct),n_genes=nrow(ct),
    label_counts=as.data.frame(table(label=labs),stringsAsFactors=FALSE),checksum=unname(tools::md5sum(path)),
    counts=ct,labels=setNames(labs,colnames(ct)))
  s$reference$custom[[id]]<-r;s
}
ref_common <- function(query,reference) {
  g<-intersect(rownames(query),rownames(reference))
  if(length(g)<200) stop("Fewer than 200 exact shared gene IDs. Check species, gene IDs and reference coverage.")
  g
}
ref_med <- function(x) if(any(is.finite(x))) round(stats::median(x[is.finite(x)]),4) else NA_real_
ref_cell_rows <- function(s,unit,raw_label,retained_label,score=NULL,aux=NULL) {
  cells<-colnames(s$object)
  if(length(unit)!=length(raw_label)||length(unit)!=length(retained_label)||anyDuplicated(unit)||!all(unit %in% cells)) stop("Prediction output cannot be matched to active query cells.")
  j<-match(cells,unit)
  if(is.null(score)) score<-rep(NA_real_,length(unit))
  if(is.null(aux)) aux<-rep(NA_real_,length(unit))
  if(length(score)!=length(unit)||length(aux)!=length(unit)) stop("Prediction score output does not match cells.")
  data.frame(unit=cells,cluster=as.character(s$object$seurat_clusters),raw_label=as.character(raw_label[j]),
    label=as.character(retained_label[j]),score=as.numeric(score[j]),auxiliary=as.numeric(aux[j]),
    scored=!is.na(j),stringsAsFactors=FALSE)
}
ref_summarize <- function(rows,scope="cell",gate_label=NULL,cluster_sizes=NULL) {
  cl<-sort(unique(rows$cluster))
  do.call(rbind,lapply(cl,function(k) {
    x<-rows[rows$cluster==k,,drop=FALSE]
    n<-if(scope=="cluster") as.integer(cluster_sizes[[k]]) else nrow(x)
    lab<-x$label;ok<-!is.na(lab)&nzchar(lab)
    t<-sort(table(lab[ok]),decreasing=TRUE)
    top<-if(length(t)) names(t)[1] else "Unassigned"
    second<-if(length(t)>1) names(t)[2] else ""
    desc<-if(length(t)) paste(sprintf("%s (%s)",names(head(t,3)),as.integer(head(t,3))),collapse="; ") else ""
    if(scope=="gate") {top<-gate_label;second<-"";desc<-paste0("Pure: ",sum(ok),"; not passing: ",sum(x$scored&!ok),"; not scored: ",sum(!x$scored))}
    data.frame(cluster=k,scope=scope,n_cells=n,top_label=top,
       top_pct=if(scope=="cluster") NA_real_ else round(100*sum(ok&lab==top,na.rm=TRUE)/n,1),
       second_label=second,second_pct=if(scope=="cluster"||scope=="gate"||!length(second)||!nzchar(second)) NA_real_ else round(100*sum(lab==second,na.rm=TRUE)/n,1),
       unresolved_or_not_pass_pct=if(scope=="cluster") NA_real_ else round(100*mean(!ok),1),
       not_scored_pct=if(scope=="cluster") NA_real_ else round(100*mean(!x$scored),1),
       cluster_pruned=if(scope=="cluster") !any(ok) else NA,
       median_score=ref_med(x$score),median_auxiliary=ref_med(x$auxiliary),top_labels_counts=desc,stringsAsFactors=FALSE)
  }))
}
ref_store <- function(s,id,method,reference,rows,scope,provenance,gate_label=NULL) {
  if(!is.null(s$reference$runs[[id]])) s$reference$history<-c(s$reference$history,list(ref_history_item(s$reference$runs[[id]],"Replaced by a new run")))
  sumtab<-ref_summarize(rows,scope,gate_label,table(as.character(s$object$seurat_clusters)))
  s$reference$runs[[id]]<-list(id=id,method=method,reference=reference,scope=scope,
    provenance=provenance,summary=sumtab,predictions=rows,created_revision=s$revision+1L)
  s<-ref_new_evidence(s,paste("New evidence:",id));s
}
ref_singler <- function(s,reference_id,level="main",scope="cell") {
  ann_need(s);ref_require("SingleR")
  if(!scope %in% c("cell","cluster")||!level %in% c("main","fine")) stop("Invalid SingleR scope or label level.")
  if(scope=="cell"&&ncol(s$object)>150000) stop("For >150,000 active cells, run cluster-level SingleR first to bound memory.")
  if(startsWith(reference_id,"custom")) {
    r<-ref_custom(s,reference_id);if(level!="main") stop("Custom reference has one registered label level (main).")
    rm<-ref_log_counts(r$counts);labs<-r$labels;de<-"wilcox";refname<-r$description
    ref_require("scran")   # SingleR's Wilcoxon marker detection for single-cell references uses scran
    prov<-list(source=ref_meta(r),context_fit=ref_tissue_fit(s,r$tissue))
  } else {
    z<-ref_builtin(s,reference_id,"SingleR");ref_require(c("celldex","SummarizedExperiment"))
    # Only static documented accessors, never evaluate model-supplied expressions.
    rr<-ref_celldex_load(reference_id,z$accessor[[1]])
    field<-paste0("label.",level)
    if(!field %in% names(SummarizedExperiment::colData(rr))) stop("Requested reference label level is unavailable.")
    rm<-SummarizedExperiment::assay(rr,"logcounts");labs<-as.character(SummarizedExperiment::colData(rr)[[field]])
    de<-"classic";refname<-z$name[[1]]
    prov<-list(source=reference_id,celldex=ref_version("celldex"),context_fit=ref_tissue_fit(s,z$tissue[[1]]))
  }
  if(anyNA(labs)||length(unique(labs))<2) stop("Reference annotations are invalid.")
  q<-if(scope=="cluster") get_counts(s) else SeuratObject::LayerData(s$object,assay="RNA",layer="data")
  common<-ref_common(q,rm);cl<-as.character(s$object$seurat_clusters)
  pred<-SingleR::SingleR(test=q[common,,drop=FALSE],ref=rm[common,,drop=FALSE],
    labels=labs,de.method=de,clusters=if(scope=="cluster") cl else NULL,prune=TRUE)
  if(!all(c("labels","pruned.labels","delta.next") %in% names(pred))) stop("SingleR output lacks expected label/pruning columns.")
  keys<-rownames(pred)
  if(scope=="cell") {
    if(is.null(keys)||!all(keys %in% colnames(s$object))) stop("SingleR cell output could not be matched by name.")
    rows<-ref_cell_rows(s,keys,pred$labels,pred$pruned.labels,pred$delta.next)
  } else {
    ids<-ann_cluster_ids(s)
    if(is.null(keys)||!all(ids %in% keys)) stop("SingleR cluster output could not be matched by cluster ID.")
    j<-match(ids,keys)
    rows<-data.frame(unit=ids,cluster=ids,raw_label=as.character(pred$labels[j]),label=as.character(pred$pruned.labels[j]),
      score=as.numeric(pred$delta.next[j]),auxiliary=NA_real_,scored=TRUE)
  }
  prov<-c(prov,list(package=ref_version("SingleR"),level=level,scope=scope,shared_genes=length(common),
    query_genes=nrow(q),reference_genes=nrow(rm),reference_labels=length(unique(labs)),score_type="SingleR delta.next (not probability)",
    caution="SingleR prunes low-confidence calls. A close reference label is not proof of presence; cluster-level predictions hide within-cluster heterogeneity."))
  ref_store(s,paste("singler",reference_id,level,scope,sep="_"),"SingleR",refname,rows,scope,prov)
}
ref_run_gate <- function(s,model,id,label,prov,pos_thr,neg_thr) {
  q<-s$object
  if("is.pure" %in% names(q[[]])) q[["is.pure"]]<-NULL
  gated<-scGate::scGate(data=q,model=model,assay="RNA",slot="data",reduction="pca",seed=42,ncores=1,
    pos.thr=pos_thr,neg.thr=neg_thr,verbose=FALSE,progressbar=FALSE,return.CellOntology=FALSE)
  m<-gated[[]]
  if(!"is.pure" %in% names(m)) stop("scGate output did not contain is.pure.")
  calls<-as.character(m$is.pure);labs<-ifelse(!is.na(calls)&calls=="Pure",label,NA_character_)
  rows<-ref_cell_rows(s,rownames(m),calls,labs);rows$scored<-rows$scored&!is.na(rows$raw_label)
  prov<-c(prov,list(package=ref_version("scGate"),pos_thr=pos_thr,neg_thr=neg_thr,
    score_type="Gate pass fraction; no probability",
    caution="Pure means a cell passes this one marker gate, not an independently validated identity. Gates can overlap and share markers; a failed gate does not disprove identity. No cells were removed."))
  ref_store(s,id,"scGate",label,rows,"gate",prov,label)
}
ref_scgate <- function(s,panel_id,pos_thr=.2,neg_thr=.2) {
  ann_need(s);ref_require("scGate")
  if(!panel_id %in% names(ann_panels)) stop("Unknown gate panel ID. See list_annotation_references.")
  sp<-ann_species(s);p<-ann_panels[[panel_id]]
  if(!sp %in% c("human","mouse","synthetic")) stop("Select human or mouse (or synthetic demo) for scGate marker panels; separate mixed species first.")
  spec<-ann_panel_for(p,sp);ids<-rownames(s$object);u<-toupper(ids)
  valid<-!duplicated(u)&!duplicated(u,fromLast=TRUE)
  found<-ids[match(toupper(spec$core),u)];found<-unique(found[!is.na(found)&found %in% ids[valid]])
  if(length(found)<2) stop("Fewer than two unambiguous core markers present for this gate.")
  model<-scGate::gating_model(name=panel_id,signature=found)
  prov<-list(model="Local positive-only marker gate",kb=ann_kb$version,panel=panel_id,
    markers_present=as.list(found),nominal_core_genes=length(spec$core),context_fit=ann_context_fit(p,ann_context(s))$status)
  ref_run_gate(s,model,paste0("scgate_",panel_id),p$label,prov,pos_thr,neg_thr)
}
ref_load_gate_db <- function(s) {
  ann_need(s);ref_require("scGate")
  sp<-ann_species(s)
  if(!sp %in% c("human","mouse")) stop("Official scGate model DB requires confirmed human or mouse species.")
  # Cached across sessions so the model collection is downloaded once (delete the folder to refresh).
  # Loading an existing local copy is not a download, so it does not need download authorization.
  cache<-ref_cache_dir()
  if(!ref_gate_db_cached()&&!isTRUE(s$reference$allow_download)) stop("Authorize public reference downloads first (the official scGate models are downloaded once, then reused).")
  dir.create(cache,recursive=TRUE,showWarnings=FALSE)
  db<-scGate::get_scGateDB(destination=cache,version="latest",verbose=FALSE)
  flatten<-function(x,prefix="") {
    if(is.data.frame(x)) return(setNames(list(x),prefix))
    if(!is.list(x)||is.null(names(x))) return(list())
    out<-list()
    for(n in names(x)) out<-c(out,flatten(x[[n]],if(nzchar(prefix))paste(prefix,n,sep="/") else n))
    out
  }
  models<-flatten(db[[sp]])
  s$reference$gate_db_collections<-names(db[[sp]])
  if(!length(models)) stop("No recognized models for this species in downloaded DB.")
  s$reference$gate_db<-models;s$reference$gate_db_species<-sp;s
}
# Downloaded models and references live in <repository>/references when the app runs from a clone (kept out of git),
# else in BERLIN's cache folder. Override with Sys.setenv(BERLIN_REF_DIR = "/path").
ref_cache_dir <- function() {
  env<-Sys.getenv("BERLIN_REF_DIR"); if(nzchar(env)) return(path.expand(env))
  for(root in c("../..",".","..")) if(file.exists(file.path(root,".git"))||file.exists(file.path(root,"inst","Agent_App","app.R")))
    return(file.path(normalizePath(root,mustWork=FALSE),"references"))
  tools::R_user_dir("BERLIN","cache")
}
# celldex references: the classic ExperimentHub accessor first; if that download fails (server or firewall),
# celldex's fetchReference() (gypsum server, celldex >= 1.13) gets the same reference from a different host.
ref_celldex_gypsum <- c(hpca="hpca",monaco="monaco_immune",blueprint="blueprint_encode",dice="dice",
  novershtern="novershtern_hematopoietic",immgen="immgen",mouse_rnaseq="mouse_rnaseq")
ref_celldex_load <- function(id,accessor) {
  e1<-NULL
  r<-tryCatch(suppressMessages(getExportedValue("celldex",accessor)()),error=function(e) {e1<<-conditionMessage(e);NULL})
  if(!is.null(r)) return(r)
  if(!"fetchReference" %in% getNamespaceExports("celldex")) stop("celldex download failed (",gsub("\\s+"," ",e1),") and this celldex version has no fetchReference(); update celldex.")
  r<-tryCatch(suppressMessages(celldex::fetchReference(ref_celldex_gypsum[[id]],"2024-02-26")),error=function(e) stop("celldex download failed by both routes. ExperimentHub: ",gsub("\\s+"," ",e1),"; gypsum: ",conditionMessage(e)))
  r
}
ref_gate_db_cached <- function() dir.exists(file.path(ref_cache_dir(),"scGate_models-master"))
# Collections whose models are designed to be mutually exclusive, so running them together gives one
# label per cell. "generic" (and TME_broad) contain nested models (e.g. Tcell and CD8T), so most cells
# would come out as "Multi".
ref_gate_exclusive <- list(mouse=c("HiTME"),human=c("HiTME","PBMC","TME_HiRes","CD8_TIL","CD4_TIL","TME_broad"))
ref_gate_recommended <- function(sp) if(identical(sp,"mouse")) "HiTME" else if(identical(sp,"human")) "HiTME" else NA_character_
ref_gate_collections <- function(s) {
  sp<-ann_species(s)
  if(!identical(s$reference$gate_db_species,sp)||!length(s$reference$gate_db)) return(data.frame(collection=character(),models=integer(),exclusive=logical(),recommended=logical()))
  ids<-names(s$reference$gate_db);col<-sub("/.*$","",ids)
  u<-unique(col);data.frame(collection=u,models=as.integer(table(col)[u]),exclusive=u %in% ref_gate_exclusive[[sp]],
    recommended=u==ref_gate_recommended(sp),stringsAsFactors=FALSE)
}
ref_scgate_db_collection <- function(s,collection,pos_thr=.2,neg_thr=.2) {
  ann_need(s);ref_require("scGate")
  sp<-ann_species(s)
  if(!identical(s$reference$gate_db_species,sp)) stop("Load the official scGate models for the confirmed species first.")
  ids<-names(s$reference$gate_db);ids<-ids[sub("/.*$","",ids)==collection]
  if(!length(ids)) stop("Unknown official scGate collection for this species. Available: ",paste(unique(sub("/.*$","",names(s$reference$gate_db))),collapse=", "))
  models<-setNames(s$reference$gate_db[ids],sub("^[^/]*/","",ids))
  q<-s$object;drop<-intersect(names(q[[]]),c("is.pure","scGate_multi",grep("^is\\.pure_",names(q[[]]),value=TRUE)))
  for(d in drop) q[[d]]<-NULL
  gated<-scGate::scGate(data=q,model=models,assay="RNA",slot="data",reduction="pca",seed=42,ncores=1,
    pos.thr=pos_thr,neg.thr=neg_thr,verbose=FALSE,progressbar=FALSE,return.CellOntology=FALSE)
  m<-gated[[]]
  if(!"scGate_multi" %in% names(m)) stop("scGate output did not contain scGate_multi.")
  raw<-as.character(m$scGate_multi);raw[is.na(raw)]<-"Unassigned"
  keep<-ifelse(raw %in% c("Unassigned","Multi"),NA_character_,raw)
  npass<-rowSums(as.matrix(m[,paste0("is.pure_",names(models))[paste0("is.pure_",names(models)) %in% names(m)],drop=FALSE])=="Pure",na.rm=TRUE)
  rows<-ref_cell_rows(s,rownames(m),raw,keep,score=NULL,aux=npass)
  prov<-list(model="Official scGate model collection (run together, one label per cell)",source="carmonalab/scGate_models",
    collection=collection,db_species=sp,models=as.list(names(models)),mutually_exclusive=collection %in% ref_gate_exclusive[[sp]],
    package=ref_version("scGate"),pos_thr=pos_thr,neg_thr=neg_thr,auxiliary="Number of models the cell passed",
    score_type="Gate pass; no probability",
    caution=paste0("Cells passing no model are Unassigned; cells passing more than one are Multi. Both stay unresolved. ",
      if(collection %in% ref_gate_exclusive[[sp]]) "" else "This collection contains nested models (e.g. T cell and CD8 T), so many cells will be Multi; prefer a mutually exclusive collection. ",
      "A passing gate is marker evidence, not proof of identity. No cells were removed."))
  ref_store(s,paste0("scgatecoll_",sp,"_",collection),"scGate",paste("scGate",sp,collection),rows,"cell",prov)
}
ref_scgate_db <- function(s,model_id,pos_thr=.2,neg_thr=.2) {
  ann_need(s);ref_require("scGate")
  if(!identical(s$reference$gate_db_species,ann_species(s))) stop("Load official scGate model DB for the confirmed species.")
  m<-s$reference$gate_db[[model_id]]
  if(is.null(m)||!is.data.frame(m)) stop("Unknown official model ID. List loaded models first.")
  # Preserve source model unchanged, including hierarchical levels/negative signatures.
  label<-tail(strsplit(model_id,"/",fixed=TRUE)[[1]],1)
  prov<-list(model="Official scGate model DB",source="carmonalab/scGate_models",model_id=model_id,
    model_definition=m,db_species=s$reference$gate_db_species,context_fit="Inspect model tissue and lineage; confirm experimentally",
    marker_coverage="Not explicitly measured by this adapter; inspect model definition and original counts.")
  ref_run_gate(s,m,paste0("scgatedb_",model_id),label,prov,pos_thr,neg_thr)
}
ref_seurat <- function(s,reference_id,dims=20L,min_score=.5) {
  r<-ref_custom(s,reference_id);if(ncol(s$object)<50||r$n_cells<50) stop("Seurat label transfer requires at least 50 cells in both query and local reference.")
  qct<-get_counts(s);common<-ref_common(qct,r$counts)
  # Copy query and reference counts only: never alter original graph, normalized assay or UMAP.
  ref<-Seurat::CreateSeuratObject(counts=r$counts,min.cells=0,min.features=0)
  q<-Seurat::CreateSeuratObject(counts=qct,min.cells=0,min.features=0)
  set.seed(42)
  ref<-Seurat::NormalizeData(ref,verbose=FALSE)
  q<-Seurat::NormalizeData(q,verbose=FALSE)
  ref<-Seurat::FindVariableFeatures(ref,nfeatures=min(3000,nrow(ref)-1),verbose=FALSE)
  features<-intersect(Seurat::VariableFeatures(ref),common)
  if(length(features)<100) stop("Fewer than 100 shared variable features; inspect reference coverage.")
  n<-min(dims,ncol(ref)-2,ncol(q)-2,length(features)-2)
  a<-Seurat::FindTransferAnchors(reference=ref,query=q,reference.assay="RNA",query.assay="RNA",
    normalization.method="LogNormalize",reduction="pcaproject",features=features,npcs=n,dims=seq_len(n),
    k.anchor=5,k.score=min(30,ncol(ref)-1,ncol(q)-1),verbose=FALSE)
  na<-nrow(methods::slot(a,"anchors"))
  if(na<3) stop("Too few transfer anchors.")
  pred<-Seurat::TransferData(anchorset=a,refdata=r$labels,dims=seq_len(n),k.weight=min(50,na-1,ncol(ref)-1),verbose=FALSE)
  if(!all(c("predicted.id","prediction.score.max") %in% names(pred))) stop("Seurat transfer output lacks predicted ID and score.")
  raw<-as.character(pred$predicted.id);score<-as.numeric(pred$prediction.score.max)
  rows<-ref_cell_rows(s,rownames(pred),raw,ifelse(is.finite(score)&score>=min_score,raw,NA_character_),score)
  prov<-list(source=ref_meta(r),package=ref_version("Seurat"),shared_genes=length(common),shared_variable_genes=length(features),
    dims=n,anchors=na,min_score=min_score,score_type="Seurat max transfer score; not calibrated probability",
    context_fit=ref_tissue_fit(s,r$tissue),caution="A label transfer score is relative to reference classes. Novel tumor or treatment states may map to the closest class. Threshold is an exploratory user-adjustable screen.")
  ref_store(s,paste0("seurat_",reference_id),"Seurat transfer",r$description,rows,"cell",prov)
}
ref_azimuth <- function(s,reference_id,level="auto",min_score=.5) {
  z<-ref_builtin(s,reference_id,"Azimuth");ref_require(c("Azimuth","SeuratData"))
  q<-Seurat::CreateSeuratObject(counts=get_counts(s),min.cells=0,min.features=0)
  set.seed(42)
  mapped<-Azimuth::RunAzimuth(query=q,reference=reference_id,query.modality="RNA",assay="RNA",do.adt=FALSE,verbose=FALSE)
  m<-mapped[[]]
  fields<-grep("^predicted[.]",names(m),value=TRUE)
  fields<-fields[!grepl("[.]score$",fields)&vapply(m[fields],function(x)is.character(x)||is.factor(x),logical(1))]
  # Prefer level 2 when available; report the actual level and never guess missing annotations.
  if(!length(fields)) stop("Azimuth result has no recognized predicted annotation fields.")
  if(level=="auto") {
    field<-if("predicted.celltype.l2" %in% fields) "predicted.celltype.l2" else fields[1]
  } else {
    field<-if(startsWith(level,"predicted."))level else paste0("predicted.",level)
    if(!field %in% fields) stop("Requested Azimuth level absent. Run auto level or inspect available levels.")
  }
  scorefield<-paste0(field,".score")
  if(!scorefield %in% names(m)) stop("Azimuth output lacks the matching annotation score field; cannot screen confidence.")
  scores<-as.numeric(m[[scorefield]]);raw<-as.character(m[[field]])
  aux<-if("mapping.score" %in% names(m)) as.numeric(m$mapping.score) else NULL
  rows<-ref_cell_rows(s,rownames(m),raw,ifelse(is.finite(scores)&scores>=min_score,raw,NA_character_),scores,aux)
  pkg<-paste0(reference_id,".SeuratData")
  prov<-list(package=ref_version("Azimuth"),reference_package_version=ref_version(pkg),
    source=reference_id,level=field,available_levels=as.list(fields),min_score=min_score,
    score_type="Azimuth annotation transfer score; auxiliary mapping score when available",
    context_fit=ref_tissue_fit(s,z$tissue[[1]]),shared_genes="not measured by adapter",
    caution="Azimuth organ atlas may not represent tumor, treatment, developmental or assay-specific states; score is not calibrated probability. Mapped reduction remains on temporary copy.")
  ref_store(s,paste("azimuth",reference_id,field,sep="_"),"Azimuth",z$name[[1]],rows,"cell",prov)
}
ref_compare <- function(s,cluster="all") {
  if(cluster!="all"&&!cluster %in% ann_cluster_ids(s)) stop("Unknown graph cluster.")
  if(!length(s$reference$runs)) return(data.frame())
  do.call(rbind,lapply(s$reference$runs,function(r) {
    x<-r$summary
    if(cluster!="all") x<-x[x$cluster==cluster,,drop=FALSE]
    ins<-ann_label_in_sort(x$top_label,ann_context(s))
    sort_check<-ifelse(is.na(ins),"",ifelse(ins,"inside sorted population","OUTSIDE SORTED POPULATION \u2014 potentially false"))
    data.frame(run_id=r$id,method=r$method,reference=r$reference,score_type=if(is.null(r$provenance$score_type)) "Method-specific" else r$provenance$score_type,
      context_fit=if(is.null(r$provenance$context_fit)) "Review study context" else r$provenance$context_fit,x,sort_check=sort_check,row.names=NULL,stringsAsFactors=FALSE)
  }))
}
ref_agreement <- function(s,cluster) {
  # Descriptive exact label agreement only, after matching cell IDs locally. Do not synonym-map
  # or treat related broad and fine labels as incompatible; gate overlaps are not classifier agreement.
  runs<-tail(s$reference$runs,8)
  if(length(runs)<2) return(data.frame())
  pairs<-utils::combn(names(runs),2,simplify=FALSE)
  out<-lapply(pairs,function(pair) {
    a<-runs[[pair[1]]];b<-runs[[pair[2]]]
    if(a$scope=="cluster"||b$scope=="cluster"||xor(a$scope=="gate",b$scope=="gate")) return(NULL)
    x<-a$predictions;y<-b$predictions
    if(cluster!="all")x<-x[x$cluster==cluster,,drop=FALSE]
    j<-match(x$unit,y$unit);yb<-y$label[j]
    both<-!is.na(x$label)&nzchar(x$label)&!is.na(yb)&nzchar(yb)
    both_scored<-x$scored & !is.na(j)&(y$scored[j] %in% TRUE)
    n<-nrow(x)
    if(!n) return(NULL)
    data.frame(cluster=cluster,run_a=a$id,run_b=b$id,comparison=if(a$scope=="gate")"Gate overlap"else"Exact label spelling only",
      cells=n,both_scored_pct=round(100*mean(both_scored),1),both_retained_or_pass_pct=round(100*mean(both),1),
      exact_label_agreement_among_coassigned_pct=if(a$scope=="gate"||!any(both))NA_real_ else round(100*mean(tolower(trimws(x$label[both]))==tolower(trimws(yb[both]))),1),
      stringsAsFactors=FALSE)
  })
  z<-Filter(Negate(is.null),out);if(length(z))do.call(rbind,z)else data.frame()
}
ref_cluster_evidence <- function(s,cluster) list(methods=ref_compare(s,cluster),pairwise=ref_agreement(s,cluster),
  reference_epoch=s$reference$epoch,review_due=ref_review_due(s,cluster),
  cautions="Compare identities after harmonizing biological granularity. No automatic majority vote or score pooling. scGate shares the marker-panel evidence; no passing gate or mapping confirms a cell type. Low confidence, heterogeneous or conflicting labels warrant investigation.")
ref_agent_summary <- function(s) {
  list(epoch=s$reference$epoch,catalog_available=TRUE,download_authorized=s$reference$allow_download,
    run_ids=as.list(names(s$reference$runs)),methods=lapply(tail(s$reference$runs,8),function(r)list(id=r$id,method=r$method,reference=r$reference,
      scope=r$scope,provenance=r$provenance,summary=head(r$summary,6))),
    custom_ids=as.list(names(s$reference$custom)),note="Use list_annotation_references for availability, compare_annotation_methods for a selected cluster. Predictions are not approved labels.")
}
