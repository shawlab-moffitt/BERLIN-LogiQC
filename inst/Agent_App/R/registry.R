# A registry entry is both a JSON function-tool schema and an executable R adapter.
# Never evaluate model-generated code. Validators and stage guards are shared by UI and API.
registry <- new.env(parent=emptyenv())
num <- function(desc,default,min,max,integer=FALSE)
  list(type=if(integer) "integer" else "number",description=desc,default=default,minimum=min,maximum=max)
str_param <- function(desc,max=100L) list(type="string",description=desc,maxLength=max)
register_tool <- function(name,description,stage,params,run,mutates=TRUE,agent_allowed=TRUE) {
  stopifnot(grepl("^[a-z][a-z0-9_]*$",name),stage %in% stages,is.function(run),!exists(name,registry,inherits=FALSE))
  registry[[name]] <- list(name=name,description=description,stage=stage,params=params,run=run,mutates=mutates,agent_allowed=agent_allowed)
}
validate_args <- function(spec,args) {
  if(!is.list(args)) stop("Arguments must be an object.")
  if(length(args) && (is.null(names(args)) || anyDuplicated(names(args)) ||
    any(!names(args) %in% names(spec$params)))) stop("Unexpected or duplicate argument.")
  out <- list()
  for(n in names(spec$params)) {
    p <- spec$params[[n]]; v <- if(n %in% names(args)) args[[n]] else p$default
    if(is.null(v)) stop("Missing argument: ",n)
    if(length(v)!=1 || is.na(v)) stop("Invalid scalar: ",n)
    if(p$type %in% c("number","integer")) {
      if(!is.numeric(v) || !is.finite(v) || v<p$minimum || v>p$maximum ||
         (p$type=="integer" && v!=floor(v))) stop("Out-of-range or invalid value: ",n)
      if(p$type=="integer") v <- as.integer(v)
    } else if(p$type=="string") {
      if(!is.character(v) || nchar(v)>p$maxLength || !nzchar(trimws(v))) stop("Invalid string: ",n)
    } else stop("Unsupported parameter type.")
    out[[n]] <- v
  }
  out
}
tool_schemas <- function(style=c("chat","responses")) {
  style <- match.arg(style)
  lapply(Filter(function(n) isTRUE(registry[[n]]$agent_allowed),sort(ls(registry))),function(n) {
    t <- registry[[n]]
    props <- lapply(t$params,function(p) p[setdiff(names(p),"default")])
    if(!length(props)) props <- structure(list(),names=character())
    required <- names(Filter(function(p) is.null(p$default),t$params))
    f <- list(name=n,description=paste(t$description,"Requires stage",t$stage),
      parameters=list(type="object",properties=if(length(props)) props else jsonlite::fromJSON("{}",simplifyVector=FALSE),
      required=as.list(required),additionalProperties=FALSE))
    # jsonlite encodes an empty named object using named list; force {} via named empty vector/list below.
    if(!length(props)) f$parameters$properties <- setNames(list(),character())
    if(style=="chat") list(type="function",`function`=f) else c(list(type="function"),f)
  })
}
audit_event <- function(s,tool,args,status,origin,message=NULL) {
  s$audit[[length(s$audit)+1L]] <- list(time=format(Sys.time(),tz="UTC",usetz=TRUE),
     tool=tool,args=args,status=status,origin=origin,revision=s$revision,message=message)
  s
}
dispatch <- function(s,name,args=list(),origin="manual") {
  tryCatch({
    if(length(name)!=1 || !is.character(name) || !exists(name,registry,inherits=FALSE)) stop("Unknown tool.")
    t <- registry[[name]]; need(s,t$stage)
    if(identical(origin,"agent") && !isTRUE(t$agent_allowed)) stop("Tool requires a human approval in the interface.")
    a <- validate_args(t,args)
    ans <- t$run(s,a)
    if(t$mutates) {
      ns <- ans
      # Recheck all 68 records after important stage transitions, before committing revision.
      if(exists("pb_audit",mode="function") && name %in% c("qc_diagnose","apply_qc_preview","preview_qc_global",
          "preview_qc_adaptive","preview_ranked_candidate","restore_qc_version_preview","normalize","pca","cluster_umap",
          "find_markers","run_singler","run_scgate","run_scgate_database_model","run_seurat_reference","run_azimuth","rank_cell_identities","propose_cell_identity","review_cell_identity","score_doublets","review_cluster_qc","run_berlin_sctype","run_berlin_custom_scgate","score_berlin_cell_cycle","score_berlin_doubletfinder","run_berlin_signature_gate","preview_berlin_regression")) ns <- pb_audit(ns)
      ns$revision <- s$revision+1L
      ns$narrative <- NULL
      ns$qc_narrative <- NULL
      ns <- audit_event(ns,name,a,"OK",origin)
      out <- list(state=ns,result=list(ok=TRUE,tool=name,context=aggregate_context(ns)))
    } else {
      out <- list(state=audit_event(s,name,a,"OK",origin),result=list(ok=TRUE,tool=name,data=ans))
    }
    # Outbound guard: a result destined for the model must hold no cell-level data or R objects.
    # The analysis itself is kept locally; only what the model would see is withheld.
    if(identical(origin,"agent") && exists("model_guard_check",mode="function")) {
      why <- model_guard_check(out$result,out$state)
      if(length(why)) {
        out$state <- audit_event(out$state,name,a,"WITHHELD",origin,paste("Result withheld from model:",paste(why,collapse="; ")))
        out$result <- list(ok=FALSE,tool=name,error="Result withheld: it would have exposed cell-level data or an R object, which is never sent to the model. The step ran locally; review it in the interface.")
        out$local_error <- paste(why,collapse="; ")
      }
    }
    out
  },error=function(e) {
    # Technical details remain local; don't expose path names or arbitrary input to the model.
    msg <- conditionMessage(e)
    list(state=audit_event(s,as.character(name),list(),"ERROR",origin,msg),
      result=list(ok=FALSE,tool=as.character(name),error=if(name %in% c("apply_qc_preview","review_cell_identity")) "Human approval is required in the relevant interface." else "Tool failed. Check local log and prerequisites."),
      local_error=msg)
  })
}
register_tool("inspect_dataset","Get current aggregate QC, stage, cluster sizes and bounded marker summaries.","empty",
 list(detail=num("Reserved summary detail level (1 = standard).",1,1,1,TRUE)),
 function(s,a) aggregate_context(s),FALSE)
register_tool("normalize","LogNormalize expression and select/scale variable genes; clears downstream results.","filtered",
 list(nfeatures=num("Number of variable genes",2000,10,10000,TRUE),
      scale_factor=num("Per-cell count scaling factor",10000,100,1000000)),
 function(s,a) do.call(normalize_cells,c(list(s),a)))
register_tool("pca","Calculate PCA from scaled variable features.","normalized",
 list(npcs=num("Requested principal components",30,3,100,TRUE)),
 function(s,a) do.call(embed_cells,c(list(s),a)))
register_tool("cluster_umap","Run PCA-neighbor graph, graph clustering and UMAP; clears previous markers and labels.","embedded",
 list(dims=num("PCs to use",20,2,100,TRUE),resolution=num("Graph clustering resolution",0.5,0.05,3),
      k=num("Neighbor count",20,5,100,TRUE)),
 function(s,a) do.call(cluster_cells,c(list(s),a)))
register_tool("find_markers","Exploratory positive cluster markers against all other cells (Wilcoxon, NOT replicate-level DE).","clustered",
 list(min_pct=num("Minimum detected fraction",0.1,0,1),
      logfc=num("Minimum log-fold change",0.25,0,5),
      max_cells=num("Maximum cells per identity for testing",1000,30,100000,TRUE)),
 function(s,a) do.call(find_markers,c(list(s),a)))
register_tool("inspect_gene","Summarize one exact gene and select its feature visualization.","normalized",
 list(gene=str_param("Exact gene symbol")),function(s,a) feature_gene(s,a$gene))
