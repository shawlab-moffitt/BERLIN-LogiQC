# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# A registry entry is both a JSON function-tool schema and an executable R adapter.
# Never evaluate model-generated code. Validators and stage guards are shared by UI and API.
registry <- new.env(parent=emptyenv())
num <- function(desc,default,min,max,integer=FALSE)
  list(type=if(integer) "integer" else "number",description=desc,default=default,minimum=min,maximum=max)
str_param <- function(desc,max=100L) list(type="string",description=desc,maxLength=max)
# Call f(s, <args>) without putting the analysis state into the call itself. Seurat functions such as
# ScaleData deparse the call stack; with the state inside do.call() that deparsed the whole dataset
# (minutes on real data). Here only the small argument list goes through do.call.
call_with_state <- function(f,s,a) do.call(function(...) f(s,...),a)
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
# The model sees why a tool failed only when the reason is one of the app's own fixed messages
# (stage, arguments, approvals, missing prerequisites); anything else (paths, data, package internals) stays local.
safe_tool_error <- function(msg,s,name) {
  if(name %in% c("apply_qc_preview","review_cell_identity","restore_qc_version_preview","set_cluster_labels")) return("Human approval is required in the relevant interface.")
  m <- gsub("\\s+"," ",msg)
  if(grepl("^Required workflow stage: ",m)) {
    st <- sub("^Required workflow stage: ","",m)
    return(paste0("Not available yet: this tool needs the '",st,"' stage; the current stage is '",s$stage,"'. ",
      if(identical(s$stage,"empty")) "No dataset is loaded. You cannot load files; ask the user to load a dataset (or the demo) in the Data panel. " else "",
      "Do not retry this tool until the stage changes."))
  }
  safe <- c("^Unknown tool","^Unexpected or duplicate argument","^Missing argument","^Invalid (scalar|string)","^Out-of-range","^Arguments must",
            "^Tool requires a human approval","^Run [A-Za-z ]+ first","^Confirm ","^Load ","^No ","^Choose ","^Select ","^Unknown ","^Insufficient ",
            "^Official scGate","^Gene not present","^Choose at most","^scFlowGate has","^For >","^Few gate genes","^Batch integration runs","^Normalization method must","^Every batch needs","^The analysis is not integrated","^Lineage gene set","^Pseudobulk needs","^No macrophage-like clusters","^No such cluster","^The chosen clusters have","^Too few TAM signature","^Run score_tam_subtypes first","^Unknown program","^No program has","^Write each custom program","^Each custom program","^Run score_functional_programs first","^Expression values must","^SCT values need","^Cannot regress out","^Extra correction factors","^Cannot correct for","^Cannot score the cell cycle","^Choose metadata columns","^Choose two different columns","^The groups column","^The feature column","^Neither column is constant","^Unknown subset","^Choose a metadata column","^Choose a grouping column","^Run find_markers first","^No debate has run","^Withheld: ","^Choose 1-6 resolutions","^Choose one of the kept","^Cluster the data first","^This level has","^Each line needs","^Write one group","^Level assigned","^No such level","^Unknown grouping","^Too few expressed","requires? .{0,40}(installed|package)")
  if(nchar(m)<=240 && !grepl("[/\\\\]|\\.(rds|h5|csv|tsv|mtx)\\b",m,ignore.case=TRUE) && any(vapply(safe,function(p) grepl(p,m,perl=TRUE),TRUE)))
    return(paste("Tool failed:",m))
  "Tool failed for a local reason (details kept on this computer). Do not retry with the same arguments; check prerequisites or ask the user."
}
dispatch <- function(s,name,args=list(),origin="manual") {
  tryCatch({
    if(length(name)!=1 || !is.character(name) || !exists(name,registry,inherits=FALSE)) stop("Unknown tool.")
    t <- registry[[name]]; need(s,t$stage)
    if(origin %in% c("agent","survey") && !isTRUE(t$agent_allowed)) stop("Tool requires a human approval in the interface.")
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
    if(exists("live_log",mode="function")) live_log("tool",name=name,origin=origin,ok=isTRUE(out$result$ok),stage=out$state$stage,rev=out$state$revision,args=a,withheld=out$local_error)
    out
  },error=function(e) {
    # Technical details remain local; don't expose path names or arbitrary input to the model.
    msg <- conditionMessage(e)
    if(exists("live_log",mode="function")) live_log("tool",name=as.character(name),origin=origin,ok=FALSE,stage=s$stage,args=args,error=msg)
    list(state=audit_event(s,as.character(name),list(),"ERROR",origin,msg),
      result=list(ok=FALSE,tool=as.character(name),error=safe_tool_error(msg,s,name)),
      local_error=msg)
  })
}
register_tool("inspect_dataset","Get current aggregate QC, stage, cluster sizes and bounded marker summaries.","empty",
 list(detail=num("Reserved summary detail level (1 = standard).",1,1,1,TRUE)),
 function(s,a) aggregate_context(s),FALSE)
register_tool("normalize",paste("Normalize for the whole analysis: SCTransform v2 (method sct, default) or LogNormalize (lognorm), optionally integrating",
  "across a batch metadata column (SCTransform only; cca, rpca or harmony). PCA, clustering and UMAP then use the SCT / integrated space;",
  "markers, annotation and expression plots use log-normalized RNA. inspect_dataset lists batch columns and the suggested one.",
  "Warn the user when the batch column is nested within a biological condition. Clears downstream results."),"filtered",
 list(nfeatures=num("Number of variable genes",2000,10,10000,TRUE),
      scale_factor=num("Per-cell count scaling factor for log-normalized RNA",10000,100,1000000),
      method=list(type="string",description="sct (SCTransform v2) or lognorm",maxLength=10,default="sct"),
      batch_field=list(type="string",description="Categorical metadata column to integrate over, or none",maxLength=80,default="none"),
      integration=list(type="string",description="harmony (default when installed), cca or rpca; used only with a batch_field",maxLength=10,default=if(requireNamespace("harmony",quietly=TRUE)) "harmony" else "cca"),
      regress=list(type="string",description=paste("Comma-separated covariates to regress out, or empty: CC.Difference (keeps cycling vs non-cycling cells distinct),",
        "S.Score, G2M.Score, percent.mt, nCount_RNA or a metadata column; none for no regression. Never the condition being compared."),maxLength=300,default="none"),
      harmony_vars=list(type="string",description="Comma-separated extra categorical factors for Harmony to correct besides batch_field (e.g. sex), or none",maxLength=300,default="none")),
 function(s,a) call_with_state(normalize_cells,s,a))
register_tool("pca","Calculate PCA from scaled variable features.","normalized",
 list(npcs=num("Requested principal components",30,3,100,TRUE)),
 function(s,a) call_with_state(embed_cells,s,a))
register_tool("cluster_umap",paste("Build the neighbour graph and UMAP, and cluster at several resolutions (levels, default 0.2, 0.5, 1.0, 2.0) that are all kept;",
  "resolution is the active level used by markers and annotation. Clears previous markers and labels."),"embedded",
 list(dims=num("PCs to use",20,2,100,TRUE),resolution=num("Active clustering resolution",0.5,0.01,5),
      k=num("Neighbor count",20,5,100,TRUE),levels=list(type="string",description="Comma-separated resolutions to keep",maxLength=60,default="0.2,0.5,1.0,2.0")),
 function(s,a) call_with_state(cluster_cells,s,a))
register_tool("find_markers","Exploratory positive cluster markers against all other cells (Wilcoxon, NOT replicate-level DE).","clustered",
 list(min_pct=num("Minimum detected fraction",0.1,0,1),
      logfc=num("Minimum log-fold change",0.25,0,5),
      max_cells=num("Maximum cells per identity for testing",1000,30,100000,TRUE)),
 function(s,a) call_with_state(find_markers,s,a))
register_tool("inspect_gene","Summarize one or more exact genes (comma separated, up to 9) per cluster and show them on the UMAP.","normalized",
 list(gene=str_param("Exact gene symbol(s), comma separated",200)),function(s,a) feature_gene(s,a$gene))
