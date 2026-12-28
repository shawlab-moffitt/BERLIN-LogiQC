# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# PRIV: raw matrices, per-cell data and R objects never reach the model provider (OpenAI / vLLM)
use_app_dir()
# Register a temporary agent-callable tool that returns `payload`, call it as the agent, then remove it.
leak_tool <- function(s,payload_fn) {
  nm <- paste0("leak_test_",sample.int(1e6,1))
  register_tool(nm,"test-only leaking tool","loaded",list(),function(s,a) payload_fn(s),mutates=FALSE,agent_allowed=TRUE)
  on.exit(rm(list=nm,envir=registry))
  dispatch(s,nm,list(),"agent")
}
expect_withheld <- function(z) {
  expect_false(z$result$ok); expect_match(z$result$error,"withheld")
  expect_equal(tail(z$state$audit,1)[[1]]$status,"WITHHELD")
  expect_false(grepl("demo_[0-9]",json(z$result)))
}

test_that("PRIV-01 | a tool returning a Seurat object is withheld from the model", {
  expect_withheld(leak_tool(fx_clustered(),function(s) list(obj=s$object)))
  expect_withheld(leak_tool(fx_loaded(),function(s) list(obj=s$raw)))
})
test_that("PRIV-02 | a tool returning the raw sparse count matrix is withheld", {
  expect_withheld(leak_tool(fx_loaded(),function(s) list(m=get_counts(s))))
})
test_that("PRIV-03 | a dense count matrix (even converted to plain numbers) is withheld", {
  expect_withheld(leak_tool(fx_loaded(),function(s) list(m=unname(Matrix::as.matrix(get_counts(s)[1:20,])))))
})
test_that("PRIV-04 | a per-cell vector without names is withheld", {
  expect_withheld(leak_tool(fx_loaded(),function(s) list(umis=unname(s$object$nCount_RNA))))
})
test_that("PRIV-05 | per-cell metadata (one row per cell) is withheld", {
  expect_withheld(leak_tool(fx_loaded(),function(s) list(meta=data.frame(x=seq_len(ncol(s$object))))))
})
test_that("PRIV-06 | any cell barcode in a result is withheld", {
  expect_withheld(leak_tool(fx_loaded(),function(s) list(note=paste("outlier cell is",colnames(s$object)[7]))))
})
test_that("PRIV-07 | a serialized R object (RDS bytes or base64) is withheld", {
  expect_withheld(leak_tool(fx_loaded(),function(s) list(blob=serialize(get_counts(s)[1:5,1:5],NULL))))
  expect_withheld(leak_tool(fx_loaded(),function(s) list(b64=jsonlite::base64_enc(serialize(get_counts(s)[1:50,1:50],NULL)))))
})
test_that("PRIV-08 | functions, environments and expressions are withheld", {
  expect_withheld(leak_tool(fx_loaded(),function(s) list(f=function(x) x)))
  expect_withheld(leak_tool(fx_loaded(),function(s) list(e=new.env())))
})
test_that("PRIV-09 | a withheld result keeps the local analysis and records why", {
  z<-leak_tool(fx_loaded(),function(s) list(m=get_counts(s))); a<-tail(z$state$audit,1)[[1]]
  expect_match(a$message,"R object of class dgCMatrix"); expect_equal(ncol(z$state$object),400)
})
test_that("PRIV-10 | a user message containing a cell barcode is blocked and nothing is sent", {
  called<-FALSE; api<-function(cfg,body){called<<-TRUE; list(output=list(fmsg("x")))}
  tr<-list(steps=list(),requests=list(),memory_start=1L)
  expect_error(agent_plan(paste("why is",colnames(fx_loaded()$object)[3],"odd?"),fx_loaded(),mock_cfg(),
    execute=function(n,a) list(ok=TRUE),api=api,trace=tr,on_trace=function(x) tr<<-x),"blocked")
  expect_false(called); expect_true(any(vapply(tr$steps,function(z) z$kind=="blocked",TRUE)))
})
test_that("PRIV-11 | a pasted count matrix in the user message is blocked", {
  called<-FALSE; api<-function(cfg,body){called<<-TRUE; list(output=list(fmsg("x")))}
  r<-get_counts(fx_loaded()); m<-paste(c(paste(colnames(r)[1:5],collapse="\t"),apply(Matrix::as.matrix(r[1:3,1:5]),1,paste,collapse="\t")),collapse="\n")
  expect_error(agent_plan(paste("interpret:",m),fx_loaded(),mock_cfg(),execute=function(n,a) list(ok=TRUE),api=api),"blocked")
  expect_false(called)
})
test_that("PRIV-12 | a full agent session sends only aggregate data: every request passes the guard", {
  bodies<-list(); e<-new.env(); e$s<-fx_filtered()
  api<-mock_responses(list(list(fcall("normalize",'{"nfeatures":200}')),list(fcall("pca",'{"npcs":15}')),
    list(fcall("cluster_umap",'{"dims":12,"resolution":0.5,"k":15}')),list(fcall("find_markers",'{"min_pct":0.1,"logfc":0.25,"max_cells":300}')),
    list(fcall("inspect_gene",'{"gene":"NKG7"}')),list(fcall("screen_connectivity",'{"min_pct":0.1,"top_n":50}')),
    list(fcall("review_cluster_qc",'{"detail":1}')),list(fmsg("done"))),record=function(b) bodies[[length(bodies)+1L]]<<-b)
  agent_plan("analyse",e$s,mock_cfg(max_rounds=10L),execute=function(n,a){z<-dispatch(e$s,n,a,"agent");e$s<-z$state;z$result},api=api)
  expect_length(bodies,8)
  for(b in bodies) expect_length(model_guard_check(b,e$s),0)
  expect_false(any(vapply(e$s$audit,function(a) identical(a$status,"WITHHELD"),TRUE)))
  bc<-colnames(e$s$raw); txt<-paste(vapply(bodies,json,""),collapse="")
  expect_false(any(vapply(bc,function(b) grepl(paste0("\"",b,"\""),txt,fixed=TRUE),TRUE)))
})
test_that("PRIV-13 | no false alarms: every agent tool that runs on the demo returns its result", {
  s<-ann_configure(fx_clustered(),"human","blood","unselected","Simulated PBMC-like fixture")
  cl<-as.character(s$object$seurat_clusters[1])
  args<-list(inspect_dataset=list(detail=1),qc_diagnose=list(mad_k=3),run_playbook_audit=list(detail=1),next_playbook_check=list(detail=1),
    get_playbook_step=list(step=3),preview_qc_adaptive=list(mad_k=3,by_group=1,use_mt=1,remove_doublets=0),
    preview_qc_global=list(min_features=20,max_features=500,max_mt=20,use_mt=1),compare_qc_candidates=list(target="combined",use_mt=1,remove_doublets=0),
    inspect_gene=list(gene="NKG7"),rank_cell_identities=list(),inspect_annotation_cluster=list(cluster=cl,candidate_id="none"),
    inspect_annotation_genes=list(cluster=cl,genes="CD3D,NKG7,MS4A1"),compare_annotation_methods=list(cluster="all"),
    list_annotation_references=list(),list_berlin_resources=list(),list_berlin_gate_signatures=list(),list_berlin_gene_sets=list(source="immune",query="all"),
    run_berlin_sctype=list(tissue="immune",min_markers=2,min_cluster_score=.25),run_berlin_dotplot=list(genes="CD3D,NKG7,MS4A1,LYZ"),
    compare_berlin_resolutions=list(resolutions="0.3,0.5"),score_berlin_cell_cycle=list(),inspect_berlin_export=list(),
    screen_connectivity=list(min_pct=.1,top_n=50),review_cluster_qc=list(detail=1),run_berlin_tsne=list(dims=10,perplexity=20),find_markers=list(min_pct=.1,logfc=.25,max_cells=300))
  ran<-0L; withheld<-character()
  for(t in names(args)) {z<-dispatch(s,t,args[[t]],"agent")
    if(isTRUE(z$result$ok)) {ran<-ran+1L; s<-z$state} else if(identical(tail(z$state$audit,1)[[1]]$status,"WITHHELD")) withheld<-c(withheld,t)}
  expect_equal(withheld,character(0)); expect_gte(ran,20)
})
test_that("PRIV-14 | guard holds on a larger dataset (3,200 cells)", {
  d<-demo_data(); big<-do.call(cbind,lapply(1:8,function(i){m<-d$counts;colnames(m)<-paste0("big",i,"_",colnames(m));m}))
  meta<-data.frame(sample_id=rep(paste0("S",1:8),each=ncol(d$counts)),row.names=colnames(big))
  s<-qc_configure(load_counts(new_state(),big,"big",meta),"sample_id","scRNA","called_cells"); s<-fx_run(s,"qc_diagnose",mad_k=3)
  ctx<-dispatch(s,"inspect_dataset",list(detail=1),"agent"); expect_true(ctx$result$ok)
  expect_withheld(leak_tool(s,function(s) list(v=unname(s$object$nFeature_RNA))))
})
test_that("PRIV-15 | only post_api() sends data; the other network calls (model list, connection test) send only the key or the word 'ping'", {
  src<-c("app.R",list.files("R",full.names=TRUE),list.files("plugins",full.names=TRUE))
  hits<-unlist(lapply(src,function(f){l<-readLines(f,warn=FALSE)
    i<-grep("req_perform|download\\.file|url\\(|curl::|httr::|POST\\(|socketConnection",l); if(length(i)) paste0(basename(f),":",i) else NULL}))
  expect_length(hits,3); expect_true(all(grepl("^agent\\.R:",hits)))
  l<-readLines(file.path("R","agent.R")); i<-as.integer(sub(".*:","",hits))
  fn_of<-function(k){d<-grep("^[A-Za-z_.]+ <- function",l); sub(" <- function.*","",l[max(d[d<k])])}
  expect_setequal(vapply(i,fn_of,""),c("post_api","api_probe","api_ping"))
  for(f in list(api_check,api_models,api_probe,api_request)) {body<-paste(deparse(f),collapse="\n"); expect_false(grepl("req_body",body),info="key-only calls must not send a request body")}
  # the connection test sends a fixed one-word prompt and the model name, nothing from the session
  pb<-paste(deparse(api_ping),collapse="\n"); expect_true(grepl('"ping"',pb)); expect_false(grepl("s\\$|object|summary|context",pb))
})
test_that("PRIV-16 | the guard cannot be switched off by environment settings", {
  Sys.setenv(BERLIN_DISABLE_GUARD="true",BERLIN_ALLOW_RAW="true",BERLIN_GUARD="off")
  on.exit(Sys.unsetenv(c("BERLIN_DISABLE_GUARD","BERLIN_ALLOW_RAW","BERLIN_GUARD")))
  expect_withheld(leak_tool(fx_loaded(),function(s) list(m=get_counts(s))))
  expect_withheld(leak_tool(fx_loaded(),function(s) list(obj=s$raw)))
})
test_that("PRIV-17 | long ordinary text is not mistaken for encoded data", {
  expect_length(model_guard_check(list(note=strrep("x",6000)),fx_loaded()),0)
  expect_length(model_guard_check(list(note=paste(rep("cluster summary text",500),collapse=" ")),fx_loaded()),0)
})
test_that("PRIV-18 | if the guard itself fails, it fails closed (payload treated as unsafe)", {
  bad_limits<-list()  # missing limits make the checks error internally
  expect_match(model_guard_check(list(v=1:5),fx_loaded(),bad_limits),"treated as unsafe")
})
