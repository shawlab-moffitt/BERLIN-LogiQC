# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# APP: Shiny app starts and its server wiring works
use_app_dir()
test_that("APP-01 | all R source files parse", {
  for(f in c("app.R",list.files("R",full.names=TRUE),list.files("plugins",full.names=TRUE))) expect_silent(parse(f))
})
test_that("APP-02 | the app UI builds (app launches)", {
  skip_if_not_installed("shiny"); app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  expect_true(inherits(app,"shiny.appobj")); ui<-app$httpHandler(list(PATH_INFO="/",REQUEST_METHOD="GET",QUERY_STRING="",rook.input=NULL))
  html<-if(is.list(ui)) paste(ui$content,collapse="") else ""; skip_if(!nzchar(html),"UI not served outside a running server")
  expect_match(html,"Agent decision trace",fixed=TRUE)
})
test_that("APP-03 | loading the demo through the server sets state and clears chat", {
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{session$setInputs(demo=1); expect_equal(s()$stage,"loaded"); expect_length(chat(),0)})
})
test_that("APP-04 | two chat requests through the server share memory", {
  Sys.setenv(BERLIN_API_KEY="dummy",BERLIN_MODEL="mock",BERLIN_API_STYLE="responses"); on.exit(Sys.unsetenv(c("BERLIN_API_KEY","BERLIN_MODEL","BERLIN_API_STYLE")))
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{
    seen<-NULL; i<-0L; env<-environment(get("agent_plan",envir=environment(run_agent)))
    assign("post_api",function(config,body){i<<-i+1L; seen<<-body$input
      if(i==1) list(output=list(fcall("inspect_dataset",'{"detail":1}',"c1"))) else list(output=list(fmsg(paste("answer",i))))},envir=env)
    session$setInputs(demo=1); session$setInputs(consent=TRUE,prompt="first"); session$setInputs(send=1)
    session$setInputs(prompt="second"); session$setInputs(send=2)
    expect_length(s()$agent$requests,2); expect_true("function_call_output" %in% item_types(seen)); expect_length(chat(),4)
  })
})
test_that("APP-05 | the agent refuses to run without the data-sharing consent box", {
  Sys.setenv(BERLIN_API_KEY="dummy"); on.exit(Sys.unsetenv("BERLIN_API_KEY")); app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{called<-FALSE; env<-environment(get("agent_plan",envir=environment(run_agent)))
    assign("post_api",function(config,body){called<<-TRUE;list(output=list(fmsg("x")))},envir=env)
    session$setInputs(demo=1); session$setInputs(consent=FALSE,prompt="hi"); session$setInputs(send=1)
    expect_false(called); expect_length(s()$agent$steps,0)})
})
test_that("APP-06 | a blocked request tells the user nothing was sent (not a generic API error)", {
  Sys.setenv(BERLIN_API_KEY="dummy"); on.exit(Sys.unsetenv("BERLIN_API_KEY")); app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{called<-FALSE; env<-environment(get("agent_plan",envir=environment(run_agent)))
    assign("post_api",function(config,body){called<<-TRUE;list(output=list(fmsg("x")))},envir=env)
    session$setInputs(demo=1); bc<-colnames(s()$object)[5]
    session$setInputs(consent=TRUE,prompt=paste("what is wrong with",bc)); session$setInputs(send=1)
    expect_false(called); expect_match(tail(chat(),1)[[1]]$content,"Nothing was sent to the model")})
})
test_that("APP-07 | interface buttons reach plugin tools (QC, playbook) through the same registry", {
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{
    session$setInputs(demo=1); session$setInputs(pb_run=1)
    a<-tail(s()$audit,1)[[1]]; expect_equal(a$tool,"run_playbook_audit"); expect_equal(a$status,"OK")
    expect_true(exists("run_playbook_audit",envir=get("registry",envir=environment(run)),inherits=FALSE))
  })
})
test_that("APP-08 | live feed: a finished tool becomes a 'done' step with its tab and an inline plot", {
  s<-fx_run(fx_loaded(),"qc_diagnose",mad_k=3); z<-dispatch(fx_loaded(),"qc_diagnose",list(mad_k=3),"agent")
  it<-agent_live_item(list(kind="tool_result",tool="qc_diagnose",ok="TRUE",content=json(z$result)),s,list(arguments='{"mad_k":3}'))
  expect_equal(it$kind,"done"); expect_equal(it$title,"QC diagnostics"); expect_equal(it$tab,"qc")
  expect_match(it$img,"^data:image/png;base64,"); expect_match(it$detail,"400 cells")
})
test_that("APP-09 | live feed: a refused tool is a 'failed' step with the reason and no tab", {
  z<-dispatch(fx_diagnosed(),"apply_qc_preview",list(preview_id=1L),"agent")
  it<-agent_live_item(list(kind="tool_result",tool="apply_qc_preview",ok="FALSE",content=json(z$result)),fx_diagnosed(),NULL)
  expect_equal(it$kind,"failed"); expect_null(it$tab); expect_true(nzchar(it$detail))
})
test_that("APP-10 | live feed: reasoning shows as 'thinking'; works after clustering; labels are ASCII-safe", {
  it<-agent_live_item(list(kind="reasoning",content="Check depth first."),fx_loaded(),NULL); expect_equal(it$kind,"thinking")
  expect_match(agent_live_state_note(fx_clustered()),"clusters")
  for(k in ls(registry)) expect_false(grepl("[^ -~]",agent_live_label(k)),info=k)
})
test_that("APP-11 | the UI includes the live feed container, its script and the follow-tabs switch", {
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  res<-app$httpHandler(list(PATH_INFO="/",REQUEST_METHOD="GET",QUERY_STRING="",HTTP_HOST="localhost",rook.input=NULL))
  h<-if(is.list(res)) paste(res$content,collapse="") else ""
  if(!nzchar(h)) h<-paste(readLines(file.path(BERLIN_APP_DIR,"app.R")),collapse="\n")
  expect_match(h,'id="agent-live"',fixed=TRUE); expect_match(h,"agent_live.js",fixed=TRUE); expect_match(h,"live_follow",fixed=TRUE)
})
test_that("APP-12 | the demo arrives with confirmed annotation context (no design question needed)", {
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{session$setInputs(demo=1); ctx<-s()$cell_annotation$context
    expect_true(isTRUE(ctx$confirmed)); expect_equal(ctx$organism,"human"); expect_setequal(ctx$expected,c("T","NK","B","Myeloid"))})
})
test_that("APP-13 | QC approval card: one click applies exactly the staged plan; then no card is pending", {
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{
    session$setInputs(demo=1,gate_continue=FALSE)
    ns<-fx_run(s(),"qc_diagnose",mad_k=3); ns<-fx_run(ns,"preview_qc_adaptive",mad_k=3,by_group=1,use_mt=0,remove_doublets=0); s(ns)
    expect_true(gate_qc_pending(s())); keep<-ns$qc_preview$summary$retained
    session$setInputs(gate_qc_approve=1)
    expect_equal(s()$stage,"filtered"); expect_equal(ncol(s()$object),keep); expect_false(gate_qc_pending(s()))
    expect_equal(tail(s()$audit,1)[[1]]$origin,"manual")
  })
})
test_that("APP-14 | identity approval card: approve applies the label as a human review; 'leave unassigned' does not", {
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{
    session$setInputs(demo=1,gate_continue=FALSE)
    ns<-ann_configure(fx_clustered(),"human","blood","unselected","Simulated PBMC-like fixture"); ns<-fx_run(ns,"rank_cell_identities")
    cl<-ns$cell_annotation$ranking$clusters
    for(x in cl[1:2]) ns<-fx_run(ns,"propose_cell_identity",cluster=x$cluster,candidate_id=x$ranking$candidate_id[1]); s(ns)
    expect_length(gate_ann_pending(s()),2)
    session$setInputs(gate_ann=list(cluster=cl[[1]]$cluster,decision="approve"))
    a<-tail(s()$audit,1)[[1]]; expect_equal(a$tool,"review_cell_identity"); expect_equal(a$status,"OK"); expect_equal(a$origin,"manual")
    expect_true(any(s()$object$cluster_label==s()$cell_annotation$proposals[[cl[[1]]$cluster]]$cell_type))
    session$setInputs(gate_ann=list(cluster=cl[[2]]$cluster,decision="unassigned"))
    expect_length(gate_ann_pending(s()),0)
    expect_false(any(s()$object$cluster_label==cl[[2]]$ranking$cell_type[1]))
  })
})
test_that("APP-15 | weak or exception proposals never get a one-click approve", {
  expect_false(gate_ann_one_click(list(eligible=FALSE,requires_exception=FALSE)))
  expect_false(gate_ann_one_click(list(eligible=TRUE,requires_exception=TRUE)))
  expect_true(gate_ann_one_click(list(eligible=TRUE,requires_exception=FALSE)))
})
test_that("APP-16 | the agent still cannot use the approval tools itself", {
  for(t in c("apply_qc_preview","review_cell_identity")) expect_false(isTRUE(registry[[t]]$agent_allowed))
})
test_that("APP-17 | limits default to 30 rounds / 60 calls, are adjustable, and are capped", {
  withr::local_envvar(BERLIN_MAX_ROUNDS=NA,BERLIN_MAX_CALLS=NA); c<-agent_config(); expect_equal(c$max_rounds,30L); expect_equal(c$max_calls,60L)
  withr::local_envvar(BERLIN_MAX_ROUNDS="12",BERLIN_MAX_CALLS="9999"); c<-agent_config(); expect_equal(c$max_rounds,12L); expect_equal(c$max_calls,200L)
})
test_that("APP-18 | when the agent pauses at its limit, a Continue card appears and resumes the work", {
  Sys.setenv(BERLIN_API_KEY="dummy",BERLIN_MAX_ROUNDS="2"); on.exit(Sys.unsetenv(c("BERLIN_API_KEY","BERLIN_MAX_ROUNDS")))
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{
    i<-0L; env<-environment(get("agent_plan",envir=environment(run_agent)))
    assign("post_api",function(config,body){i<<-i+1L
      if(i<=2) list(output=list(fcall("inspect_dataset",'{"detail":1}',paste0("c",i)))) else list(output=list(fmsg("finished")))},envir=env)
    session$setInputs(demo=1); session$setInputs(consent=TRUE,prompt="go"); session$setInputs(send=1)
    expect_true(isTRUE(s()$agent$paused)); expect_match(tail(chat(),1)[[1]]$content,"^The agent paused after 2 model rounds")
    session$setInputs(gate_resume=1)
    expect_false(isTRUE(s()$agent$paused)); expect_equal(tail(chat(),1)[[1]]$content,"finished")
  })
})
test_that("APP-19 | Reference tab offers SingleR for the human demo, and still renders when nothing matches", {
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{
    session$setInputs(demo=1)
    expect_match(output$ref_single_choice$html,'value="hpca"',fixed=TRUE)       # human demo: SingleR references offered
    s(ann_configure(s(),"other","blood","unselected","no matching references")); session$flushReact()
    for(o in c("ref_single_choice","ref_seurat_choice","ref_az_choice")) expect_no_error(output[[o]])
    expect_match(output$ref_single_choice$html,"No species-matched reference",fixed=TRUE)
  })
})
test_that("APP-20 | live feed hides long structured payloads and shortens long arguments", {
  a<-agent_live_args(json(list(check_id="seq_saturation",decision_json=json(list(hypotheses=1:50)))))
  expect_equal(a,"check_id=seq_saturation")
  b<-agent_live_args(json(list(genes=paste(rep("CD3D",30),collapse=","))))
  expect_lt(nchar(b),60); expect_match(b,"^genes=")
})
test_that("APP-21 | agent instructions limit per-check playbook review to explicit requests", {
  expect_match(system_prompt,"only when the user asks to review the playbook",fixed=TRUE)
  expect_match(system_prompt,"at most 5 checks per request",fixed=TRUE)
  expect_false(grepl("PLAYBOOK FIRST",system_prompt,fixed=TRUE))
})
