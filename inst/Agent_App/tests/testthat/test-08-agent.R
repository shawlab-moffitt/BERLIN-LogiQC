# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# AGT: tool-calling loop with scripted (mock) models, both API styles
use_app_dir()
exec_on <- function(env) function(n,a) {z<-dispatch(env$s,n,a,"agent"); env$s<-z$state; z$result}
test_that("AGT-01 | Responses API: a tool result is fed back and the final text is returned", {
  e<-new.env(); e$s<-fx_loaded(); last<-NULL
  api<-mock_responses(list(list(fcall("inspect_dataset",'{"detail":1}',"c1")),list(fmsg("done"))),record=function(b) last<<-b)
  ans<-agent_plan("hi",e$s,mock_cfg(),execute=exec_on(e),api=api)
  expect_equal(as.character(ans),"done"); expect_equal(tail(last$input,1)[[1]]$type,"function_call_output")
})
test_that("AGT-02 | Chat Completions API: tool messages are returned to the model", {
  e<-new.env(); e$s<-fx_loaded(); n<-0L; last<-NULL
  api<-function(config,body){n<<-n+1L; last<<-body
    if(n==1) list(choices=list(list(message=list(content=NULL,tool_calls=list(list(id="t1",type="function",`function`=list(name="inspect_dataset",arguments='{"detail":1}')))))))
    else list(choices=list(list(message=list(content="ok"))))}
  ans<-agent_plan("hi",e$s,mock_cfg(style="chat"),execute=exec_on(e),api=api)
  expect_equal(as.character(ans),"ok"); expect_equal(tail(last$messages,1)[[1]]$role,"tool")
})
test_that("AGT-03 | the agent can chain a multi-step pipeline in one request", {
  e<-new.env(); e$s<-fx_filtered()
  api<-mock_responses(list(list(fcall("normalize",'{"nfeatures":200}')),list(fcall("pca",'{"npcs":15}')),
    list(fcall("cluster_umap",'{"dims":12,"resolution":0.5,"k":15}')),list(fmsg("clustered"))))
  agent_plan("run pipeline",e$s,mock_cfg(),execute=exec_on(e),api=api); expect_equal(e$s$stage,"clustered")
})
test_that("AGT-04 | malformed JSON arguments are rejected without running the tool", {
  e<-new.env(); e$s<-fx_loaded(); out<-NULL
  api<-mock_responses(list(list(fcall("qc_diagnose","not json")),list(fmsg("x"))),record=function(b) out<<-b)
  agent_plan("x",e$s,mock_cfg(),execute=exec_on(e),api=api)
  expect_match(tail(out$input,1)[[1]]$output,"Invalid function invocation"); expect_null(e$s$qc_diagnostics)
})
test_that("AGT-05 | a hallucinated tool name is refused", {
  e<-new.env(); e$s<-fx_loaded(); out<-NULL
  api<-mock_responses(list(list(fcall("delete_all_files","{}")),list(fmsg("x"))),record=function(b) out<<-b)
  agent_plan("x",e$s,mock_cfg(),execute=exec_on(e),api=api); expect_match(tail(out$input,1)[[1]]$output,'"ok":false')
})
test_that("AGT-06 | the per-request tool-call limit stops execution", {
  e<-new.env(); e$s<-fx_loaded(); k<-0L
  ex<-function(n,a){k<<-k+1L; list(ok=TRUE)}
  api<-mock_responses(rep(list(list(fcall("inspect_dataset",'{"detail":1}'))),10))
  ans<-agent_plan("loop",e$s,mock_cfg(max_calls=3L,max_rounds=10L),execute=ex,api=api)
  expect_equal(k,3L); expect_match(ans,"paused after 3 tool calls")
})
test_that("AGT-07 | the round limit stops an endless model", {
  api<-mock_responses(rep(list(list(fcall("inspect_dataset",'{"detail":1}'))),10))
  ans<-agent_plan("loop",fx_loaded(),mock_cfg(max_rounds=2L,max_calls=50L),execute=function(n,a) list(ok=TRUE),api=api)
  expect_match(ans,"paused after 2 model rounds")
})
test_that("AGT-08 | the agent cannot apply QC even if the model asks to", {
  e<-new.env(); e$s<-fx_run(fx_diagnosed(),"preview_qc_global",min_features=20,max_features=500,max_mt=20,use_mt=1)
  api<-mock_responses(list(list(fcall("apply_qc_preview",sprintf('{"preview_id":%d}',e$s$qc_preview$id))),list(fmsg("x"))))
  agent_plan("approve",e$s,mock_cfg(),execute=exec_on(e),api=api); expect_equal(e$s$stage,"loaded")
})
test_that("AGT-09 | each request sends a fresh aggregate context and the system prompt", {
  b<-NULL; api<-mock_responses(list(list(fmsg("x"))),record=function(x) b<<-x)
  agent_plan("hi",fx_clustered(),mock_cfg(),execute=function(n,a) list(ok=TRUE),api=api)
  expect_match(b$input[[1]]$content,"Current aggregate context"); expect_match(b$input[[1]]$content,'"stage":"clustered"')
  expect_match(b$instructions,"BERLIN")
})
test_that("AGT-10 | aggregate context sent to the model contains no raw cell barcodes", {
  ctx<-json(aggregate_context(fx_clustered())); expect_false(grepl("demo_1[0-9]{2}",ctx))
})
test_that("AGT-11 | an API without a key is refused before any network call", {
  expect_error(post_api(list(style="responses",model="m",base="https://example.invalid/v1",key=""),list()),"No API key")
})
test_that("AGT-12 | non-HTTP API base URLs are refused", {
  expect_error(post_api(list(style="chat",model="m",base="file:///etc",key="k"),list()),"HTTP")
})
