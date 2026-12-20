# MEM: session memory and decision trace
use_app_dir()
new_tr <- function() list(steps=list(),requests=list(),memory_start=1L)
test_that("MEM-01 | every step kind is recorded in order", {
  api<-mock_responses(list(list(freason("plan it"),fcall("inspect_dataset",'{"detail":1}',"c1")),list(fmsg("done"))))
  r<-agent_plan("q",fx_loaded(),mock_cfg(),execute=function(n,a) list(ok=TRUE),api=api,trace=new_tr())
  k<-vapply(attr(r,"trace")$steps,function(z)z$kind,"")
  expect_equal(k,c("user_request","reasoning","tool_call","tool_result","assistant_answer"))
})
test_that("MEM-02 | a second request receives the first request's calls, results and reasoning", {
  seen<-NULL; api<-mock_responses(list(list(freason("plan"),fcall("inspect_dataset",'{"detail":1}',"c1")),list(fmsg("a1")),list(fmsg("a2"))),record=function(b) seen<<-b$input)
  r1<-agent_plan("q1",fx_loaded(),mock_cfg(),execute=function(n,a) list(ok=TRUE),api=api,trace=new_tr())
  agent_plan("q2",fx_loaded(),mock_cfg(),execute=function(n,a) list(ok=TRUE),api=api,trace=attr(r1,"trace"))
  expect_equal(item_types(seen),c("role:user","reasoning","function_call","function_call_output","message","role:user"))
})
test_that("MEM-03 | replayed earlier requests do not resend the bulky context snapshot", {
  seen<-NULL; api<-mock_responses(list(list(fmsg("a1")),list(fmsg("a2"))),record=function(b) seen<<-b$input)
  r1<-agent_plan("q1",fx_loaded(),mock_cfg(),execute=function(n,a) list(ok=TRUE),api=api,trace=new_tr())
  agent_plan("q2",fx_loaded(),mock_cfg(),execute=function(n,a) list(ok=TRUE),api=api,trace=attr(r1,"trace"))
  expect_false(grepl("aggregate context",seen[[1]]$content)); expect_match(seen[[1]]$content,"Earlier request R1")
})
test_that("MEM-04 | over budget, old tool outputs are elided for the model but kept in the trace", {
  api<-mock_responses(list(list(fcall("inspect_dataset",'{"detail":1}',"c1")),list(fmsg("a1"))))
  r<-agent_plan("q",fx_loaded(),mock_cfg(),execute=function(n,a) list(ok=TRUE,data=strrep("x",5000)),api=api,trace=new_tr()); tr<-attr(r,"trace")
  h<-trace_history(tr,mock_cfg(history_chars=1000)); o<-Filter(function(i) identical(i$type,"function_call_output"),h)
  expect_match(o[[1]]$output,"omitted"); expect_gt(nchar(tr$steps[[3]]$content),5000)
})
test_that("MEM-05 | switching model drops only encrypted reasoning from replay", {
  api<-mock_responses(list(list(freason("p"),fcall("inspect_dataset",'{"detail":1}',"c1")),list(fmsg("a"))))
  r<-agent_plan("q",fx_loaded(),mock_cfg(),execute=function(n,a) list(ok=TRUE),api=api,trace=new_tr())
  h<-trace_history(attr(r,"trace"),mock_cfg(model="other")); expect_false("reasoning" %in% item_types(h)); expect_true("function_call" %in% item_types(h))
})
test_that("MEM-06 | switching API style starts fresh model memory", {
  api<-mock_responses(list(list(fmsg("a"))))
  r<-agent_plan("q",fx_loaded(),mock_cfg(),execute=function(n,a) list(ok=TRUE),api=api,trace=new_tr())
  expect_length(trace_history(attr(r,"trace"),mock_cfg(style="chat")),0)
})
test_that("MEM-07 | an API failure keeps steps and leaves calls/results paired", {
  tr<-new_tr(); api<-mock_responses(list(list(fcall("inspect_dataset",'{"detail":1}',"c1"))))
  expect_error(agent_plan("q",fx_loaded(),mock_cfg(),execute=function(n,a) list(ok=TRUE),api=api,trace=tr,on_trace=function(x) tr<<-x))
  expect_equal(tail(tr$steps,1)[[1]]$kind,"error"); it<-item_types(tr$requests[[1]]$items)
  expect_equal(sum(it=="function_call"),sum(it=="function_call_output"))
})
test_that("MEM-08 | calls beyond the limit are recorded as not executed and stay paired", {
  api<-mock_responses(list(list(fcall("inspect_dataset",'{"detail":1}',"a"),fcall("inspect_dataset",'{"detail":1}',"b"))))
  r<-agent_plan("q",fx_loaded(),mock_cfg(max_calls=1L),execute=function(n,a) list(ok=TRUE),api=api,trace=new_tr()); tr<-attr(r,"trace")
  res<-Filter(function(z) z$kind=="tool_result",tr$steps); expect_length(res,2); expect_match(res[[2]]$content,"Not executed")
})
test_that("MEM-09 | loading a new dataset keeps the record but resets model memory", {
  api<-mock_responses(list(list(fmsg("a"))))
  s<-fx_loaded(); r<-agent_plan("q",s,mock_cfg(),execute=function(n,a) list(ok=TRUE),api=api,trace=s$agent); s$agent<-attr(r,"trace")
  d<-demo_data(); s2<-load_counts(s,d$counts,"new",d$meta)
  expect_equal(length(s2$agent$steps),length(s$agent$steps)); expect_length(trace_history(s2$agent,mock_cfg()),0)
})
test_that("MEM-10 | Chat style records reasoning_content but never sends it back", {
  n<-0L; last<-NULL
  api<-function(config,body){n<<-n+1L; last<<-body
    if(n==1) list(choices=list(list(message=list(content=NULL,reasoning_content="think",tool_calls=list(list(id="t",type="function",`function`=list(name="inspect_dataset",arguments='{"detail":1}')))))))
    else list(choices=list(list(message=list(content="ok"))))}
  r<-agent_plan("q",fx_loaded(),mock_cfg(style="chat"),execute=function(n,a) list(ok=TRUE),api=api,trace=new_tr())
  expect_true(any(vapply(attr(r,"trace")$steps,function(z) z$kind=="reasoning",TRUE)))
  expect_null(last$messages[[3]]$reasoning_content)
})
