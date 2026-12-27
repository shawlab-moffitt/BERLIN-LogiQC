# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Run from the app directory: Rscript tests/agent_memory_smoke.R
# Offline mock-API tests of session-long agent memory and the decision trace.
suppressMessages({library(Seurat);library(Matrix);library(ggplot2)})
for(f in c("engine","qc","playbook","annotation","reference","berlin_extensions","registry","agent","views","qc_views","berlin_views","report")) source(paste0("R/",f,".R"))
for(f in sort(list.files("plugins",pattern="\\.R$",full.names=TRUE))) source(f)
d<-demo_data(); s<-load_counts(new_state(),d$counts,"simulated demo",d$meta)
stopifnot(length(s$agent$steps)==0)
exec<-function(n,a){z<-dispatch(s,n,a,"agent");s<<-z$state;z$result}
keep<-function(tr) s$agent<<-tr
types<-function(xs) vapply(xs,function(i) if(!is.null(i$type)) i$type else paste0("role:",i$role),character(1))

## Responses API: request 1 uses a tool with reasoning; request 2 must see all of it.
n<-0L; seen2<-NULL
mock<-function(config,body){n<<-n+1L
  if(n==1) { stopifnot(identical(body$reasoning$summary,"auto"),length(body$input)==1)
    return(list(output=list(list(type="reasoning",id="rs1",summary=list(list(type="summary_text",text="Check depth first.")),encrypted_content="ENC1"),
                            list(type="function_call",id="fc1",name="inspect_dataset",arguments='{"detail":1}',call_id="c1"))))}
  if(n==2) { stopifnot(tail(body$input,1)[[1]]$type=="function_call_output")
    return(list(output=list(list(type="reasoning",id="rs2",summary=list(),encrypted_content="ENC2"),
      list(type="message",id="m1",content=list(list(type="output_text",text="400 cells; depth looks fine.")))))) }
  seen2<<-body$input
  list(output=list(list(type="message",id="m2",content=list(list(type="output_text",text="Yes, earlier I inspected the dataset.")))))
}
cfg<-list(style="responses",model="m1",max_rounds=4L,max_calls=5L,history_chars=600000,reasoning_summary="auto")
a1<-agent_plan("How deep are the cells?",s,cfg,execute=exec,api=mock,trace=s$agent,on_trace=keep)
stopifnot(a1=="400 cells; depth looks fine.",length(s$agent$requests)==1)
k<-vapply(s$agent$steps,function(z)z$kind,"")
stopifnot(identical(k,c("user_request","reasoning","tool_call","tool_result","reasoning","assistant_answer")))
stopifnot(grepl("Check depth first",s$agent$steps[[2]]$content),grepl("no readable summary",s$agent$steps[[5]]$content))
stopifnot(s$agent$steps[[3]]$tool=="inspect_dataset",s$agent$steps[[4]]$ok=="TRUE")
a2<-agent_plan("What did you check before?",s,cfg,execute=exec,api=mock,trace=s$agent,on_trace=keep)
t2<-types(seen2)
stopifnot(identical(t2,c("role:user","reasoning","function_call","function_call_output","reasoning","message","role:user")))
stopifnot(grepl("Earlier request R1",seen2[[1]]$content),!grepl("aggregate context",seen2[[1]]$content))
stopifnot(grepl("Current aggregate context",seen2[[7]]$content))
stopifnot(length(s$agent$requests)==2,length(s$agent$steps)==8)
cat("Responses memory across requests: OK\n")

## Model change drops encrypted reasoning but keeps calls/results.
n<-2L; a3<-agent_plan("again",s,modifyList(cfg,list(model="m2")),execute=exec,api=mock,trace=s$agent,on_trace=keep)
stopifnot(!"reasoning" %in% types(seen2),"function_call_output" %in% types(seen2))
cat("Model switch drops only encrypted reasoning: OK\n")

## Budget: tiny history budget elides old tool outputs in the model context only.
full_size<-sum(vapply(s$agent$requests,function(r) nchar(json(r$items)),numeric(1)))
n<-2L; a4<-agent_plan("budget",s,modifyList(cfg,list(history_chars=full_size-50)),execute=exec,api=mock,trace=s$agent,on_trace=keep)
outs<-Filter(function(i) identical(i$type,"function_call_output"),seen2)
stopifnot(length(outs)>=1,grepl("omitted",outs[[1]]$output))
full<-Filter(function(z) z$kind=="tool_result",s$agent$steps)[[1]]
stopifnot(!grepl("omitted",full$content),nchar(full$content)>1000)
cat("Budget elision is model-only; local trace keeps full results: OK\n")

## Tool-call limit: every call in the batch gets a paired output.
s2<-s; s2$agent<-list(steps=list(),requests=list(),memory_start=1L); n<-0L
lim<-function(config,body){n<<-n+1L
  if(n==1) return(list(output=list(list(type="function_call",name="inspect_dataset",arguments='{"detail":1}',call_id="a"),
                                   list(type="function_call",name="inspect_dataset",arguments='{"detail":1}',call_id="b"))))
  ids<-vapply(Filter(function(i) identical(i$type,"function_call_output"),body$input),function(i)i$call_id,"")
  stopifnot(setequal(ids,c("a","b"))); list(output=list(list(type="message",content=list(list(type="output_text",text="ok")))))}
r<-agent_plan("limit",s2,modifyList(cfg,list(max_calls=1L)),execute=function(n,a) dispatch(s2,n,a,"agent")$result,api=lim,trace=s2$agent)
tr<-attr(r,"trace"); stopifnot(grepl("paused after",r))
res<-Filter(function(z)z$kind=="tool_result",tr$steps); stopifnot(length(res)==2,grepl("Not executed",res[[2]]$content))
r2<-agent_plan("after limit",s2,cfg,execute=function(n,a) list(ok=TRUE),api=lim,trace=tr)
cat("Tool-call limit keeps calls and outputs paired: OK\n")

## API failure mid-request keeps the record and valid memory.
n<-0L; fail<-function(config,body){n<<-n+1L
  if(n==1) return(list(output=list(list(type="function_call",name="inspect_gene",arguments='{"gene":"CD3D"}',call_id="g"))))
  stop("network down")}
before<-length(s$agent$steps)
e<-try(agent_plan("fail",s,cfg,execute=exec,api=fail,trace=s$agent,on_trace=keep),silent=TRUE)
stopifnot(inherits(e,"try-error"),tail(s$agent$steps,1)[[1]]$kind=="error",length(s$agent$steps)>before+2)
last<-tail(s$agent$requests,1)[[1]]$items
stopifnot(sum(types(last)=="function_call")==sum(types(last)=="function_call_output"))
cat("Failure keeps steps and paired memory: OK\n")

## Chat Completions: tool messages and prior turns replayed; reasoning_content recorded but not resent.
s3<-s; s3$agent<-list(steps=list(),requests=list(),memory_start=1L); n<-0L; seenc<-NULL
cm<-function(config,body){n<<-n+1L
  if(n==1) return(list(choices=list(list(message=list(role="assistant",content=NULL,reasoning_content="Need gene detail.",
     tool_calls=list(list(id="t1",type="function",`function`=list(name="inspect_dataset",arguments='{"detail":1}'))))))))
  if(n==2) return(list(choices=list(list(message=list(content="Done.")))))
  seenc<<-body$messages; list(choices=list(list(message=list(content="I remember."))))}
ccfg<-list(style="chat",model="v",max_rounds=4L,max_calls=5L,history_chars=600000)
x<-agent_plan("first",s3,ccfg,execute=function(n,a) dispatch(s3,n,a,"agent")$result,api=cm,trace=s3$agent); tr<-attr(x,"trace")
stopifnot(any(vapply(tr$steps,function(z)z$kind=="reasoning"&&grepl("gene detail",z$content),TRUE)))
y<-agent_plan("second",s3,ccfg,execute=function(n,a) list(ok=TRUE),api=cm,trace=tr)
roles<-vapply(seenc,function(m)m$role,"")
stopifnot(identical(roles,c("system","user","assistant","tool","assistant","user")),is.null(seenc[[3]]$reasoning_content))
cat("Chat Completions memory: OK\n")

## A new dataset keeps the record but starts fresh model memory; report shows the trace.
s4<-load_counts(s,d$counts,"simulated demo 2",d$meta)
stopifnot(length(s4$agent$steps)==length(s$agent$steps),length(trace_history(s4$agent,cfg))==0)
f<-tempfile(fileext=".html");write_report(s,f);h<-paste(readLines(f),collapse="")
stopifnot(grepl("Agent decision trace",h,fixed=TRUE),grepl("Check depth first",h,fixed=TRUE));unlink(f)
cat("Agent memory smoke tests passed.\n")
