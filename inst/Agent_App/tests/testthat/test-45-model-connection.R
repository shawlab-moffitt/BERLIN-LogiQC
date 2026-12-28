# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Model connection set in the app: OpenAI key, Anthropic Claude key, or a private OpenAI-compatible (vLLM) server.
test_that("CONN-01 session configs: presets, private /v1, key cleaning, keyless private servers", {
  base <- agent_config()
  a <- api_session_config(base,"anthropic","",' "sk-ant-abc" ',"claude-sonnet-5-5")
  expect_equal(a$style,"anthropic"); expect_equal(a$base,"https://api.anthropic.com/v1"); expect_equal(a$key,"sk-ant-abc"); expect_equal(a$source,"session")
  v <- api_session_config(base,"private","http://hpctpa3pc0061:8193/","","Qwen3.8-Flash-Next")
  expect_equal(v$base,"http://hpctpa3pc0061:8193/v1"); expect_equal(v$style,"chat"); expect_true(v$no_key_ok); expect_false(api_insecure_key(v))
  v2 <- api_session_config(base,"private","http://hpctpa3pc0061:8193/v1","Bearer abc","m"); expect_equal(v2$key,"abc"); expect_true(api_insecure_key(v2))
  expect_false(api_insecure_key(api_session_config(base,"private","http://localhost:8000","k","m")))
  o <- api_session_config(base,"openai","","sk-x","gpt-6.1-terra"); expect_equal(o$style,"responses"); expect_equal(o$reasoning_summary,"auto")
  expect_error(api_session_config(base,"private","ftp://x","","m"),"http")
  expect_error(api_session_config(base,"openai","","sk","  "),"Choose a model")
  expect_equal(base$max_rounds,a$max_rounds)   # limits carried over
})
test_that("CONN-02 request headers per provider; the key is never in the URL", {
  a <- api_session_config(agent_config(),"anthropic","","sk-ant-k","claude-haiku-5-5"); r <- api_request(a,"/models")
  expect_equal(r$headers$`anthropic-version`,"2023-06-01"); expect_true("x-api-key" %in% names(r$headers)); expect_false(grepl("sk-ant",r$url))
  v <- api_session_config(agent_config(),"private","http://h:1/v1","","m"); rv <- api_request(v,"/models"); expect_false("Authorization" %in% names(rv$headers))
  o <- api_session_config(agent_config(),"openai","","sk-o","m"); expect_true("Authorization" %in% names(api_request(o,"/models")$headers))
})
test_that("CONN-03 model list and connection check for Claude and a keyless private server (mocked, no network)", {
  mk <- function(ids) function(req) httr2::response(status_code=200,headers=list(`Content-Type`="application/json"),body=charToRaw(json(list(data=lapply(ids,function(i) list(id=i))))))
  a <- api_session_config(agent_config(),"anthropic","","sk-ant-k","claude-sonnet-5-5")
  expect_equal(httr2::with_mocked_responses(mk(c("claude-sonnet-5-5","claude-haiku-5-5")),api_models(a)),c("claude-haiku-5-5","claude-sonnet-5-5"))
  r <- httr2::with_mocked_responses(mk("claude-sonnet-5-5"),api_check(a)); expect_true(r$ok); expect_match(r$message,"Anthropic Claude")
  v <- api_session_config(agent_config(),"private","http://h:1/v1","","Qwen3.8-Flash-Next")
  r2 <- httr2::with_mocked_responses(mk("Qwen3.8-Flash-Next"),api_check(v)); expect_true(r2$ok)
  r3 <- httr2::with_mocked_responses(mk("other"),api_check(v)); expect_false(r3$ok); expect_match(r3$message,"available: other")
  # keyless private server: post_api does not refuse for a missing key
  ok <- httr2::with_mocked_responses(function(req) httr2::response(status_code=200,headers=list(`Content-Type`="application/json"),body=charToRaw('{"choices":[{"message":{"content":"hi"}}]}')),
    post_api(v,llm_body(v,"sys","user"))); expect_equal(llm_text(ok,"chat"),"hi")
})
test_that("CONN-04 Claude Messages: one-shot body/text and the tool loop (tool_use -> tool_result -> answer)", {
  a <- api_session_config(agent_config(),"anthropic","","k","claude-sonnet-5-5")
  b <- llm_body(a,"SYS","USER"); expect_equal(b$system,"SYS"); expect_equal(b$messages[[1]]$role,"user"); expect_true(b$max_tokens>0)
  expect_equal(llm_text(list(content=list(list(type="thinking",thinking="x"),list(type="text",text="answer"))),"anthropic"),"answer")
  bodies <- list(); i <- 0L
  api <- function(config,body) {i <<- i+1L; bodies[[i]] <<- body
    if(i==1) list(content=list(list(type="text",text="Checking."),list(type="tool_use",id="tu_1",name="get_state",input=list())),stop_reason="tool_use")
    else list(content=list(list(type="text",text="Done: 2 clusters.")),stop_reason="end_turn")}
  tr <- trace_new(); r <- agent_plan("how many clusters?",fx_clustered(),a,execute=function(n,args) list(ok=TRUE,clusters=2),api=api,trace=tr)
  expect_equal(as.character(r),"Done: 2 clusters.")
  b1 <- bodies[[1]]; expect_equal(b1$system,system_prompt); expect_true(all(c("name","input_schema") %in% names(b1$tools[[1]])))
  expect_equal(vapply(b1$messages,`[[`,"","role"),"user")
  b2 <- bodies[[2]]; roles <- vapply(b2$messages,`[[`,"","role"); expect_equal(roles,c("user","assistant","user"))
  expect_equal(b2$messages[[3]]$content[[1]]$type,"tool_result"); expect_equal(b2$messages[[3]]$content[[1]]$tool_use_id,"tu_1")
  # memory: the next request replays the earlier turn with alternating roles
  tr2 <- attr(r,"trace"); api2 <- function(config,body) {bodies[["next"]] <<- body; list(content=list(list(type="text",text="ok")))}
  agent_plan("and now?",fx_clustered(),a,execute=function(n,args) list(ok=TRUE),api=api2,trace=tr2)
  rl <- vapply(bodies[["next"]]$messages,`[[`,"","role"); expect_true(all(rl[-1]!=rl[-length(rl)]))
})
test_that("CONN-05 the outbound guard still blocks cell-level data for Claude and private servers", {
  s <- fx_clustered(); a <- api_session_config(agent_config(),"anthropic","","k","claude-sonnet-5-5"); sent <- FALSE
  api <- function(config,body) {sent <<- TRUE; list(content=list(list(type="text",text="x")))}
  expect_error(agent_plan(paste("cells:",paste(colnames(s$object)[1:20],collapse=" ")),s,a,execute=function(n,args) list(ok=TRUE),api=api),"blocked")
  expect_false(sent)
  expect_error(llm_json(s,"sys",paste(colnames(s$object)[1:20],collapse=" "),config=a,send=function(...) stop("sent")),"Withheld")
})

test_that("MC-10 connection failures give the specific reason; restricted keys are verified with a test request", {
  expect_match(api_conn_hint("Failed to perform HTTP request.\nCaused by error:\n! SSL certificate problem: unable to get local issuer certificate"),"certificate.*CURL_CA_BUNDLE")
  expect_match(api_conn_hint("Could not resolve host: api.openai.com"),"could not be found.*HTTPS_PROXY")
  expect_match(api_conn_hint("Timeout was reached"),"did not answer in time")
  expect_match(api_http_hint(401,"Incorrect API key provided: [key]."),"rejected.*401")
  expect_match(api_http_hint(403,"Missing scopes: api.model.read."),"may not list models")
  expect_match(api_http_hint(429,"You exceeded your current quota"),"no usable credit")
  expect_match(api_http_hint(429,"Rate limit reached"),"Rate limit or quota")
  r <- api_redact("Incorrect API key provided: sk-proj-abcdefghijklmnop1234.","sk-proj-abcdefghijklmnop1234"); expect_false(grepl("abcdefghijklmnop",r))
  r <- api_redact("key sk-proj-abcdefghijklmnop1234 bad"); expect_false(grepl("abcdefghijklmnop",r))
  x <- api_models(list(base="ftp://x",key="k",style="responses")); expect_length(x,0); expect_match(attr(x,"reason"),"http")
})
