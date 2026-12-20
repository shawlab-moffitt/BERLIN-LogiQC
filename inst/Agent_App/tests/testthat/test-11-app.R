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
