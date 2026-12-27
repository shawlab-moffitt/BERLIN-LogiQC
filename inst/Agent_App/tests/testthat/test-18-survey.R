# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# SURV: survey every applicable method locally (no model), then one restricted evaluation pass
use_app_dir()
test_that("SURV-01 | from a loaded dataset the survey runs QC diagnostics and previews, and stops before filtering", {
  s<-run_survey(fx_loaded()); v<-s$survey$steps
  expect_equal(s$stage,"loaded"); expect_true(all(c("compare_qc_candidates","preview_qc_adaptive","run_playbook_audit") %in% v$tool[v$status=="done"]))
  expect_true(v$status[v$tool=="qc_diagnose"]=="done"||v$note[v$tool=="qc_diagnose"]=="already run")
  expect_equal(v$status[v$tool=="score_doublets"],"skipped"); expect_match(v$note[v$tool=="score_doublets"],"expected doublet fraction")
  expect_false(is.null(s$qc_preview)); expect_match(s$survey$stop_reason,"approve")
  expect_false(any(vapply(s$audit,function(a) identical(a$tool,"apply_qc_preview"),TRUE)))
  expect_true(all(v$status[v$tool %in% c("normalize","pca","cluster_umap")]=="skipped"))
})
test_that("SURV-02 | after QC approval the survey runs the pipeline and all annotation methods it can", {
  s<-ann_configure(fx_filtered(),"human","blood","unselected","Simulated PBMC-like fixture")
  s<-run_survey(s); v<-s$survey$steps; done<-v$tool[v$status=="done"]
  expect_equal(s$stage,"clustered")
  expect_true(all(c("normalize","pca","cluster_umap","run_cluster_level_markers","find_markers","rank_cell_identities","run_scflowgate","compare_annotation_methods") %in% done))
  expect_equal(s$survey$stop_reason,""); expect_true(all(v$seconds[v$status=="done"]>=0))
})
test_that("SURV-03 | without a confirmed annotation context the survey clusters, then says what to confirm", {
  s<-run_survey(fx_filtered()); v<-s$survey$steps
  expect_equal(s$stage,"clustered"); expect_equal(v$status[v$tool=="rank_cell_identities"],"skipped")
  expect_match(s$survey$stop_reason,"annotation context")
})
test_that("SURV-04 | approval-only tools are refused for the survey origin", {
  s<-fx_loaded(); if(is.null(s$qc_diagnostics)) s<-fx_run(s,"qc_diagnose",mad_k=3); s<-fx_run(s,"preview_qc_global",min_features=20,max_features=500,max_mt=20,use_mt=1)
  z<-dispatch(s,"apply_qc_preview",list(preview_id=s$qc_preview$id),"survey"); expect_false(z$result$ok); expect_equal(z$state$stage,"loaded")
})
test_that("SURV-05 | the survey record sent to the model is aggregate only and passes the data guard", {
  s<-run_survey(fx_loaded()); ctx<-aggregate_context(s)
  expect_false(is.null(ctx$survey)); expect_setequal(names(ctx$survey$steps),c("phase","tool","status","note")); expect_length(model_guard_check(ctx,s),0)
})
test_that("SURV-06 | the evaluation pass offers only read-only tools plus proposing, and refuses re-running methods", {
  e<-new.env(); e$s<-run_survey(ann_configure(fx_filtered(),"human","blood","unselected","fixture")); first<-NULL; out<-NULL
  api<-mock_responses(list(list(fcall("run_scflowgate",'{}',"x1")),list(fmsg("evaluation done"))),record=function(b) {if(is.null(first)) first<<-b; out<<-b})
  ans<-agent_plan(survey_eval_prompt(e$s),e$s,mock_cfg(),execute=function(n,a) {z<-dispatch(e$s,n,a,"agent");e$s<-z$state;z$result},api=api,allowed_tools=survey_eval_tools())
  offered<-vapply(first$tools,function(t) t$name,"")
  expect_false(any(c("run_scflowgate","normalize","cluster_umap","run_singler") %in% offered)); expect_true(all(c("propose_cell_identity","compare_annotation_methods") %in% offered))
  expect_match(tail(out$input,1)[[1]]$output,"Not available in this evaluation pass"); expect_equal(as.character(ans),"evaluation done")
  expect_match(survey_eval_prompt(e$s),"run_scflowgate")
})
test_that("SURV-07 | the agent panel's survey button runs locally without the model", {
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{
    session$setInputs(demo=1,consent=FALSE,survey_mode="each",live_follow=FALSE); session$setInputs(survey_run=1)
    expect_false(is.null(s()$survey)); expect_equal(s()$stage,"loaded"); expect_true(any(s()$survey$steps$status=="done"))
    expect_equal(s()$survey$mode,"none")   # step evaluation needs the model; without consent it runs locally only
  })
})
test_that("SURV-08 | evaluate-each-step mode checks each phase and can stop the survey", {
  seen<-character()
  stop_at_clustering<-function(st,phase,tab) {seen<<-c(seen,phase); list(state=st,stop=phase=="clustering",note="Clusters follow depth; fix QC first.")}
  s<-run_survey(ann_configure(fx_filtered(),"human","blood","unselected","fixture"),after_phase=stop_at_clustering); v<-s$survey$steps
  expect_equal(s$survey$mode,"each"); expect_equal(seen,c("qc","clustering"))   # QC phase = the playbook audit here
  expect_true(all(v$status[v$phase=="annotation"]=="skipped")); expect_true(all(grepl("stopped by the step evaluation",v$note[v$phase=="annotation"])))
  expect_match(s$survey$stop_reason,"Clustering phase"); expect_equal(s$survey$evaluations[[2]]$verdict,"STOP")
  expect_equal(survey_context(s)$step_evaluations[[2]]$verdict,"STOP"); expect_equal(s$stage,"clustered")
})
test_that("SURV-09 | step evaluations see one phase, get read-only tools, and the verdict is read from the first line", {
  s<-run_survey(fx_loaded()); tab<-s$survey$steps[s$survey$steps$phase=="qc",]
  p<-survey_phase_prompt(s,"qc",tab); expect_match(p,"QC phase"); expect_match(p,"\\[CONTINUE\\] or \\[STOP\\]")
  expect_false(any(c("propose_cell_identity","normalize","run_scflowgate") %in% survey_phase_tools()))
  expect_true(survey_verdict_stop("[STOP]\nCapture 2 failed")); expect_false(survey_verdict_stop("[CONTINUE] fine")); expect_false(survey_verdict_stop("Looks fine [STOP] later"))
  calls<-character(); r<-run_survey(fx_loaded(),after_phase=function(st,ph,tb) {calls<<-c(calls,ph); list(state=st,stop=FALSE,note="ok")})
  expect_equal(calls,"qc"); expect_equal(r$survey$evaluations[[1]]$verdict,"CONTINUE")
})
test_that("SURV-CL | Autopilot and the survey cluster with the sidebar's resolution, PCs, neighbours and levels", {
  p<-survey_plan(); step<-function(t) Filter(function(x) x$tool==t,p)[[1]]
  s<-fx_clustered(); s$pending_cluster_settings<-list(dims=12,resolution=1,k=15,levels="0.3,1"); s$pending_pca_settings<-list(npcs=25)
  expect_equal(step("cluster_umap")$args(s),list(dims=12,resolution=1,k=15,levels="0.3,1"))
  expect_equal(step("pca")$args(s),list(npcs=25))
  e<-fx_run(fx_run(fx_run(fx_filtered(),"normalize",nfeatures=200,method="lognorm"),"pca",npcs=15),"cluster_umap",dims=12,resolution=1,k=15,levels="0.3,1")
  expect_equal(e$clustering$active,1); expect_setequal(e$clustering$levels,c(0.3,1))
})
