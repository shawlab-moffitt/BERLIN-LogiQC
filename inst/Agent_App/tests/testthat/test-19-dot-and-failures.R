# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# DOT: marker dot heatmap.  FAIL: the agent learns why a tool failed, does not retry it, and stops after repeated failures.
use_app_dir()
test_that("DOT-01 | top markers per cluster: each gene once, ordered by cluster, all upregulated", {
  s<-fx_annotated(); tm<-be_top_markers(s,3); expect_false(anyDuplicated(tm$gene)>0)
  m<-s$markers; expect_true(all(m$avg_log2FC[match(paste(tm$cluster,tm$gene),paste(m$cluster,m$gene))]>0))
  expect_true(all(table(tm$cluster)<=3)); expect_equal(unique(tm$cluster),unique(tm$cluster)[order(as.numeric(unique(tm$cluster)))])
})
test_that("DOT-02 | the agent tool draws a labelled, z-scored dot heatmap and it saves as PNG and PDF", {
  z<-dispatch(fx_annotated(),"run_marker_dotplot",list(top_n=2),"agent"); expect_true(z$result$ok); s<-z$state
  d<-s$berlin$dotplot; expect_equal(nrow(d$table),length(d$genes)*length(unique(d$table$cluster)))
  p<-be_dot_fig(s,"scaled",style="basic"); b<-ggplot2::ggplot_build(p); expect_true(all(abs(b$data[[1]]$colour!="")))
  expect_true(any(grepl(" \u00b7 ",levels(p$data$cluster))))            # identity labels
  for(ext in c("png","pdf")) {f<-tempfile(fileext=paste0(".",ext)); ggplot2::ggsave(f,p,width=6,height=4,device=if(ext=="pdf") grDevices::cairo_pdf else "png"); expect_gt(file.size(f),1000)}
  expect_length(model_guard_check(z$result,s),0)
})
test_that("DOT-03 | your own gene list still works and missing genes are listed", {
  s<-fx_run(fx_annotated(),"run_berlin_dotplot",genes="CD3E,MS4A1,NOTAGENE"); expect_equal(s$berlin$dotplot$missing,"NOTAGENE"); expect_s3_class(be_dot_fig(s,"mean"),"ggplot")
})
test_that("FAIL-01 | a stage failure tells the model why, without local details", {
  z<-dispatch(new_state(),"get_playbook_step",list(step=1),"agent"); expect_false(z$result$ok)
  expect_match(z$result$error,"needs the 'loaded' stage"); expect_match(z$result$error,"No dataset is loaded")
  e<-safe_tool_error("cannot open file '/Users/x/secret.rds'",new_state(),"run_singler"); expect_false(grepl("secret|/Users",e))
})
test_that("FAIL-02 | the agent is only offered tools usable at the current stage, and the list grows as the stage advances", {
  first<-NULL; e<-new.env(); e$s<-new_state()
  api<-mock_responses(list(list(fmsg("Please load a dataset."))),record=function(b) if(is.null(first)) first<<-b)
  agent_plan("analyse everything",e$s,mock_cfg(),execute=function(n,a) NULL,api=api)
  offered<-vapply(first$tools,function(t) t$name,""); expect_true("inspect_dataset" %in% offered); expect_false(any(c("get_playbook_step","normalize","run_scflowgate") %in% offered))
  e$s<-fx_filtered(); seen<-list()
  api2<-mock_responses(list(list(fcall("normalize",'{"nfeatures":200}')),list(fcall("pca",'{"npcs":15}')),list(fmsg("ok"))),record=function(b) seen[[length(seen)+1]]<<-vapply(b$tools,function(t) t$name,""))
  agent_plan("go",e$s,mock_cfg(),execute=function(n,a){z<-dispatch(e$s,n,a,"agent");e$s<-z$state;z$result},api=api2)
  expect_false("pca" %in% seen[[1]]); expect_true("pca" %in% seen[[2]]); expect_equal(e$s$stage,"embedded")
})
test_that("FAIL-03 | an identical failing call is not run again, and three failures in a row stop the request with the reason", {
  e<-new.env(); e$s<-fx_loaded(); runs<-0L; out<-NULL
  api<-mock_responses(list(list(fcall("normalize",'{}')),list(fcall("normalize",'{}')),list(fcall("pca",'{}')),list(fmsg("never reached"))),record=function(b) out<<-b)
  ans<-agent_plan("x",e$s,mock_cfg(),execute=function(n,a){runs<<-runs+1L;z<-dispatch(e$s,n,a,"agent");e$s<-z$state;z$result},api=api)
  expect_equal(runs,2L)                                   # the repeated normalize call was not executed
  expect_match(as.character(ans),"^\\[STOPPED\\]"); expect_match(as.character(ans),"stage")
})
