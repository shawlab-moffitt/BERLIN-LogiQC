# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# AI use & trust tab: local vs external classification, outbound record keeps no content, human-only list is live.
use_app_dir()
test_that("TRUST-01 local and private servers are told apart from external providers", {
  for(b in c("http://localhost:8000/v1","http://127.0.0.1:11434/v1","http://10.2.3.4/v1","http://192.168.1.5:8000","http://172.20.0.2/v1","http://gpu01.local/v1"))
    expect_true(ai_is_local(b),info=b)
  for(b in c("https://api.openai.com/v1","https://api.anthropic.com/v1","https://example.org/v1","http://172.32.0.1/v1"))
    expect_false(ai_is_local(b),info=b)
  expect_match(ai_provider_note("https://api.openai.com/v1"),"30 days")
  expect_match(ai_provider_note("http://localhost:8000/v1"),"do not leave")
})
test_that("TRUST-02 the outbound record keeps destination, size and type only, never content", {
  ai_outbound$events <- list()
  ai_outbound_note("sent","api.openai.com",2048,"Agent step (tool calling)")
  ai_outbound_note("blocked","api.openai.com",NA,"Agent step","table with one row per cell")
  d <- ai_outbound_table()
  expect_equal(nrow(d),2L); expect_equal(d$Status,c("blocked","sent"))
  expect_setequal(names(d),c("Time","Status","Destination","Size (KB)","Request","Reason"))
  expect_equal(d$`Size (KB)`[2],2)
  for(i in 1:600) ai_outbound_note("sent","h",1,"x"); expect_lte(length(ai_outbound$events),500L)
  ai_outbound$events <- list()
})
test_that("TRUST-03 a blocked request is recorded and nothing is sent", {
  ai_outbound$events <- list()
  s <- fx_clustered(); body <- list(model="m",input=list(cells=as.list(setNames(seq_len(ncol(s$object)),colnames(s$object)))))
  expect_gt(length(model_guard_check(body,s)),0L)
  expect_true(all(vapply(ai_outbound$events,`[[`,"","status")!="sent"))
  ai_outbound$events <- list()
})
test_that("TRUST-04 the human-only list comes from the registry", {
  h <- names(Filter(function(t) !isTRUE(t$agent_allowed),as.list(registry)))
  expect_true(all(c("apply_qc_preview","review_cell_identity","set_cluster_labels","subset_cells") %in% h))
  skip_if_not_installed("shiny"); suppressMessages({library(shiny); library(DT)}); expect_true(inherits(ai_trust_ui(),"shiny.tag"))
})
test_that("TRUST-05 connection checks are recorded too", {
  ai_outbound$events <- list()
  cfg <- list(style="chat",base="http://127.0.0.1:9/v1",key="",model="m",no_key_ok=TRUE)
  invisible(api_probe(cfg,timeout=1))
  d <- ai_outbound_table(); expect_equal(nrow(d),1L)
  expect_equal(d$Destination,"127.0.0.1"); expect_match(d$Request,"Connection check")
  ai_outbound$events <- list()
})
