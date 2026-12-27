# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# CTX: draft the experimental context from a paper's methods text (researcher saves it)
use_app_dir()
ctx_methods_text <- paste("Bcl11b fl/fl mice were crossed with E8i-Cre mice to generate CD8 T cell specific Bcl11b knockout (KO) mice on a C57BL/6 background;",
  "Cre-negative littermates served as wild type (WT). ID8 ovarian tumor cells were injected intraperitoneally. Tumor-infiltrating lymphocytes were isolated",
  "and CD45+CD3+CD8+ cells were sorted by FACS. Libraries were prepared with the 10x Genomics Chromium Single Cell 3' v3.1 kit and sequenced on a NovaSeq 6000.")
ctx_state <- function() {s<-fx_loaded(); s$raw$genotype<-rep(c("KO","WT"),length.out=ncol(s$raw)); s}
test_that("CTX-01 | offline extraction drafts species, specimen, sorting, platform, model and condition column", {
  f<-ctx_draft_from_methods(ctx_state(),ctx_methods_text)$context_draft$fields
  expect_equal(f$species,"mouse"); expect_equal(f$organism,"mouse"); expect_equal(f$specimen,"tumor"); expect_equal(f$enrichment,"cd8_t")
  expect_match(f$chemistry,"v3.1",fixed=TRUE); expect_equal(f$condition_field,"genotype"); expect_match(f$model,"Bcl11b")
})
test_that("CTX-02 | values outside the allowed choices or metadata columns are dropped, not guessed", {
  z<-ctx_validate(list(specimen="ovary ascites",enrichment="CD8 sorted",modality="scRNA",batch_field="no_such_column",expected="Martian cell, T",organism="zebrafish"),ctx_state())
  expect_null(z$fields$specimen); expect_null(z$fields$enrichment); expect_null(z$fields$modality); expect_null(z$fields$batch_field); expect_null(z$fields$organism)
})
test_that("CTX-03 | model draft sends only the methods text and column names, and passes the data guard", {
  sent<-NULL; reply<-'{"species":"mouse (C57BL/6)","organism":"mouse","specimen":"tumor","enrichment":"t_cell","condition_field":"genotype","batch_field":"sample_id","question":"Effect of Bcl11b loss in CD8 TILs","evidence":{"species":"C57BL/6 background"}}'
  send<-function(config,body) {sent<<-body; list(output=list(list(type="message",content=list(list(type="output_text",text=reply)))))}
  cfg<-list(style="responses",model="mock-model",base="https://x",key="k")
  s<-ctx_draft_from_methods(ctx_state(),ctx_methods_text,use_model=TRUE,config=cfg,send=send); d<-s$context_draft
  expect_match(d$source,"Model mock-model"); expect_equal(d$fields$batch_field,"sample_id"); expect_equal(d$fields$evidence %||% d$evidence$species,"C57BL/6 background")
  expect_match(d$fields$chemistry,"v3.1",fixed=TRUE)                       # gap filled by the offline extraction
  expect_length(model_guard_check(sent,s),0); txt<-json(sent)
  expect_false(any(vapply(head(colnames(s$raw),50),function(b) grepl(b,txt,fixed=TRUE),TRUE)))
})
test_that("CTX-04 | when the model fails, the offline draft is used and the reason is shown", {
  send<-function(config,body) stop("API request failed.")
  d<-ctx_draft_from_methods(ctx_state(),ctx_methods_text,use_model=TRUE,config=list(style="chat",model="m",base="https://x",key="k"),send=send)$context_draft
  expect_match(d$source,"model unavailable"); expect_equal(d$fields$specimen,"tumor")
})
test_that("CTX-05 | a draft never saves or confirms the context", {
  s0<-ctx_state(); s<-ctx_draft_from_methods(s0,ctx_methods_text)
  expect_identical(s$playbook$context,s0$playbook$context); expect_identical(s$cell_annotation$context,s0$cell_annotation$context)
  expect_false(any(grepl("configure|confirm|save",ls(registry)[vapply(ls(registry),function(k) isTRUE(registry[[k]]$agent_allowed),TRUE)])))
})
test_that("CTX-06 | the agent can propose a context draft from methods it read in the chat", {
  z<-dispatch(ctx_state(),"propose_study_context",list(context_json='{"species":"mouse","specimen":"tumor","condition_field":"genotype","evidence":{"specimen":"ID8 ovarian tumor"}}'),"agent")
  expect_true(z$result$ok); expect_equal(z$state$context_draft$fields$specimen,"tumor"); expect_match(z$state$context_draft$source,"agent")
  expect_false(dispatch(ctx_state(),"propose_study_context",list(context_json="not json"),"agent")$result$ok)
})
test_that("CTX-07 | the Playbook button fills the forms and shows the draft for review", {
  app<-shiny::shinyAppDir(BERLIN_APP_DIR)
  shiny::testServer(app,{
    session$setInputs(demo=1,consent=FALSE); before<-s()$playbook$context; session$setInputs(ctx_methods=ctx_methods_text); session$setInputs(ctx_fill=1)
    expect_equal(s()$context_draft$fields$specimen,"tumor"); expect_match(output$ctx_draft_ui$html,"not saved yet",fixed=TRUE)
    expect_identical(s()$playbook$context,before)
  })
})
