# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# REG: tool registry, argument validation, stage guards and audit
use_app_dir()
test_that("REG-01 | 99 tools are registered, 93 callable by the agent", {
  n<-ls(registry); expect_equal(length(n),99)
  expect_equal(sum(vapply(n,function(k) isTRUE(registry[[k]]$agent_allowed),TRUE)),93)
})
test_that("REG-02 | human-only tools are exactly QC apply, QC version restore, identity review, cluster labels and subsetting", {
  h<-sort(Filter(function(k) !isTRUE(registry[[k]]$agent_allowed),ls(registry)))
  expect_equal(h,c("apply_qc_preview","restore_all_cells","restore_qc_version_preview","review_cell_identity","set_cluster_labels","subset_cells"))
})
test_that("REG-03 | every tool declares a valid stage and named parameters with type", {
  for(k in ls(registry)) {t<-registry[[k]]; expect_true(t$stage %in% stages,info=k)
    for(p in t$params) expect_true(p$type %in% c("number","integer","string"),info=k)}
})
test_that("REG-04 | agent tool schemas are valid JSON with additionalProperties=false", {
  for(style in c("chat","responses")) {sc<-tool_schemas(style); expect_length(sc,93)
    js<-json(sc); expect_true(jsonlite::validate(js))
    f<-if(style=="chat") sc[[1]]$`function` else sc[[1]]; expect_false(f$parameters$additionalProperties)}
  expect_false(any(c("apply_qc_preview","review_cell_identity") %in% vapply(tool_schemas("responses"),function(x)x$name,"")))
})
test_that("REG-05 | unknown tools are refused (no arbitrary command execution)", {
  z<-dispatch(fx_loaded(),"system",list(command="echo hi"),"agent"); expect_false(z$result$ok)
  z<-dispatch(fx_loaded(),"eval",list(code="1+1"),"agent"); expect_false(z$result$ok)
})
test_that("REG-06 | unexpected argument names are refused", {
  expect_false(dispatch(fx_loaded(),"qc_diagnose",list(mad_k=3,extra=1))$result$ok)
})
test_that("REG-07 | out-of-range numeric arguments are refused", {
  expect_false(dispatch(fx_loaded(),"preview_qc_global",list(min_features=-1))$result$ok)
  expect_false(dispatch(fx_loaded(),"qc_diagnose",list(mad_k=1e9))$result$ok)
})
test_that("REG-08 | non-integer values for integer parameters are refused", {
  ints<-Filter(function(k) any(vapply(registry[[k]]$params,function(p) p$type=="integer",TRUE)),ls(registry))
  skip_if(!length(ints),"no integer parameters")
  k<-ints[1]; p<-names(Filter(function(p) p$type=="integer",registry[[k]]$params))[1]
  expect_error(validate_args(registry[[k]],setNames(list(registry[[k]]$params[[p]]$minimum+0.5),p)),"invalid")
})
test_that("REG-09 | wrong types (string for number, vector for scalar) are refused", {
  expect_error(validate_args(registry$qc_diagnose,list(mad_k="3")),"invalid")
  expect_error(validate_args(registry$qc_diagnose,list(mad_k=c(2,3))),"scalar")
})
test_that("REG-10 | stage guard: clustering before PCA is refused and state is unchanged", {
  s<-fx_loaded(); z<-dispatch(s,"cluster_umap"); expect_false(z$result$ok); expect_equal(z$state$stage,"loaded")
})
test_that("REG-11 | each successful mutating call increments revision by 1 and is audited", {
  s<-fx_loaded(); z<-dispatch(s,"qc_diagnose",list(mad_k=3))
  expect_equal(z$state$revision,s$revision+1L); a<-tail(z$state$audit,1)[[1]]
  expect_equal(a$tool,"qc_diagnose"); expect_equal(a$status,"OK")
})
test_that("REG-12 | failed calls are audited as ERROR without changing revision", {
  s<-fx_loaded(); z<-dispatch(s,"cluster_umap")
  expect_equal(z$state$revision,s$revision); expect_equal(tail(z$state$audit,1)[[1]]$status,"ERROR")
})
test_that("REG-13 | errors returned to the model give the app's own reason (e.g. stage) but never local details", {
  z<-dispatch(fx_loaded(),"cluster_umap",list(),"agent")
  expect_match(z$result$error,"needs the 'embedded' stage; the current stage is 'loaded'"); expect_true(nzchar(z$local_error))
  expect_match(safe_tool_error("Error in readRDS('/home/u/data.rds'): bad",fx_loaded(),"x"),"details kept on this computer")
})
test_that("REG-14 | loading the registry does not mask base R functions", {
  masked<-intersect(ls(globalenv()),c("str","t","c","rep","sum","mean","table","paste","print"))
  expect_equal(masked,character(0),info="registry.R defines str(), which masks utils::str for later code")
})
test_that("REG-15 | core tools never place the analysis state inside the call (Seurat deparses calls; was minutes on real data)", {
  big<-list(x=runif(2e5)); f<-function(s,a1) paste(deparse(sys.call()),collapse="")
  out<-call_with_state(f,big,list(a1=3)); expect_lt(nchar(out),200)
  for(t in c("normalize","pca","cluster_umap","find_markers")) expect_false(grepl("do.call\\((normalize_cells|embed_cells|cluster_cells|find_markers),",
    paste(deparse(registry[[t]]$run),collapse="")),info=t)
})
