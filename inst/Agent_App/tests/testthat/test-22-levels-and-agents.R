# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# LVL / AGA: clustering levels; agent marker reading and three-agent debate (scripted mock model)
use_app_dir()
lvl_fx <- function() {if(is.null(.fx$lvl)) .fx$lvl<-fx_run(fx_annotated(),"cluster_umap",dims=12,resolution=.5,k=15,levels="0.2,0.5,1.0,2.0"); .fx$lvl}
# Mock model: answers each request with a label for every cluster named in it.
mock_annotator <- function(label_of,record=NULL) function(config,body) {
  txt <- body$input[[1]]$content; if(!is.null(record)) record(body)
  ks <- unique(regmatches(txt,gregexpr('"cluster":"[0-9]+"',txt))[[1]]); ks <- sub('"cluster":"([0-9]+)"',"\\1",ks)
  chair <- grepl("FINAL-ROUND LABELS",txt,fixed=TRUE)
  rows <- lapply(ks,function(k) if(chair) list(cluster=k,final_label=label_of(k),lineage="x",agreement="3/3",key_markers=list("CD3D","CD3E"),justification="all agree")
    else list(cluster=k,cell_type=label_of(k),label=label_of(k),state="none",lineage="x",confidence="high",key_markers=list("CD3D"),rationale="markers",argument="markers"))
  list(output=list(fmsg(jsonlite::toJSON(list(clusters=rows),auto_unbox=TRUE))))
}
truth_label <- function(s) {t<-tapply(s$object$simulated_truth,as.character(s$object$seurat_clusters),function(z) names(sort(table(z),decreasing=TRUE))[1])
  function(k) c(T="T cell",NK="NK cell",B="B cell",Mono="Classical monocyte")[[t[[k]]]]}

test_that("LVL-01 | clustering keeps every resolution level and the requested one is active", {
  s<-lvl_fx(); expect_equal(s$clustering$levels,c(.2,.5,1,2)); expect_equal(s$clustering$active,.5)
  expect_true(all(cl_col(c(.2,.5,1,2)) %in% names(s$object[[]]))); expect_equal(nrow(s$clustering$summary),4)
  expect_identical(as.character(s$object$seurat_clusters),as.character(s$object[[cl_col(.5)]][,1]))
})
test_that("LVL-02 | higher resolutions give at least as many clusters, nesting is reported", {
  z<-lvl_fx()$clustering$summary; expect_true(all(diff(z$clusters)>=0)); expect_true(all(z$nesting_in_level_below[-1]>0.8))
})
test_that("LVL-03 | switching the active level clears downstream results but keeps the levels", {
  s<-fx_run(lvl_fx(),"find_markers",min_pct=.1,logfc=.25,max_cells=500); s2<-fx_run(s,"set_active_cluster_level",resolution=0.2)
  expect_null(s2$markers); expect_equal(s2$clustering$active,.2); expect_identical(as.character(s2$object$seurat_clusters),as.character(s2$object[[cl_col(.2)]][,1]))
  expect_false(dispatch(s,"set_active_cluster_level",list(resolution=0.7),"agent")$result$ok)
})
test_that("LVL-04 | markers per level, tree and UMAP grid are produced; levels are groupings", {
  s<-fx_run(lvl_fx(),"run_cluster_level_markers",resolution="all",top_n=3); expect_length(s$clustering$markers,4)
  expect_s3_class(cl_tree_plot(s),"ggplot"); expect_s3_class(cl_umap_grid(s),"ggplot"); expect_true("level:2" %in% cmp_group_choices(s))
  expect_true(dispatch(s,"compare_cluster_levels",list(),"agent")$result$ok)
})
test_that("LVL-05 | marker ranking drops unnamed predicted genes and rare genes", {
  x<-data.frame(gene=c("Gm12345","Cd8a","Rare1","2900041M22Rik"),cluster="0",avg_log2FC=c(5,1,6,4),pct.1=c(.5,.8,.05,.6),pct.2=c(.1,.2,0,.1),p_val_adj=1e-5)
  expect_equal(rank_markers(x)$gene,"Cd8a")
})
test_that("AGA-01 | agent marker reading labels each cluster and joins the consensus", {
  s<-fx_annotated(); f<-truth_label(s); sent<-list()
  s<-ann_agent_markers(s,config=mock_cfg(),send=mock_annotator(f,function(b) sent[[length(sent)+1]]<<-b))
  expect_equal(nrow(s$cell_annotation$agent_markers$table),length(ann_cluster_ids(s)))
  expect_true("Agent marker reading" %in% ref_compare(s,"all")$method)
  expect_true(any(grepl("Agent marker reading",annotation_consensus(s)$calls)))
  expect_length(model_guard_check(sent[[1]],s),0); expect_false(grepl("demo_",sent[[1]]$input[[1]]$content))
})
test_that("AGA-02 | three-agent debate: 7 requests (3 + 3 + chair), final table, proposals staged", {
  s<-fx_annotated(); f<-truth_label(s); n<-0L
  s<-ann_debate(s,config=mock_cfg(),send=mock_annotator(f,function(b) n<<-n+1L)); expect_equal(n,7L)
  d<-s$cell_annotation$debate; expect_true(d$chair); expect_equal(nrow(d$final),length(ann_cluster_ids(s))); expect_length(d$round2,3)
  s<-ann_stage_debate(s); expect_equal(s$cell_annotation$debate$staged,nrow(d$final))
  expect_true(all(vapply(s$cell_annotation$proposals,function(p) identical(p$status,"pending_context_review"),TRUE)))
})
test_that("AGA-03 | without the chair, a majority of panelists decides; a three-way split is Unassigned", {
  r<-list(a=data.frame(cluster=c("0","1"),label=c("CD8 T cell","B cell")),b=data.frame(cluster=c("0","1"),label=c("T cell","NK cell")),
          c=data.frame(cluster=c("0","1"),label=c("Unassigned","Monocyte")))
  v<-ann_debate_vote(r,c("0","1")); expect_equal(v$final_label,c("CD8 T cell","Unassigned")); expect_equal(v$agreement[2],"split")
})
test_that("AGA-04 | the agent tools are registered; the debate itself is not an agent tool", {
  expect_true(all(c("run_agent_marker_annotation","get_annotation_debate","compare_cluster_levels") %in% ls(registry)))
  expect_false(any(grepl("debate",setdiff(ls(registry),"get_annotation_debate"))))
  expect_false(dispatch(fx_annotated(),"get_annotation_debate",list(),"agent")$result$ok)
})
