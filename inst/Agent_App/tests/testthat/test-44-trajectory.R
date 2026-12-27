# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Slingshot trajectory: lineages, pseudotime in the metadata, trends, heatmap, condition comparison, agent tools.
tr_fixture <- function() {
  s <- fx_clustered(); n <- ncol(s$object)
  s$object$condition <- rep(c("WT","KO"),length.out=n); s$object$sample <- paste0(s$object$condition,rep(1:3,each=2,length.out=n))
  s$condition$design <- list(condition_field="condition",test="KO",reference="WT",replicate_field="sample")
  s$object$UCell_A <- stats::runif(n); s$object$UCell_B <- stats::runif(n); s
}
test_that("TRJ-01 slingshot lineages and pseudotime columns", {
  skip_if_not(traj_available(),"slingshot not installed")
  s <- tr_fixture(); s2 <- run_trajectory(s,"cluster","umap",start="auto",min_cells=5)
  m <- s2$object[[]]; expect_true("slingshot_pt" %in% names(m)); L <- names(s2$trajectory$lineages); expect_true(length(L)>=1)
  expect_true(all(paste0("slingshot_pt_",L) %in% names(m))); expect_true(all(m$slingshot_pt>=0,na.rm=TRUE))
  lt <- traj_lineage_table(s2); expect_equal(nrow(lt),length(L)); expect_true(all(lt$cells>0))
  # start group honoured; restricting to groups leaves other cells without pseudotime
  g <- fx_order(fx_groups(s,"cluster")); s3 <- run_trajectory(s,"cluster","umap",start=g[1],groups=g[1:3],min_cells=5)
  expect_equal(s3$trajectory$start,g[1]); expect_true(all(is.na(s3$object$slingshot_pt[!fx_groups(s,"cluster") %in% g[1:3]])))
  expect_error(run_trajectory(s,"cluster","umap",start="nope",min_cells=5),"Start group not in")
  expect_true(all(unlist(s3$trajectory$lineages) %in% g[1:3]))
  # non-UMAP fit draws lineages through group centroids
  r <- setdiff(traj_reductions(s),"umap"); if(length(r)) {s4 <- run_trajectory(s,"cluster",r[1],min_cells=5); expect_true(nrow(s4$trajectory$curves)>0)}
})
test_that("TRJ-02 trends, heatmap, condition test and figures", {
  skip_if_not(traj_available(),"slingshot not installed")
  s <- run_trajectory(tr_fixture(),"cluster","umap",min_cells=5); L <- names(s$trajectory$lineages)[1]; g <- rownames(s$object)[1:3]
  expect_s3_class(traj_plot_umap(s,"pseudotime","average","condition"),"ggplot"); expect_s3_class(traj_plot_umap(s,"group",L),"ggplot")
  expect_s3_class(traj_plot_trends(s,c(g,"UCell_A"),L,"condition",scale=TRUE),"ggplot")
  a <- traj_feature_assoc(s,c(g,"UCell_A"),L); expect_equal(nrow(a),4); expect_true(all(c("dev_explained","p_gam","peak_pseudotime") %in% names(a)))
  hd <- traj_heatmap_data(s,c("UCell_A","UCell_B",g[1]),L,"condition",bins=20)
  expect_setequal(as.character(unique(hd$cond)),c("WT","KO")); expect_equal(levels(hd$cond),c("WT","KO")); expect_true(max(hd$bin)<=20)
  expect_s3_class(traj_plot_heatmap(s,c("UCell_A","UCell_B"),L,"condition"),"ggplot")
  z <- traj_condition_test(s,"condition"); expect_true(all(c("p_replicate_t","p_cell_ks","fdr_primary") %in% names(z$table))); expect_equal(z$test,"KO")
  expect_equal(z$table$reps_test[1],3); expect_s3_class(traj_plot_density(s,"condition",L),"ggplot")
  expect_error(traj_feature_matrix(s,"NotAGene_x"),"None of these")
  expect_equal(fig_keywords("traj_heat"),"pseudotime_heatmap"); expect_true("trajectory" %in% names(fig_context(s,"traj_umap")))
  expect_true("slingshot_pt" %in% fx_meta_choices(s))
})
test_that("TRJ-03 agent tools", {
  skip_if_not(traj_available(),"slingshot not installed")
  z <- dispatch(tr_fixture(),"run_trajectory",list(group_by="cluster",reduction="umap",start="auto",ends="none",groups="none",min_cells=5L),"test"); expect_true(isTRUE(z$result$ok))
  z2 <- dispatch(z$state,"get_trajectory_summary",list(),"test"); expect_true(isTRUE(z2$result$ok))
  js <- jsonlite::toJSON(z2$result,auto_unbox=TRUE,force=TRUE); expect_false(grepl(colnames(z$state$object)[1],js,fixed=TRUE))
  expect_equal(agent_tab_for("run_trajectory"),"trajectory")
})
test_that("TRJ-04 Trajectory tab sits after Annotation", {
  src <- readLines(file.path(Sys.getenv("BERLIN_APP_DIR","."),"app.R")); i <- grep("^\\s*(annotation_ui|trajectory_ui|condition_ui)\\(\\),",src)
  expect_equal(gsub("[^a-z_]","",src[i]),c("annotation_ui","trajectory_ui","condition_ui"))
})
