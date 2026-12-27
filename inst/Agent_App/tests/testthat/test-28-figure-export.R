# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
test_that("FIG-01 | every figure format writes a file at the requested size and resolution", {
  s<-fx_run(fx_clustered(),"inspect_gene",gene="NKG7,CD3D")
  f<-list(q=quote(feature_plot(s)),env=environment(),size=NULL)
  for(fm in c("png","pdf","svg","tiff")) {out<-tempfile(fileext=paste0(".",fm)); fig_write(f,out,fm,width=4,height=3,dpi=150); expect_gt(file.info(out)$size,1000)}
  out<-tempfile(fileext=".png"); fig_write(f,out,"png",width=4,height=3,dpi=150); expect_equal(dim(png::readPNG(out))[1:2],c(450,600))
  expect_match(readLines(sub("png$","svg",out) |> (\(x){fig_write(f,x,"svg",4,3);x})(),n=2)[2],"<svg")
  expect_error(fig_write(f,tempfile(),"png",width=100,height=3))
})
test_that("FIG-02 | every plot in the app is registered for export", {
  # The cluster-review thumbnail in the Annotation header is a locator, not a figure.
  src<-paste(c(readLines(file.path(BERLIN_APP_DIR,"app.R")),unlist(lapply(list.files(file.path(BERLIN_APP_DIR,"R"),full.names=TRUE),readLines))),collapse="\n"); src<-gsub("output\\$ann_focus_umap<-renderPlot\\(|plotOutput\\(\"ann_focus_umap\"","",src)
  expect_false(grepl("output\\$[A-Za-z0-9_]+ *<- *renderPlot\\(",src))
  expect_false(grepl("[^_]plotOutput\\(\"",gsub("tagList\\(plotOutput\\(id","",src)))
})
