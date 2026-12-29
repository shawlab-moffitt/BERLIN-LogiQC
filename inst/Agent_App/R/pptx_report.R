# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# PowerPoint report (16:9): title, introduction, analytical pipeline, methods (with references), results (one slide per
# analysis with its key figure and rule-based takeaways), key findings, appendix (full flowchart, software).
# Built with officer from the session state; every slide is drawn on the blank layout at fixed positions.
# Text comes from the same rule-based summaries as the HTML reports (or the AI summaries, labelled, if they were written).

pp_col <- list(dark="#1F3A44",accent="#2E8B8B",muted="#5A6B70",light="#EEF3F4",orange="#E08A2E")

pp_template <- function() {f <- file.path(Sys.getenv("BERLIN_APP_DIR",getwd()),"knowledge","berlin_slides_16x9.pptx"); if(file.exists(f)) f else NULL}
pp_new <- function() {d <- officer::read_pptx(pp_template()); d}
pp_dim <- function(d) {z <- officer::slide_size(d); c(w=z$width,h=z$height)}
pp_utf8 <- function(x) {x <- as.character(x); i <- Encoding(x)=="unknown" & validUTF8(x); Encoding(x)[i] <- "UTF-8"; x}
pp_txt <- function(x,size=14,col="#22343A",bold=FALSE,italic=FALSE) officer::ftext(pp_utf8(x),officer::fp_text(font.size=size,color=col,bold=bold,italic=italic,font.family="Calibri"))
pp_par <- function(...,align="left",space=4) officer::fpar(...,fp_p=officer::fp_par(text.align=align,padding.bottom=space))

# Split text into sentences (keeps "e.g." and numbers like "0.5" intact).
pp_sentences <- function(x) {x <- paste(x,collapse=" "); x <- gsub("\\s+"," ",x)
  ab <- c("e.g.","i.e.","et al.","vs.","approx.","Fig.","cf."); for(i in seq_along(ab)) x <- gsub(ab[i],paste0("\001",i,"\002"),x,fixed=TRUE)
  un <- function(v) {for(i in seq_along(ab)) v <- gsub(paste0("\001",i,"\002"),ab[i],v,fixed=TRUE); v}
  v <- unlist(strsplit(x,"(?<=[a-z0-9\\)%][.;])\\s+(?=[A-Z(]|[^\\x01-\\x7f])",perl=TRUE)); un(trimws(v[nzchar(trimws(v))]))}
# Pick a font size so the bullets fit the box (rough line estimate); shorten the list if even 11 pt does not fit.
pp_fit <- function(lines,w,h,start=16,min=11) {
  for(pt in seq(start,min,by=-1)) {cpl <- max(20,floor(w*72/(pt*.52))); need <- sum(ceiling(pmax(1,nchar(lines))/cpl))*pt*1.32/72+length(lines)*.06
    if(need<=h) return(list(lines=lines,pt=pt))}
  while(length(lines)>1) {lines <- lines[-length(lines)]; cpl <- floor(w*72/(min*.52)); if(sum(ceiling(nchar(lines)/cpl))*min*1.32/72+length(lines)*.06<=h) break}
  list(lines=lines,pt=min)
}

pp_header <- function(d,title,section=NULL) {
  dm <- pp_dim(d)
  d <- officer::ph_with(d,officer::fpar(pp_txt(title,24,"white",bold=TRUE)),location=officer::ph_location(left=0,top=0,width=dm[["w"]],height=.85,bg=pp_col$dark))
  if(!is.null(section)) d <- officer::ph_with(d,officer::fpar(pp_txt(toupper(section),10,"#BFD3D8",bold=TRUE),fp_p=officer::fp_par(text.align="right")),
    location=officer::ph_location(left=dm[["w"]]-4.2,top=.05,width=4,height=.35))
  d
}
pp_footer <- function(d,meta,n) {dm <- pp_dim(d)
  officer::ph_with(d,officer::fpar(pp_txt(paste0("BERLIN-LogiQC \u00b7 ",meta$dataset," \u00b7 ",meta$date,"     ",n),9,pp_col$muted),fp_p=officer::fp_par(text.align="right")),
    location=officer::ph_location(left=0,top=dm[["h"]]-.38,width=dm[["w"]]-.3,height=.3))}

pp_bullets <- function(d,lines,left,top,w,h,start=16,title=NULL,bg=NULL) {
  if(!length(lines)) return(d); f <- pp_fit(lines,w-.3,h-.2-(if(!is.null(title)) .4 else 0),start)
  pars <- lapply(f$lines,function(t) pp_par(pp_txt("\u2022  ",f$pt,pp_col$accent,bold=TRUE),pp_txt(t,f$pt),space=6))
  if(!is.null(title)) pars <- c(list(pp_par(pp_txt(title,f$pt+1,pp_col$dark,bold=TRUE),space=6)),pars)
  officer::ph_with(d,do.call(officer::block_list,pars),location=officer::ph_location(left=left,top=top,width=w,height=h,bg=bg))
}
# A figure drawn at its natural size, fitted (aspect kept) into the box.
pp_figure <- function(d,fig,w_in,h_in,left,top,bw,bh,dpi=200) {
  f <- tempfile(fileext=".png"); ok <- tryCatch({fig_write(fig,f,"png",w_in,h_in,dpi); TRUE},error=function(e) FALSE)
  if(!ok) return(officer::ph_with(d,officer::fpar(pp_txt("(figure could not be drawn)",12,pp_col$muted,italic=TRUE)),location=officer::ph_location(left=left,top=top,width=bw,height=.5)))
  sc <- min(bw/w_in,bh/h_in); w <- w_in*sc; h <- h_in*sc
  officer::ph_with(d,officer::external_img(f,width=w,height=h),location=officer::ph_location(left=left+(bw-w)/2,top=top+(bh-h)/2,width=w,height=h))
}
pp_caption <- function(d,text,left,top,w) officer::ph_with(d,officer::fpar(pp_txt(text,10,pp_col$muted,italic=TRUE)),location=officer::ph_location(left=left,top=top,width=w,height=.45))

# Slide kinds
pp_slide_figure <- function(d,meta,title,section,fig,w_in,h_in,caption,bullets,layout=c("side","wide")) {
  layout <- match.arg(layout); dm <- pp_dim(d); d <- officer::add_slide(d,layout="Blank"); meta$n <- meta$n+1L
  d <- pp_header(d,title,section)
  if(layout=="side" && length(bullets)) {
    d <- pp_figure(d,fig,w_in,h_in,.35,1.0,8.1,5.55); d <- pp_caption(d,caption,.35,6.6,8.1)
    d <- pp_bullets(d,bullets,8.75,1.0,4.25,5.95,15,title="Key points",bg=pp_col$light)
  } else {
    bh <- if(length(bullets)) 4.35 else 5.55
    d <- pp_figure(d,fig,w_in,h_in,.35,1.0,dm[["w"]]-.7,bh); d <- pp_caption(d,caption,.35,1.0+bh+.02,dm[["w"]]-.7)
    if(length(bullets)) d <- pp_bullets(d,bullets,.45,1.0+bh+.45,dm[["w"]]-.9,6.95-(1.0+bh+.45),14)
  }
  list(d=pp_footer(d,meta,meta$n),meta=meta)
}
pp_slide_text <- function(d,meta,title,section,paragraphs=NULL,bullets=NULL,start=16) {
  dm <- pp_dim(d); d <- officer::add_slide(d,layout="Blank"); meta$n <- meta$n+1L; d <- pp_header(d,title,section)
  if(length(bullets)) d <- pp_bullets(d,bullets,.6,1.15,dm[["w"]]-1.2,5.75,start)
  if(length(paragraphs)) {f <- pp_fit(paragraphs,dm[["w"]]-1.2,5.75,start,10)
    d <- officer::ph_with(d,do.call(officer::block_list,lapply(f$lines,function(t) pp_par(pp_txt(t,f$pt),space=10))),location=officer::ph_location(left=.6,top=1.15,width=dm[["w"]]-1.2,height=5.75))}
  list(d=pp_footer(d,meta,meta$n),meta=meta)
}

# Results: one entry per analysis that was run (figure, natural size, caption, takeaway sentences).
pp_results <- function(s,bf=tryCatch(bio_findings(s),error=function(e) NULL)) {
  R <- list(); add <- function(title,fig,w,h,caption,text,layout="side") R[[length(R)+1L]] <<- list(title=title,fig=fig,w=w,h=h,caption=caption,text=text,layout=layout)
  env <- environment(); F <- function(q) list(q=q,env=env)
  # Biological findings between conditions come first: they are the point of the comparison.
  if(!is.null(bf) && nrow(bf$themes)) {
    add(paste0("Biological themes: ",bf$test," vs ",bf$reference),F(quote(bf_fig_evidence(s,bf))),bf_fig_size(bf)[["width"]],bf_fig_size(bf)[["height"]],
      paste0("Red = higher in ",bf$test,", blue = lower; strength = agreement between DE genes, GSEA and program scores."),
      c(utils::head(bf_bullets(bf),4)),"side")
    if(length(bf_lead_genes(bf))) add("Lead genes of each theme",F(quote(bf_fig_genes(s,bf,14))),bf_genes_size(s,bf,14)[["width"]],bf_genes_size(s,bf,14)[["height"]],
      paste0("% of cells detecting each gene (size) and z-scored mean expression (colour), ",bf$reference," vs ",bf$test," per group."),character(),"wide")}
  qs <- tryCatch(qc_summary_paragraphs(s),error=function(e) character()); as <- tryCatch(analysis_summary_paragraphs(s),error=function(e) character())
  if(!is.null(s$qc_applied)) add("Quality control",F(quote(qc_retention_plot(s))),9,5,"Cells retained per capture under the applied QC plan.",pp_sentences(qs)[1:4])
  else if(!is.null(s$qc_diagnostics)) add("Quality control",F(quote(qc_depth_plot(s))),9,5.5,"UMI counts against detected genes per cell, coloured by QC flag.",pp_sentences(qs)[1:4])
  if(!is.null(s$qc_diagnostics$cell_cycle)) {cc <- s$qc_diagnostics$cell_cycle$overall
    add("Cell cycle",F(quote(qc_cell_cycle_plot(s))),11,4.8,"Cell-cycle phase per capture (Seurat CellCycleScoring).",
      c(paste0(cc$cycling_pct,"% of cells are in S or G2/M."),pp_sentences(vapply(s$qc_diagnostics$findings$detail %||% character(),identity,""))[grepl("cycl",pp_sentences(s$qc_diagnostics$findings$detail %||% ""),ignore.case=TRUE)][1:2]),"wide")}
  if(!is.null(s$clustering)) {
    lab <- if("harmonized_label" %in% names(s$object[[]])) "harmonized_label" else "seurat_clusters"
    tb <- sort(table(s$object[[lab]][,1]),decreasing=TRUE)
    add(if(lab=="harmonized_label") "Cell types (harmonized annotation)" else "Clusters",
      F(substitute(Seurat::DimPlot(s$object,reduction="umap",group.by=L,label=FALSE,pt.size=.35)+ggplot2::labs(title=NULL,colour=NULL)+
        ggplot2::theme(legend.text=ggplot2::element_text(size=11),axis.title=ggplot2::element_text(size=12))+ggplot2::guides(colour=ggplot2::guide_legend(ncol=1,override.aes=list(size=4))),list(L=lab))),11,6.2,
      paste0("UMAP (embedding: ",fp_emb_desc(s,"umap"),") coloured by metadata column ",lab,", ",if(lab=="harmonized_label") "harmonized cell type" else "cluster",if(identical(s$clustering$active,"imported")) paste0(" (imported clusters: ",s$imported$cluster_col,").") else paste0(" (resolution ",s$clustering$active,").")),
      c(paste0(length(tb)," ",if(lab=="harmonized_label") "cell types" else "clusters",if(identical(s$clustering$active,"imported")) " (imported clusters)." else paste0(" at resolution ",s$clustering$active,".")),
        paste0("Largest: ",paste(sprintf("%s (%s cells)",utils::head(names(tb),3),format(utils::head(as.integer(tb),3),big.mark=",",trim=TRUE)),collapse="; "),"."),
        pp_sentences(as)[grepl("^(Confidence|Gene-level support|Split by)",pp_sentences(as))][1:3]))}
  if(!is.null(s$cell_annotation$harmonized$gene_evidence)) add("Marker evidence for each cell type",F(quote(harm_gene_dotplot(s))),harm_gene_dot_size(s)[["width"]],harm_gene_dot_size(s)[["height"]],
    "Genes supporting each label; black ring = expected and supported.",character(),"wide")
  if(!is.null(s$programs)) add("Functional programs",F(quote(prog_heatmap(s))),10,6,"Functional program scores (UCell), z-scored across clusters; \u2605 = each cluster's prioritized program.",character(),"wide")
  z <- s$condition$composition; x <- s$condition$diffexp; d <- s$condition$design
  if(!is.null(z)) add(paste0("Composition: ",d$test," vs ",d$reference),F(quote(cmp_composition_plot(s,"bars"))),max(7,2+.7*length(unique(z$table$bar))),5.5,
    "Cluster proportions per replicate and condition.",pp_sentences(as)[grepl("proportion|composition",pp_sentences(as),ignore.case=TRUE)][1:3])
  if(!is.null(x)) {sm <- x$summary; g <- if(!is.null(sm) && nrow(sm)) sm$group[which.max(sm$up_in_test+sm$down_in_test)] else NULL
    if(!is.null(g)) add(paste0("Differential expression: ",d$test," vs ",d$reference),F(substitute(cmp_volcano(s,G),list(G=g))),7,5.5,paste0("Volcano plot, ",cmp_group_title(x,g),"."),
      c(paste0(sum(sm$up_in_test+sm$down_in_test)," DE genes across ",nrow(sm)," groups (",if(identical(x$method,"pseudobulk")) "pseudobulk edgeR" else "Wilcoxon",", FDR < ",x$fdr,")."),
        pp_sentences(as)[grepl("differential|DE gene|upregulat|downregulat",pp_sentences(as),ignore.case=TRUE)][1:2]))}
  if(!is.null(s$gsea$results) && nrow(gsea_all(s))) add(paste0("Gene set enrichment: ",s$gsea$de$test," vs ",s$gsea$de$reference),F(quote(gsea_fig_dot(s,top=20))),
    gsea_dot_size(s,NULL,20)[["width"]],gsea_dot_size(s,NULL,20)[["height"]],"GSEA per cell type: colour = NES, size = \u2212log10 FDR, ring = FDR < 0.05.",
    pp_sentences(tryCatch(gsea_summary_text(s),error=function(e) ""))[2:6])
  if(!is.null(s$cellchat)) {cs <- pp_sentences(tryCatch(cc_summary_text(s),error=function(e) ""))
    add("Cell\u2013cell communication",F(quote(cc_fig_lr_dot(s,"all",20,NULL,!is.null(s$cellchat$by)))),cc_lr_dot_size(s,"all",20,NULL,!is.null(s$cellchat$by))[["width"]],
      cc_lr_dot_size(s,"all",20,NULL,!is.null(s$cellchat$by))[["height"]],"Ligands and receptors of the 20 strongest L\u2013R pairs per cell type (ring = used in a significant link).",cs[1:4])
    if(!is.null(s$cellchat$merged)) add(paste0("Communication: ",names(s$cellchat$by)[2]," vs ",names(s$cellchat$by)[1]),F(quote(cc_fig_diff_circle(s))),11,5.5,
      "Change in number (left) and strength (right) of interactions; red = higher in the second condition.",cs[grepl("Comparing|Pathways significant only|information flow|largest changes",cs)][1:4],"wide")}
  lapply(R,function(r) {r$text <- r$text[!is.na(r$text) & nzchar(r$text)]; r})
}

write_pptx_report <- function(s,file,when=Sys.time()) {
  need(s,"loaded"); if(!requireNamespace("officer",quietly=TRUE)) stop("The PowerPoint report needs the officer package: install.packages('officer').")
  d <- pp_new(); dm <- pp_dim(d)
  meta <- list(dataset=s$upload_name %||% s$source %||% "dataset",date=format(when,"%Y-%m-%d %H:%M %Z"),n=0L)
  ctx <- tryCatch(ann_context(s),error=function(e) list()); pc <- s$playbook$context %||% list(); sp <- tryCatch(lineage_species(s),error=function(e) "unknown")
  steps <- flow_steps(s); de <- s$condition$design; ai <- s$reports$ai
  # 1. Title
  d <- officer::add_slide(d,layout="Blank"); meta$n <- 1L
  d <- officer::ph_with(d,officer::block_list(pp_par(pp_txt("",12),space=60),pp_par(pp_txt("Single-cell RNA-seq analysis report",38,"white",bold=TRUE),space=14),
      pp_par(pp_txt(meta$dataset,20,"#BFD3D8"),space=6),
      pp_par(pp_txt(paste(c(if(sp %in% c("human","mouse")) sp,if(!is.null(ctx$specimen) && !ctx$specimen %in% c("","unknown")) ctx$specimen,
        if(!is.null(de)) paste0(de$test," vs ",de$reference)),collapse=" \u00b7 "),18,"#BFD3D8"),space=30),
      pp_par(pp_txt(paste0("Generated ",meta$date," with BERLIN-LogiQC"),14,"#9FB6BC"))),
    location=officer::ph_location(left=0,top=0,width=dm[["w"]],height=dm[["h"]],bg=pp_col$dark))
  # 2. Introduction
  qd <- s$qc_diagnostics; n0 <- if(!is.null(qd)) qd$dataset$cells else ncol(s$raw %||% s$object)
  intro <- c(paste0("Dataset: ",meta$dataset," \u2014 ",format(n0,big.mark=",")," cells \u00d7 ",format(if(!is.null(qd)) qd$dataset$genes else nrow(s$object),big.mark=",")," genes",
      if(!is.null(s$qc_config$group_field) && !s$qc_config$group_field %in% c("","none")) paste0(" from ",length(unique(as.character(s$raw[[s$qc_config$group_field]][,1] %||% character())))," captures") else "","."),
    paste0("Species: ",sp,if(!is.null(pc$tissue) && !pc$tissue %in% c("","unknown")) paste0("; tissue: ",pc$tissue) else "",
      if(!is.null(ctx$specimen) && !ctx$specimen %in% c("","unknown")) paste0("; specimen: ",ctx$specimen) else "",
      if(!is.null(ctx$enrichment) && !ctx$enrichment %in% c("","none","unknown")) paste0("; sorted population: ",ctx$enrichment) else "","."),
    if(!is.null(de)) paste0("Design: ",de$test," compared with ",de$reference," ('",de$condition_field,"')",if(!identical(de$replicate_field %||% "none","none")) paste0(", replicates defined by '",de$replicate_field,"'") else "","."),
    if(nzchar(pc$question %||% "")) paste0("Question: ",pc$question),
    paste0("Analyses performed: ",paste(vapply(steps[-1],function(z) z$title,""),collapse=" \u2192 "),"."))
  z <- pp_slide_text(d,meta,"Introduction","Introduction",bullets=intro,start=18); d <- z$d; meta <- z$meta
  # Executive summary of the biology between conditions, before the methods.
  bf <- tryCatch(bio_findings(s),error=function(e) NULL)
  if(!is.null(bf)) {sen <- pp_sentences(bf$text[1]); other <- bf$text[grepl("^(Check of the targeted|Composition:|Cell.cell communication:)",bf$text)]
    z <- pp_slide_text(d,meta,paste0("Key biological findings: ",bf$test," vs ",bf$reference),"Summary",
      bullets=c(sen,bf_bullets(bf,7),vapply(other,function(x) if(nchar(x)>230) paste0(sub("\\s+\\S*$","",substr(x,1,230)),"\u2026") else x,"",USE.NAMES=FALSE)),start=15); d <- z$d; meta <- z$meta}
  # 3. Pipeline (compact diagram + who/when), then user inputs
  d <- officer::add_slide(d,layout="Blank"); meta$n <- meta$n+1L; d <- pp_header(d,"Analytical pipeline","Pipeline")
  env <- environment(); d <- pp_figure(d,list(q=quote(pp_pipeline_plot(steps)),env=env),13,pp_pipeline_h(steps),.3,1.0,dm[["w"]]-.6,5.3)
  d <- pp_caption(d,paste0(length(steps)," steps run in this session; programs and versions under each step. Full flowchart with parameters, who ran each step and when: appendix."),.35,6.4,dm[["w"]]-.7)
  d <- pp_footer(d,meta,meta$n)
  ui <- unlist(lapply(steps,function(z) if(length(z$inputs)) paste0(z$title,": ",paste(z$inputs,collapse="; "))))
  if(length(ui)) {z <- pp_slide_text(d,meta,"User inputs and decisions","Pipeline",bullets=ui,start=15); d <- z$d; meta <- z$meta}
  # 4. Methods (one or more slides per section) and references
  m <- methods_text(s)
  for(k in names(m$sections)) {sen <- pp_sentences(m$sections[[k]]); chunks <- unname(split(sen,cumsum(c(0,diff(cumsum(nchar(sen))%/%900)>0))))
    # A short tail (< 350 characters) goes on the previous slide instead of a near-empty one.
    while(length(chunks)>1 && sum(nchar(chunks[[length(chunks)]]))<350) {n <- length(chunks); chunks[[n-1]] <- c(chunks[[n-1]],chunks[[n]]); chunks[[n]] <- NULL}
    for(j in seq_along(chunks)) {z <- pp_slide_text(d,meta,paste0("Methods: ",k,if(length(chunks)>1) paste0(" (",j,"/",length(chunks),")") else ""),"Methods",
      paragraphs=paste(chunks[[j]],collapse=" "),start=19); d <- z$d; meta <- z$meta}}
  refs <- vapply(seq_along(m$refs),function(i) paste0(i,". ",m$refs[i]),"")
  for(ch in split(refs,ceiling(seq_along(refs)/12))) {z <- pp_slide_text(d,meta,"References","Methods",paragraphs=ch,start=12); d <- z$d; meta <- z$meta}
  # 5. Results
  res <- pp_results(s,bf)
  sumtxt <- if(!is.null(ai$analysis)) ai$analysis else tryCatch(analysis_summary_paragraphs(s),error=function(e) character())
  z <- pp_slide_text(d,meta,"Results overview","Results",bullets=utils::head(pp_sentences(sumtxt),7),start=16); d <- z$d; meta <- z$meta
  for(r in res) {z <- pp_slide_figure(d,meta,r$title,"Results",r$fig,r$w,r$h,r$caption,utils::head(r$text,5),r$layout); d <- z$d; meta <- z$meta}
  # 5b. Figures added with "Add to report"
  meta$rf <- rf_list(s); z <- rf_pptx_slides(d,meta); d <- z$d; meta <- z$meta; meta$rf <- NULL
  # 6. Key findings and caveats
  short <- function(x,n=190) if(nchar(x)>n) paste0(sub("\\s+\\S*$","",substr(x,1,n)),"\u2026") else x
  kf <- unlist(lapply(res,function(r) if(length(r$text)) paste0(r$title,": ",short(r$text[1]))))
  if(!is.null(bf) && nrow(bf$themes)) {tb <- utils::head(bf$themes[bf$themes$strength %in% c("strong","moderate"),,drop=FALSE],6)
    ot <- bf$text[grepl("^(Check of the targeted|Composition:|Cell.cell communication:)",bf$text)]
    kf <- c(bf_bullets(bf,5),vapply(ot,short,"",USE.NAMES=FALSE))
    if(nrow(tb)) {z <- pp_slide_text(d,meta,"Suggested validation experiments","Summary",bullets=paste0(tb$theme," (",tb$direction,"): ",tb$validate),start=15); d <- z$d; meta <- z$meta}}
  z <- pp_slide_text(d,meta,"Key findings","Summary",bullets=c(utils::head(kf,8),
    "Inferences from single-cell RNA expression; validate key findings experimentally (e.g. flow cytometry, protein, independent cohorts)."),start=16); d <- z$d; meta <- z$meta
  if(!is.null(ai)) {z <- pp_slide_text(d,meta,"Note on AI-written text","Summary",bullets=c(paste0("The results overview was written by ",ai$model %||% "an AI model"," from aggregate statistics only (no expression matrix, barcodes or sample names)."),
    "Methods text, references, figure captions and other slide text were generated by fixed rules from the analysis parameters."),start=15); d <- z$d; meta <- z$meta}
  # 7. Appendix: full flowchart and software
  d <- officer::add_slide(d,layout="Blank"); meta$n <- meta$n+1L; d <- pp_header(d,"Appendix: analysis flowchart","Appendix")
  fs <- flow_size(s,steps); d <- pp_figure(d,list(q=quote(flow_plot(s,steps,when)),env=env),fs[["width"]],fs[["height"]],.3,.95,dm[["w"]]-.6,6.1,dpi=170); d <- pp_footer(d,meta,meta$n)
  pk <- c("Seurat","SeuratObject","sctransform","harmony","SingleR","scGate","UCell","edgeR","scDblFinder","fgsea","CellChat","officer")
  pv <- vapply(pk,rep_pkg,""); pv <- pv[!is.na(pv)]
  z <- pp_slide_text(d,meta,"Appendix: software","Appendix",bullets=c(paste0("R ",R.version$major,".",R.version$minor," (",R.version$platform,")"),
    paste0(names(pv)," ",pv),paste0("Report generated ",meta$date,"."),"Executable record: Report tab \u2192 Quarto document + source code (ZIP)."),start=14); d <- z$d; meta <- z$meta
  print(d,target=file); invisible(file)
}

# Compact pipeline for a slide: steps as boxes in rows of up to 5, joined by arrows (snake order).
pp_pipeline_h <- function(steps) {nr <- ceiling(length(steps)/5); max(2.5,1.9*nr+.3)}
pp_pipeline_plot <- function(steps) {
  n <- length(steps); per <- 5; bw <- 2.25; bh <- 1.35; gx <- .38; gy <- .55
  pos <- do.call(rbind,lapply(seq_len(n),function(i) {r <- (i-1)%/%per; c <- (i-1)%%per; if(r%%2==1) c <- per-1-c
    data.frame(i=i,x=c*(bw+gx),y=-r*(bh+gy),title=paste(strwrap(paste0(i,". ",steps[[i]]$title),24),collapse="\n"),prog=paste(utils::head(strwrap(steps[[i]]$program,30),3),collapse="\n"),stage=steps[[i]]$stage)}))
  col <- flow_colors[unique(pos$stage)]; col[is.na(col)] <- "#607D8B"; names(col) <- unique(pos$stage)
  arr <- if(n>1) do.call(rbind,lapply(1:(n-1),function(i) {a <- pos[i,]; b <- pos[i+1,]
    if(a$y==b$y) data.frame(x=if(b$x>a$x) a$x+bw else a$x,xend=if(b$x>a$x) b$x else b$x+bw,y=a$y-bh/2,yend=b$y-bh/2) else data.frame(x=a$x+bw/2,xend=b$x+bw/2,y=a$y-bh,yend=b$y)})) else NULL
  p <- ggplot2::ggplot(pos)+ggplot2::geom_rect(ggplot2::aes(xmin=x,xmax=x+bw,ymin=y-bh,ymax=y,fill=stage),colour=NA)+
    ggplot2::geom_rect(ggplot2::aes(xmin=x+.04,xmax=x+bw-.04,ymin=y-bh+.04,ymax=y-.56),fill="white",colour=NA)+
    ggplot2::geom_text(ggplot2::aes(x=x+.1,y=y-.28,label=title),hjust=0,colour="white",fontface="bold",size=3.9,lineheight=.85)+
    ggplot2::geom_text(ggplot2::aes(x=x+.1,y=y-.95,label=prog),hjust=0,colour="#22343A",size=3.2,lineheight=.9)+
    ggplot2::scale_fill_manual(values=col,guide="none")
  if(!is.null(arr)) p <- p+ggplot2::geom_segment(data=arr,ggplot2::aes(x=x,xend=xend,y=y,yend=yend),arrow=grid::arrow(length=grid::unit(.08,"in"),type="closed"),colour="#5E6E73",linewidth=.55)
  p+ggplot2::coord_fixed(xlim=c(-.1,per*(bw+gx)-gx+.1),ylim=c(min(pos$y)-bh-.1,.1),expand=FALSE)+ggplot2::theme_void()+
    ggplot2::theme(plot.background=ggplot2::element_rect(fill="white",colour=NA))
}
