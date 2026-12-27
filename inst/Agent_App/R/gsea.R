# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Pre-ranked GSEA of each cell type's differential expression between conditions.
# 1. DE per cell type (the lab's script): for every cell type and comparison, Seurat FindMarkers (Wilcoxon) on the
#    log-normalized RNA data over ALL genes (min.pct = 0, logfc.threshold = 0, both directions), plus CPM per condition
#    from raw counts, CPM-based log2FC, BH FDR over all genes, and cell / sample counts. Genes without statistics keep NA.
# 2. Ranking: -log10(p-value) x sign(log2FC) (p = 0 replaced by the smallest non-zero p / 10; ties broken by |log2FC|).
# 3. GSEA with fgsea (the engine clusterProfiler::GSEA uses) on the lab's gene-set library (MSigDB and others, human and
#    mouse: knowledge/gsea/), for chosen collections and/or pathways, per cell type. BH FDR within each cell type.
# Only aggregate tables (pathway names, NES, FDR, leading-edge gene symbols) go to the agent.

gsea_dir <- function() file.path(Sys.getenv("BERLIN_APP_DIR",getwd()),"knowledge","gsea")
gsea_files <- function() {d <- gsea_dir()
  cat <- sort(list.files(d,"^GeneSet_Categories_.*\\.txt$",full.names=TRUE),decreasing=TRUE)
  rds <- sort(list.files(d,"^GeneSets_.*\\.rds$",full.names=TRUE,ignore.case=TRUE),decreasing=TRUE)
  list(categories=if(length(cat)) cat[1] else NA_character_,sets=if(length(rds)) rds[1] else NA_character_)}
gsea_available <- function() {f <- gsea_files(); !is.na(f$categories) && !is.na(f$sets) && requireNamespace("fgsea",quietly=TRUE)}
gsea_install_hint <- function() {f <- gsea_files()
  paste(c(if(!requireNamespace("fgsea",quietly=TRUE)) "Install fgsea: BiocManager::install('fgsea').",
    if(is.na(f$sets) || is.na(f$categories)) paste0("Put the gene-set library (GeneSet_Categories_HSMM_*.txt and GeneSets_HS_MM_List_*.rds) in ",gsea_dir(),".")),collapse=" ")}

# The gene-set library is large (~100,000 sets); load it once per R session.
.gsea_cache <- new.env(parent=emptyenv())
gsea_library <- function(org=c("MM","HS")) {
  org <- match.arg(org)
  if(is.null(.gsea_cache$sets)) {f <- gsea_files(); if(is.na(f$sets)) stop(gsea_install_hint())
    .gsea_cache$sets <- suppressWarnings(readRDS(f$sets))
    .gsea_cache$cats <- as.data.frame(data.table::fread(f$categories))
    .gsea_cache$file <- basename(f$sets); .gsea_cache$cat_file <- basename(f$categories)}
  cats <- .gsea_cache$cats; cats <- cats[cats$Organism==(if(org=="MM") "Mus musculus" else "Homo sapiens"),,drop=FALSE]
  list(sets=.gsea_cache$sets[[org]],cats=cats,file=.gsea_cache$file,cat_file=.gsea_cache$cat_file)
}
gsea_org <- function(s) if(identical(lineage_species(s),"human")) "HS" else "MM"
gsea_collections <- function(s) {L <- gsea_library(gsea_org(s)); c <- L$cats
  a <- stats::aggregate(GeneSet_Name~GeneSet_Database+GeneSet_Category+GeneSet_Sub_Category,c,length)
  names(a) <- c("database","category","sub_category","n_sets"); a[order(a$category,a$sub_category),,drop=FALSE]}

# Pathways for the chooser: a short default list relevant to T-cell biology (when present), the rest searchable.
gsea_default_pathways <- function(s) {L <- gsea_library(gsea_org(s))
  h <- grep("^HALLMARK\\.",names(L$sets),value=TRUE); h}

# ---- 1. DE per cell type (all genes) ----
gsea_cpm <- function(counts,cells) {g <- Matrix::rowSums(counts[,cells,drop=FALSE]); tot <- sum(g); if(tot==0) {g[] <- NA_real_; return(g)}; g/tot*1e6}

run_gsea_de <- function(s,group_by="harmonized_label",condition_field=NULL,test=NULL,reference=NULL,sample_field="auto",min_cells=3,progress=NULL) {
  need(s,"clustered"); obj <- s$object; m <- obj[[]]
  d <- s$condition$design
  condition_field <- condition_field %||% d$condition_field
  if(is.null(condition_field) || identical(condition_field,"auto")) condition_field <- d$condition_field %||% stop("Choose the condition column (or set the comparison design first).")
  if(!condition_field %in% names(m)) stop("Unknown condition column: ",condition_field)
  lv <- unique(stats::na.omit(as.character(m[[condition_field]])))
  if(is.null(test) || identical(test,"auto")) test <- if(!is.null(d) && identical(d$condition_field,condition_field)) d$test else lv[2]
  if(is.null(reference) || identical(reference,"auto")) reference <- if(!is.null(d) && identical(d$condition_field,condition_field)) d$reference else lv[1]
  if(!all(c(test,reference) %in% lv) || identical(test,reference)) stop("Test and reference must be two different values of ",condition_field,".")
  if(identical(group_by,"auto")) group_by <- cc_default_group(s)
  if(!group_by %in% names(m)) stop("Unknown grouping column: ",group_by)
  if(identical(sample_field,"auto")) sample_field <- if(!is.null(d$replicate_field) && !identical(d$replicate_field,"none") && d$replicate_field %in% names(m)) d$replicate_field else if("sample" %in% names(m)) "sample" else "orig.ident"
  grp <- as.character(m[[group_by]]); if(identical(group_by,"seurat_clusters")||grepl("^cluster_res_",group_by)) grp <- paste0("C",grp)
  grp[grp %in% c("Unassigned","not annotated","NA","")] <- NA
  groups <- names(sort(table(grp),decreasing=TRUE))
  cond <- as.character(m[[condition_field]]); samp <- if(sample_field %in% names(m)) as.character(m[[sample_field]]) else rep("all",nrow(m))
  counts <- get_counts(s); all_genes <- rownames(counts); cells <- rownames(m)
  comp <- paste(test,"vs",reference); tabs <- list(); summ <- list()
  for(i in seq_along(groups)) {
    g <- groups[i]; if(is.function(progress)) progress(i/length(groups),paste("DE:",g))
    c1 <- cells[which(grp==g & cond==test)]; c2 <- cells[which(grp==g & cond==reference)]
    row <- data.frame(cell_type=g,comparison=comp,condition1=test,condition2=reference,nCells1=length(c1),nCells2=length(c2),
      nSamples1=length(unique(samp[cells %in% c1])),nSamples2=length(unique(samp[cells %in% c2])),status="Pending",stringsAsFactors=FALSE)
    if(length(c1)<min_cells || length(c2)<min_cells) {row$status <- "Insufficient_cells"; summ[[g]] <- row; next}
    de <- tryCatch(suppressWarnings(suppressMessages(Seurat::FindMarkers(obj[["RNA"]],cells.1=c1,cells.2=c2,features=all_genes,slot="data",only.pos=FALSE,
      min.pct=0,min.diff.pct=-Inf,logfc.threshold=0,min.cells.group=min_cells,test.use="wilcox",verbose=FALSE))),error=function(e) {row$status <<- paste("DE_failed:",conditionMessage(e)); NULL})
    if(is.null(de)) {if(identical(row$status,"Pending")) row$status <- "DE_failed"; summ[[g]] <- row; next}
    de$gene <- rownames(de); out <- data.frame(gene=all_genes,stringsAsFactors=FALSE)
    out <- cbind(out,de[match(all_genes,de$gene),setdiff(names(de),"gene"),drop=FALSE]); rownames(out) <- NULL
    cpm1 <- gsea_cpm(counts,c1); cpm2 <- gsea_cpm(counts,c2)
    out <- data.frame(gene=out$gene,cell_type=g,comparison=comp,condition1=test,condition2=reference,out[,setdiff(names(out),"gene"),drop=FALSE],
      Condition1_CPM=round(cpm1[out$gene],4),Condition2_CPM=round(cpm2[out$gene],4),CPM_log2FC=log2((cpm1[out$gene]+1)/(cpm2[out$gene]+1)),stringsAsFactors=FALSE)
    out$FDR <- stats::p.adjust(out$p_val,method="BH",n=length(all_genes))
    out$Condition1_nCells <- length(c1); out$Condition2_nCells <- length(c2); out$Condition1_nSamples <- row$nSamples1; out$Condition2_nSamples <- row$nSamples2
    tabs[[g]] <- out; row$status <- "Completed"; row$n_FDR_0.05 <- sum(out$FDR<0.05,na.rm=TRUE); summ[[g]] <- row
  }
  sm <- do.call(rbind,lapply(summ,function(r) {if(is.null(r$n_FDR_0.05)) r$n_FDR_0.05 <- NA_integer_; r}))
  rownames(sm) <- NULL
  s$gsea <- list(de=list(tables=tabs,summary=sm,group_by=group_by,condition_field=condition_field,test=test,reference=reference,
    sample_field=sample_field,min_cells=min_cells,n_genes=length(all_genes),time=format(Sys.time(),tz="UTC",usetz=TRUE)),results=NULL)
  s
}

# ---- 2. Ranking: -log10(p) x sign(log2FC) ----
gsea_rank <- function(de,fc=c("avg_log2FC","CPM_log2FC")) {
  fc <- match.arg(fc); d <- de[!is.na(de$p_val) & !is.na(de[[fc]]) & !is.na(de$gene) & nzchar(de$gene),,drop=FALSE]
  d <- d[!duplicated(d$gene),,drop=FALSE]
  p <- d$p_val; nz <- p[p>0]; p[p<=0] <- if(length(nz)) min(nz)/10 else 1e-300
  sc <- -log10(p)*sign(d[[fc]]) + 1e-6*d[[fc]]   # tiny |log2FC| term only breaks ties among equal p-values
  r <- stats::setNames(sc,d$gene); sort(r,decreasing=TRUE)
}

# ---- 3. GSEA ----
# Gene sets mapped to the dataset's symbols ignoring case (e.g. H2-D1 / H2-d1).
gsea_sets_for <- function(L,pathways,genes) {
  up <- toupper(genes); lut <- stats::setNames(genes,up)
  ss <- L$sets[intersect(pathways,names(L$sets))]
  lapply(ss,function(g) unique(stats::na.omit(unname(lut[toupper(g)]))))
}
gsea_pick_sets <- function(s,collections=NULL,pathways=NULL) {
  L <- gsea_library(gsea_org(s)); c <- L$cats
  sel <- character()
  # A collection is "Category | Sub-category", or a whole category by its name (e.g. "H: Hallmark Gene Sets").
  if(length(collections)) {key <- paste(c$GeneSet_Category,c$GeneSet_Sub_Category,sep=" | "); sel <- c$GeneSet_Name[key %in% collections | c$GeneSet_Category %in% collections]}
  sel <- unique(c(pathways,sel)); sel <- intersect(sel,names(L$sets))
  if(!length(sel)) stop("Choose at least one gene-set collection or pathway.")
  sel
}
run_gsea <- function(s,collections=NULL,pathways=NULL,cell_types=NULL,fc="avg_log2FC",min_size=10,max_size=500,seed=101,progress=NULL) {
  if(!requireNamespace("fgsea",quietly=TRUE)) stop(gsea_install_hint())
  de <- s$gsea$de; if(is.null(de) || !length(de$tables)) stop("Run differential expression per cell type first.")
  sel <- gsea_pick_sets(s,collections,pathways)
  if(length(sel)>20000) stop("Too many gene sets (",length(sel),"); choose fewer collections (at most 20,000 sets).")
  L <- gsea_library(gsea_org(s))
  ct <- if(length(cell_types)) intersect(cell_types,names(de$tables)) else names(de$tables)
  if(!length(ct)) stop("No cell type with completed DE among those chosen.")
  res <- list(); ranks <- list()
  for(i in seq_along(ct)) {
    g <- ct[i]; if(is.function(progress)) progress(i/length(ct),paste("GSEA:",g))
    r <- gsea_rank(de$tables[[g]],fc); ranks[[g]] <- r
    sets <- gsea_sets_for(L,sel,names(r)); sets <- sets[lengths(sets)>=min_size & lengths(sets)<=max_size]
    if(!length(sets)) {res[[g]] <- NULL; next}
    set.seed(seed)
    f <- suppressWarnings(fgsea::fgseaMultilevel(pathways=sets,stats=r,minSize=min_size,maxSize=max_size,eps=0,nPermSimple=5000,nproc=1))
    f <- as.data.frame(f)
    out <- data.frame(cell_type=g,pathway=f$pathway,set_size=f$size,ES=f$ES,NES=f$NES,pval=f$pval,FDR=f$padj,
      leading_edge_n=lengths(f$leadingEdge),leading_edge=vapply(f$leadingEdge,paste,"",collapse="/"),stringsAsFactors=FALSE)
    res[[g]] <- out[order(out$pval,-abs(out$NES)),,drop=FALSE]
  }
  cats <- L$cats[match(sel,L$cats$GeneSet_Name),c("GeneSet_Name","GeneSet_Category","GeneSet_Sub_Category")]
  s$gsea$results <- list(tables=res,ranks=ranks,sets=sel,collections=collections,pathways=pathways,fc=fc,min_size=min_size,max_size=max_size,seed=seed,
    org=gsea_org(s),library=L$file,categories=cats,version=as.character(utils::packageVersion("fgsea")),time=format(Sys.time(),tz="UTC",usetz=TRUE))
  s
}
gsea_all <- function(s) {r <- s$gsea$results$tables; if(is.null(r) || !length(r)) return(data.frame()); x <- do.call(rbind,r); rownames(x) <- NULL; x}

# ---- tables and summary for the agent / UI ----
gsea_summary_table <- function(s,fdr=0.05) {
  x <- gsea_all(s); if(!nrow(x)) return(data.frame())
  a <- do.call(rbind,lapply(split(x,x$cell_type),function(z) data.frame(cell_type=z$cell_type[1],tested=nrow(z),
    up=sum(z$FDR<fdr & z$NES>0),down=sum(z$FDR<fdr & z$NES<0),top_up=paste(utils::head(z$pathway[z$FDR<fdr & z$NES>0][order(-z$NES[z$FDR<fdr & z$NES>0])],3),collapse="; "),
    top_down=paste(utils::head(z$pathway[z$FDR<fdr & z$NES<0][order(z$NES[z$FDR<fdr & z$NES<0])],3),collapse="; "))))
  rownames(a) <- NULL; a
}
gsea_summary_text <- function(s,fdr=0.05,n=3) {
  de <- s$gsea$de; rs <- s$gsea$results; if(is.null(rs)) stop("Run GSEA first.")
  x <- gsea_all(s); if(!nrow(x)) return("No gene set passed the size filters in any cell type.")
  comp <- paste0(de$test," vs ",de$reference)
  ok <- de$summary[de$summary$status=="Completed",,drop=FALSE]; skip <- de$summary[de$summary$status!="Completed",,drop=FALSE]
  p1 <- sprintf("Pre-ranked GSEA (%s) was run for %d cell types from '%s' on %d gene sets, ranking all genes by \u2212log10(p) \u00d7 sign(log2FC) from the Wilcoxon test of %s.",
    comp,length(rs$tables),de$group_by,length(rs$sets),comp)
  if(nrow(skip)) p1 <- paste0(p1," Skipped (fewer than ",de$min_cells," cells in a condition or test failed): ",paste(skip$cell_type,collapse=", "),".")
  sig <- x[x$FDR<fdr,,drop=FALSE]
  p1 <- paste0(p1," In total ",nrow(sig)," cell type\u2013pathway results reached FDR < ",fdr," (",sum(sig$NES>0)," enriched in ",de$test,", ",sum(sig$NES<0)," in ",de$reference,").")
  out <- p1
  if(nrow(sig)) {
    rec <- table(sig$pathway[sig$NES>0]); red <- table(sig$pathway[sig$NES<0])
    sh_up <- names(rec)[rec>=max(2,ceiling(length(rs$tables)/2))]; sh_dn <- names(red)[red>=max(2,ceiling(length(rs$tables)/2))]
    p2 <- paste0(if(length(sh_up)) paste0("Higher in ",de$test," in at least half of the cell types: ",paste(utils::head(sh_up,6),collapse=", "),". ") else "",
      if(length(sh_dn)) paste0("Lower in ",de$test," in at least half of the cell types: ",paste(utils::head(sh_dn,6),collapse=", "),". ") else "")
    per <- vapply(split(sig,sig$cell_type),function(z) {u <- z[z$NES>0,,drop=FALSE]; u <- u[order(-u$NES),,drop=FALSE]; d <- z[z$NES<0,,drop=FALSE]; d <- d[order(d$NES),,drop=FALSE]
      paste0(z$cell_type[1],": ",if(nrow(u)) paste0("up ",paste(sprintf("%s (NES %.2f)",utils::head(u$pathway,n),utils::head(u$NES,n)),collapse=", ")) else "none up",
        "; ",if(nrow(d)) paste0("down ",paste(sprintf("%s (NES %.2f)",utils::head(d$pathway,n),utils::head(d$NES,n)),collapse=", ")) else "none down")},"")
    out <- c(out,paste0(p2,"Strongest per cell type (",de$test," vs ",de$reference,"): ",paste(per,collapse=". "),"."))
  }
  few <- ok[pmin(ok$nCells1,ok$nCells2)<50,,drop=FALSE]
  c(out,paste0("Positive NES = genes of the set rank toward higher expression in ",de$test,". Cells, not samples, are the units of the Wilcoxon test (",
    paste(sprintf("%d vs %d samples",unique(ok$nSamples1),unique(ok$nSamples2)),collapse="; "),"), so p-values are optimistic; treat pathways as hypotheses",
    if(nrow(few)) paste0(", especially for cell types with fewer than 50 cells in a condition (",paste(few$cell_type,collapse=", "),")") else "","."))
}
gsea_agent_summary <- function(s,n=10) {
  rs <- s$gsea$results; de <- s$gsea$de
  list(de_summary=de$summary,comparison=paste(de$test,"vs",de$reference),ranking="-log10(p) x sign(log2FC)",n_sets=length(rs$sets),
    by_cell_type=gsea_summary_table(s),summary_paragraphs=tryCatch(gsea_summary_text(s),error=function(e) NULL),
    top_results=utils::head({x <- gsea_all(s); x <- x[order(x$FDR,-abs(x$NES)),,drop=FALSE]; x$leading_edge <- substr(x$leading_edge,1,200); x[,c("cell_type","pathway","set_size","NES","pval","FDR","leading_edge_n","leading_edge")]},n))
}

# ---- figures ----
# NES across cell types: colour = NES, size = -log10 FDR, black ring = FDR < 0.05.
gsea_fig_dot <- function(s,pathways=NULL,top=25,fdr=0.05) {
  x <- gsea_all(s); if(!nrow(x)) stop("Run GSEA first.")
  if(length(pathways)) x <- x[x$pathway %in% pathways,,drop=FALSE] else {
    b <- stats::aggregate(FDR~pathway,x,min); b <- b[order(b$FDR),,drop=FALSE]; x <- x[x$pathway %in% utils::head(b$pathway,top),,drop=FALSE]}
  if(!nrow(x)) stop("None of the chosen pathways passed the size filters.")
  o <- stats::aggregate(NES~pathway,x,mean); lev <- o$pathway[order(o$NES)]
  x$pathway <- factor(x$pathway,levels=lev); x$lab <- -log10(pmax(x$FDR,1e-10)); x$sig <- x$FDR<fdr
  de <- s$gsea$de; m <- max(2,ceiling(max(abs(x$NES))*2)/2)
  ggplot2::ggplot(x,ggplot2::aes(cell_type,pathway))+
    ggplot2::geom_point(ggplot2::aes(size=lab,fill=NES,colour=sig),shape=21,stroke=.7)+
    ggplot2::scale_fill_gradient2(low="#3B6FB6",mid="#F5F5F5",high="#C0392B",midpoint=0,limits=c(-m,m),name=paste0("NES\n(+ = higher in ",de$test,")"))+
    ggplot2::scale_size_continuous(range=c(1.5,7),name="\u2212log10 FDR")+
    ggplot2::scale_colour_manual(values=c(`FALSE`="#BBBBBB",`TRUE`="black"),labels=c(`FALSE`="no",`TRUE`="yes"),name=paste0("FDR < ",fdr),drop=FALSE)+
    ggplot2::labs(x=NULL,y=NULL,title=paste0("GSEA, ",de$test," vs ",de$reference),subtitle="Ranked by \u2212log10(p) \u00d7 sign(log2FC), Wilcoxon per cell type")+
    ggplot2::theme_minimal(base_size=11)+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45,hjust=1),panel.border=ggplot2::element_rect(fill=NA,colour="#DDDDDD"))
}
gsea_dot_size <- function(s,pathways=NULL,top=25) {x <- gsea_all(s); np <- if(length(pathways)) length(pathways) else min(top,length(unique(x$pathway)))
  nc <- length(unique(x$cell_type)); lab <- if(nrow(x)) max(nchar(as.character(x$pathway))) else 20
  c(width=min(30,max(7,3+.07*lab+.55*nc+2.5)),height=min(40,max(4.5,2.5+.3*np)))}

# Running enrichment score (classic weighted, p = 1) for a gene set on a ranked list.
gsea_running <- function(r,genes) {
  hit <- names(r) %in% genes; w <- abs(r)*hit; nh <- sum(hit); if(!nh) return(NULL)
  ph <- cumsum(w)/sum(w); pm <- cumsum(!hit)/(length(r)-nh); data.frame(pos=seq_along(r),es=ph-pm,hit=hit,score=as.numeric(r))
}
# gseaplot2-style figure: running ES, hits, ranked metric.
gsea_fig_enrich <- function(s,cell_type,pathway) {
  rs <- s$gsea$results; r <- rs$ranks[[cell_type]]; if(is.null(r)) stop("No ranking for ",cell_type,".")
  L <- gsea_library(rs$org); g <- gsea_sets_for(L,pathway,names(r))[[1]]; d <- gsea_running(r,g); if(is.null(d)) stop("No genes of ",pathway," in the ranking.")
  row <- rs$tables[[cell_type]]; row <- row[row$pathway==pathway,,drop=FALSE]; de <- s$gsea$de
  ttl <- paste0(pathway,"\n",cell_type,if(nrow(row)) sprintf("   NES %.2f, p %.2g, FDR %.2g",row$NES,row$pval,row$FDR) else "")
  pk <- d$pos[which.max(abs(d$es))]
  a <- ggplot2::ggplot(d,ggplot2::aes(pos,es))+ggplot2::geom_hline(yintercept=0,colour="grey60")+ggplot2::geom_line(colour="#2E8B57",linewidth=.9)+
    ggplot2::geom_vline(xintercept=pk,linetype=2,colour="#C0392B",linewidth=.4)+ggplot2::labs(x=NULL,y="Running enrichment score",title=ttl)+
    ggplot2::theme_classic(base_size=11)+ggplot2::theme(axis.text.x=ggplot2::element_blank(),axis.ticks.x=ggplot2::element_blank(),plot.title=ggplot2::element_text(size=11))
  b <- ggplot2::ggplot(d[d$hit,],ggplot2::aes(x=pos,xend=pos,y=0,yend=1))+ggplot2::geom_segment(linewidth=.25)+ggplot2::scale_x_continuous(limits=range(d$pos))+
    ggplot2::theme_void()+ggplot2::theme(panel.border=ggplot2::element_rect(fill=NA,colour="grey70"))
  cc <- ggplot2::ggplot(d,ggplot2::aes(pos,score))+ggplot2::geom_area(fill="grey70")+ggplot2::geom_hline(yintercept=0,colour="grey40")+
    ggplot2::coord_cartesian(ylim=c(-1,1)*max(1,stats::quantile(abs(d$score),.995)))+
    ggplot2::labs(x=paste0("Rank in ordered gene list (left: higher in ",de$test,"; right: higher in ",de$reference,")"),y="\u2212log10 p \u00d7 sign")+ggplot2::theme_classic(base_size=11)
  patchwork::wrap_plots(a,b,cc,ncol=1,heights=c(3,.6,1.4))
}
# One pathway across cell types: running ES curves.
gsea_fig_across <- function(s,pathway) {
  rs <- s$gsea$results; L <- gsea_library(rs$org)
  d <- do.call(rbind,lapply(names(rs$ranks),function(k) {r <- rs$ranks[[k]]; g <- gsea_sets_for(L,pathway,names(r))[[1]]; z <- gsea_running(r,g); if(is.null(z)) return(NULL)
    t <- rs$tables[[k]]; t <- t[t$pathway==pathway,,drop=FALSE]
    z$cell_type <- paste0(k,if(nrow(t)) sprintf(" (NES %.2f, FDR %.2g)",t$NES,t$FDR) else ""); z$frac <- z$pos/max(z$pos); z}))
  if(is.null(d)) stop("No genes of ",pathway," in the rankings.")
  ggplot2::ggplot(d,ggplot2::aes(frac,es,colour=cell_type))+ggplot2::geom_hline(yintercept=0,colour="grey60")+ggplot2::geom_line(linewidth=.8)+
    ggplot2::labs(x=paste0("Relative rank (left: higher in ",s$gsea$de$test,")"),y="Running enrichment score",colour=NULL,title=pathway)+
    ggplot2::theme_classic(base_size=11)+ggplot2::theme(legend.position="right",legend.text=ggplot2::element_text(size=9))
}
gsea_leading_edge <- function(s,cell_type,pathway) {
  t <- s$gsea$results$tables[[cell_type]]; t <- t[t$pathway==pathway,,drop=FALSE]; if(!nrow(t)) return(data.frame())
  g <- strsplit(t$leading_edge,"/",fixed=TRUE)[[1]]; de <- s$gsea$de$tables[[cell_type]]; r <- s$gsea$results$ranks[[cell_type]]
  x <- de[match(g,de$gene),c("gene","avg_log2FC","p_val","FDR","pct.1","pct.2","CPM_log2FC"),drop=FALSE]
  x$rank <- match(g,names(r)); x$rank_score <- unname(r[g]); x[order(-abs(x$rank_score)),,drop=FALSE]
}

# ---- export ----
gsea_write_de_xlsx <- function(s,file) {
  de <- s$gsea$de; wb <- openxlsx::createWorkbook(); used <- character()
  openxlsx::addWorksheet(wb,"DE_summary"); openxlsx::writeData(wb,"DE_summary",de$summary); used <- "DE_summary"
  sh <- function(k) cmp_xlsx_sheet(gsub("\u03b3\u03b4","gd",gsub("\u03b1\u03b2","ab",k)))
  for(k in names(de$tables)) {nm <- substr(sh(k),1,31); i <- 1L; while(tolower(nm) %in% tolower(used)) {i <- i+1L; nm <- paste0(substr(sh(k),1,27),"_",i)}
    used <- c(used,nm); openxlsx::addWorksheet(wb,nm); openxlsx::writeData(wb,nm,de$tables[[k]])}
  openxlsx::saveWorkbook(wb,file,overwrite=TRUE)
}
