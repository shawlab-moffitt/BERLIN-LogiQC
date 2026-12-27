# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Pathway scores (UCell) and a feature explorer: any metadata column or gene, on the UMAP or as violin/box plots,
# compared across groups (clusters, annotations) and between conditions within each group, with statistics that
# respect the replicate structure (cells from one sample are not independent).

# ---- 1. UCell pathway scores ----
ucell_col <- function(x) {x <- gsub("[^A-Za-z0-9]+","_",x); x <- gsub("^_+|_+$","",x); paste0("UCell_",substr(x,1,80))}
ucell_parse_custom <- function(txt) {if(is.null(txt) || !nzchar(trimws(txt)) || identical(trimws(txt),"none")) return(list())
  parts <- trimws(unlist(strsplit(txt,"[;\n]+"))); parts <- parts[grepl(":",parts)]
  out <- lapply(parts,function(p) {g <- trimws(unlist(strsplit(sub("^[^:]*:","",p),"[,[:space:]]+"))); g[nzchar(g)]})
  names(out) <- trimws(sub(":.*$","",parts)); out[lengths(out)>0 & nzchar(names(out))]}

# pathways: names from the gene-set library (e.g. HALLMARK.E2F_TARGETS); custom: "Name: g1, g2, ...; Name2: ...".
ucell_score <- function(s,pathways=character(),custom="",min_genes=3,max_sets=60) {
  need(s,"clustered"); sets <- list()
  if(length(pathways)) {L <- gsea_library(gsea_org(s)); miss <- setdiff(pathways,names(L$sets)); if(length(miss)) stop("Not in the gene-set library: ",paste(utils::head(miss,3),collapse=", "))
    sets <- L$sets[pathways]}
  sets <- c(sets,ucell_parse_custom(custom)); if(!length(sets)) stop("Choose at least one pathway or type a gene set (Name: Gene1, Gene2, ...).")
  if(length(sets)>max_sets) stop("Score at most ",max_sets," gene sets at a time.")
  a <- expr_assay(s); obj <- s$object; univ <- rownames(obj[[a]])
  listed <- lapply(sets,function(g) unique(as.character(g)))
  sets <- lapply(sets,function(g) bf_ci(unique(g),univ)); n <- lengths(sets)
  short <- names(sets)[n<min_genes]; sets <- sets[n>=min_genes]
  if(!length(sets)) stop("No gene set has at least ",min_genes," genes measured in this dataset.")
  orig <- names(sets); cols <- make.unique(ucell_col(orig),sep="_"); names(sets) <- cols
  if(requireNamespace("UCell",quietly=TRUE)) {
    x <- UCell::ScoreSignatures_UCell(SeuratObject::LayerData(obj,assay=a,layer=if(a=="SCT") "data" else "counts"),features=sets,ncores=1,name="")
    m <- as.matrix(x[colnames(obj),cols,drop=FALSE]); method <- "UCell"
  } else {
    Seurat::DefaultAssay(obj) <- a; q <- Seurat::AddModuleScore(obj,features=unname(sets),name="ucelltmp",assay=a,seed=1)
    m <- as.matrix(q[[paste0("ucelltmp",seq_along(sets))]]); colnames(m) <- cols; method <- "Seurat module score (UCell not installed)"
  }
  for(k in cols) obj[[k]] <- m[,k]
  s$object <- obj
  info <- data.frame(column=cols,gene_set=orig,genes_used=unname(lengths(sets)),method=method,stringsAsFactors=FALSE)
  old <- s$ucell$table; if(!is.null(old)) old <- old[!old$column %in% cols,,drop=FALSE]
  keep_old <- function(x) if(is.null(x)) list() else x[setdiff(names(x),cols)]
  s$ucell <- list(table=rbind(old,info),method=method,assay=a,time=format(Sys.time(),"%Y-%m-%d %H:%M"),too_small=short,
    genes=c(keep_old(s$ucell$genes),stats::setNames(lapply(sets,unname),cols)),listed=c(keep_old(s$ucell$listed),stats::setNames(listed[orig],cols)))
  s
}
ucell_summary <- function(s) {t <- s$ucell$table; if(is.null(t)) return(data.frame()); t[t$column %in% names(s$object[[]]),,drop=FALSE]}

# ---- 2. Feature values ----
fx_meta_choices <- function(s) {if(is.null(s$object)) return(character()); m <- s$object[[]]
  num <- names(m)[vapply(m,is.numeric,TRUE)]; cat <- setdiff(names(m),num)
  cat <- cat[vapply(cat,function(k) {u <- length(unique(m[[k]])); u>=2 && u<=60},TRUE)]
  uc <- grep("^UCell_",num,value=TRUE)
  c(labelled(uc,paste0("Pathway score: ",sub("^UCell_","",uc))),labelled(setdiff(num,uc),paste0("Numeric: ",setdiff(num,uc))),labelled(cat,paste0("Categorical: ",cat)))}
fx_values <- function(s,feature,source=c("auto","meta","gene")) {
  source <- match.arg(source); m <- s$object[[]]
  if(source!="gene" && feature %in% names(m)) {v <- m[[feature]]
    return(list(values=if(is.numeric(v)) as.numeric(v) else as.character(v),type=if(is.numeric(v)) "numeric" else "categorical",label=feature,source="metadata"))}
  if(source=="meta") stop("Unknown metadata column: ",feature)
  a <- expr_assay(s); g <- bf_ci(feature,rownames(s$object[[a]])); if(!length(g)) stop("Not a metadata column or a measured gene: ",feature)
  v <- SeuratObject::LayerData(s$object,assay=a,layer="data")[g[1],]
  list(values=as.numeric(v),type="numeric",label=g[1],source=paste("gene,",expr_assay_label(a)))
}
fx_groups <- function(s,group_by) {if(is.null(group_by) || identical(group_by,"none")) return(rep("All cells",ncol(s$object)))
  g <- as.character(cmp_group_vector(s,group_by)); if(identical(group_by,"cluster") || startsWith(group_by,"level:")) g <- paste0("C",g); g}
fx_order <- function(x) {u <- unique(x[!is.na(x)]); n <- suppressWarnings(as.numeric(sub("^C([0-9]+).*$","\\1",u))); if(!anyNA(n)) u[order(n)] else sort(u)}
fx_condition_choices <- function(s) {if(is.null(s$object)) return(character()); m <- s$object[[]]
  f <- names(m)[vapply(names(m),function(k) !is.numeric(m[[k]]) && {u <- length(unique(stats::na.omit(m[[k]]))); u>=2 && u<=8},TRUE)]
  d <- s$condition$design$condition_field; c(if(!is.null(d) && d %in% f) d,setdiff(f,d))}
fx_replicate_field <- function(s,cond_field,rep_field="auto") {m <- s$object[[]]
  if(!identical(rep_field,"auto")) return(if(identical(rep_field,"none") || !rep_field %in% names(m)) NULL else rep_field)
  d <- s$condition$design; if(!is.null(d$replicate_field) && !identical(d$replicate_field,"none") && d$replicate_field %in% names(m)) return(d$replicate_field)
  for(k in c("sample","orig.ident","replicate","sample_id")) if(k %in% names(m) && length(unique(m[[k]]))>length(unique(m[[cond_field]]))) return(k)
  NULL}

# ---- 3. Statistics ----
fx_bh <- function(p) if(length(p)) stats::p.adjust(p,"BH") else p
fx_stars <- function(p) ifelse(is.na(p),"",ifelse(p<0.001,"***",ifelse(p<0.01,"**",ifelse(p<0.05,"*","ns"))))
# Linear mixed model value ~ condition + (1 | replicate), likelihood-ratio test against value ~ (1 | replicate).
# Uses nlme (ships with R); lme4 is avoided because a Matrix/lme4 binary mismatch can crash the R session.
fx_lmm_p <- function(v,cond,rep) {if(!requireNamespace("nlme",quietly=TRUE)) return(NA_real_)
  d <- data.frame(v=v,c=factor(cond),r=factor(rep)); if(nlevels(d$c)<2 || nlevels(d$r)<3 || stats::sd(d$v)==0) return(NA_real_)
  tryCatch(suppressWarnings({m1 <- nlme::lme(v~c,random=~1|r,data=d,method="ML",control=nlme::lmeControl(opt="optim",returnObject=TRUE))
    m0 <- nlme::lme(v~1,random=~1|r,data=d,method="ML",control=nlme::lmeControl(opt="optim",returnObject=TRUE))
    stats::pchisq(2*(as.numeric(stats::logLik(m1))-as.numeric(stats::logLik(m0))),df=nlevels(d$c)-1,lower.tail=FALSE)}),error=function(e) NA_real_)}

# Numeric feature. Across groups: Kruskal-Wallis, then each group vs all other cells (Wilcoxon, BH).
# Between conditions in each group: replicate-level test (mixed model or t-test on replicate means) as the primary p,
# cell-level Wilcoxon reported for reference only (it treats cells as independent and overstates significance).
fx_stats <- function(s,feature,source="auto",group_by="cluster",cond_field=NULL,test=NULL,reference=NULL,rep_field="auto",groups=NULL,min_cells=10) {
  fv <- fx_values(s,feature,source); g <- fx_groups(s,group_by); m <- s$object[[]]
  keep <- !is.na(g) & !is.na(fv$values); if(length(groups)) keep <- keep & g %in% groups
  out <- list(feature=fv$label,type=fv$type,source=fv$source,group_by=group_by,notes=character())
  if(fv$type=="numeric") {
    v <- fv$values; lv <- fx_order(g[keep])
    if(length(lv)>=2) {kw <- stats::kruskal.test(v[keep],factor(g[keep]))
      out$across <- do.call(rbind,lapply(lv,function(k) {a <- v[keep & g==k]; b <- v[keep & g!=k]
        data.frame(group=k,n_cells=length(a),mean=mean(a),median=stats::median(a),mean_others=mean(b),diff_vs_others=mean(a)-mean(b),
          p_wilcoxon=if(length(a)>=3 && length(b)>=3) suppressWarnings(stats::wilcox.test(a,b)$p.value) else NA_real_)}))
      out$across$fdr <- fx_bh(out$across$p_wilcoxon); out$kruskal_p <- kw$p.value
      out$notes <- c(out$notes,sprintf("Across %d groups: Kruskal-Wallis p = %s (cell level); each group vs all other cells by Wilcoxon, BH-adjusted.",length(lv),format.pval(kw$p.value,digits=2)))}
    if(!is.null(cond_field) && !identical(cond_field,"none")) {
      cond <- as.character(m[[cond_field]]); cl <- unique(stats::na.omit(cond[keep]))
      d <- s$condition$design; same <- !is.null(d) && identical(d$condition_field,cond_field)
      reference <- reference %||% (if(same) d$reference) %||% sort(cl)[1]; test <- test %||% (if(same) d$test) %||% setdiff(sort(cl),reference)[1]
      rf <- fx_replicate_field(s,cond_field,rep_field); rep <- if(!is.null(rf)) as.character(m[[rf]]) else NULL
      rows <- lapply(c("All cells",lv),function(k) {ix <- keep & (k=="All cells" | g==k); a <- ix & cond==test; b <- ix & cond==reference
        if(sum(a)<min_cells || sum(b)<min_cells) return(NULL)
        r <- data.frame(group=k,n_test=sum(a),n_reference=sum(b),mean_test=mean(v[a]),mean_reference=mean(v[b]),diff=mean(v[a])-mean(v[b]),
          p_cell_wilcoxon=suppressWarnings(stats::wilcox.test(v[a],v[b])$p.value),reps_test=NA_integer_,reps_reference=NA_integer_,p_replicate_t=NA_real_,p_mixed_model=NA_real_)
        if(!is.null(rep)) {ra <- tapply(v[a],rep[a],mean); rb <- tapply(v[b],rep[b],mean); na <- tapply(v[a],rep[a],length); nb <- tapply(v[b],rep[b],length)
          ra <- ra[na>=3]; rb <- rb[nb>=3]; r$reps_test <- length(ra); r$reps_reference <- length(rb)
          if(length(ra)>=2 && length(rb)>=2) {r$p_replicate_t <- tryCatch(stats::t.test(ra,rb)$p.value,error=function(e) NA_real_)
            ii <- a|b; r$p_mixed_model <- fx_lmm_p(v[ii],cond[ii],rep[ii])}}
        r})
      w <- do.call(rbind,rows)
      if(!is.null(w) && nrow(w)) {
        # Mixed model is primary only with >= 3 replicates per condition: with fewer, the replicate variance is poorly
        # estimated and its likelihood-ratio test is anticonservative, so the t-test on replicate means is used.
        mm_ok <- !is.na(w$p_mixed_model) & pmin(w$reps_test,w$reps_reference)>=3
        if(!is.null(rf)) {w$p_primary <- ifelse(mm_ok,w$p_mixed_model,w$p_replicate_t)
          w$test_primary <- ifelse(mm_ok,"mixed model (replicate random effect)",ifelse(!is.na(w$p_replicate_t),"t-test on replicate means","too few replicates"))}
        else {w$p_primary <- w$p_cell_wilcoxon; w$test_primary <- "cell-level Wilcoxon (no replicates)"}
        sub <- w$group!="All cells"; w$fdr_primary <- NA_real_; w$fdr_primary[sub] <- fx_bh(w$p_primary[sub]); w$fdr_primary[!sub] <- w$p_primary[!sub]
        w$signif <- fx_stars(w$fdr_primary)
        out$within <- w; out$test <- test; out$reference <- reference; out$cond_field <- cond_field; out$rep_field <- rf
        out$notes <- c(out$notes,paste0(test," vs ",reference," within each group. Primary p: ",
          if(!is.null(rf)) paste0("Welch t-test on per-",rf," means (pseudobulk), or, with at least 3 replicates per condition, a linear mixed model with ",rf," as a random effect (likelihood-ratio test; nlme); BH-adjusted across groups. ")
          else "no replicate column, so only the cell-level Wilcoxon test is available; it treats cells as independent and overstates significance. ",
          "The cell-level Wilcoxon p is shown for reference only. Groups with fewer than 2 replicates (of >= 3 cells) per condition get no primary p."))
        if(!is.null(rf) && min(c(w$reps_test,w$reps_reference),na.rm=TRUE)<3) out$notes <- c(out$notes,"With 2 replicates per condition, replicate-level tests have little power; treat non-significant results as inconclusive rather than as no effect.")}
    }
  } else {
    v <- fv$values; tb <- table(g[keep],v[keep]); out$counts <- as.data.frame.matrix(tb)
    if(nrow(tb)>=2 && ncol(tb)>=2) {ct <- suppressWarnings(stats::chisq.test(tb)); out$chisq_p <- ct$p.value
      out$notes <- c(out$notes,sprintf("Distribution of %s across groups: chi-square p = %s (cell level).",fv$label,format.pval(ct$p.value,digits=2)))}
    if(!is.null(cond_field) && !identical(cond_field,"none")) {
      cond <- as.character(m[[cond_field]]); cl <- unique(stats::na.omit(cond[keep])); d <- s$condition$design; same <- !is.null(d) && identical(d$condition_field,cond_field)
      reference <- reference %||% (if(same) d$reference) %||% sort(cl)[1]; test <- test %||% (if(same) d$test) %||% setdiff(sort(cl),reference)[1]
      rf <- fx_replicate_field(s,cond_field,rep_field); rep <- if(!is.null(rf)) as.character(m[[rf]]) else NULL
      rows <- lapply(c("All cells",fx_order(g[keep])),function(k) {ix <- keep & (k=="All cells" | g==k); a <- ix & cond==test; b <- ix & cond==reference
        if(sum(a)<min_cells || sum(b)<min_cells) return(NULL)
        do.call(rbind,lapply(sort(unique(v[a|b])),function(l) {
          r <- data.frame(group=k,level=l,pct_test=100*mean(v[a]==l),pct_reference=100*mean(v[b]==l),
            p_cell_fisher=tryCatch(stats::fisher.test(matrix(c(sum(v[a]==l),sum(v[a]!=l),sum(v[b]==l),sum(v[b]!=l)),2))$p.value,error=function(e) NA_real_),p_replicate_t=NA_real_)
          if(!is.null(rep)) {pa <- tapply(v[a]==l,rep[a],mean); pb <- tapply(v[b]==l,rep[b],mean)
            if(length(pa)>=2 && length(pb)>=2) r$p_replicate_t <- tryCatch(stats::t.test(pa,pb)$p.value,error=function(e) NA_real_)}
          r}))})
      w <- do.call(rbind,rows)
      if(!is.null(w) && nrow(w)) {w$diff_pct <- w$pct_test-w$pct_reference
        w$p_primary <- ifelse(!is.na(w$p_replicate_t),w$p_replicate_t,w$p_cell_fisher); w$fdr_primary <- fx_bh(w$p_primary); w$signif <- fx_stars(w$fdr_primary)
        out$within <- w; out$test <- test; out$reference <- reference; out$cond_field <- cond_field; out$rep_field <- rf
        out$notes <- c(out$notes,paste0("% of cells in each category, ",test," vs ",reference,". Primary p: ",if(!is.null(rf)) paste0("t-test on per-",rf," proportions") else "cell-level Fisher's exact test (no replicates)",", BH-adjusted."))}
    }
  }
  out
}

# ---- 4. Plots ----
fx_plot <- function(s,feature,source="auto",type=c("violin","box","umap"),group_by="cluster",cond_field=NULL,groups=NULL,show_p=TRUE,stats=NULL,rep_field="auto",
  test=NULL,reference=NULL,pt_size=NULL) {
  type <- match.arg(type); fv <- fx_values(s,feature,source); g <- fx_groups(s,group_by); m <- s$object[[]]
  cf <- if(!is.null(cond_field) && !identical(cond_field,"none")) cond_field else NULL
  keep <- !is.na(g) & !is.na(fv$values); if(length(groups)) keep <- keep & g %in% groups
  if(type=="umap") {
    red <- if("umap" %in% names(s$object@reductions)) "umap" else names(s$object@reductions)[1]
    xy <- Seurat::Embeddings(s$object,red)[,1:2]; df <- data.frame(x=xy[,1],y=xy[,2],v=fv$values,stringsAsFactors=FALSE)
    if(!is.null(cf)) df$cond <- as.character(m[[cf]]); df <- df[keep,,drop=FALSE]
    if(!is.null(cf)) {df <- df[!is.na(df$cond),,drop=FALSE]; df$cond <- factor(df$cond,levels=fx_cond_levels(s,cf,unique(df$cond),test,reference))}
    if(fv$type=="numeric") df <- df[order(df$v),,drop=FALSE]
    ps <- pt_size %||% max(0.15,min(1.2,8000/nrow(df)))
    p <- ggplot2::ggplot(df,ggplot2::aes(x,y,colour=v))+ggplot2::geom_point(size=ps,stroke=0)+ggplot2::coord_equal()+
      ggplot2::labs(x=paste0(toupper(red),"_1"),y=paste0(toupper(red),"_2"),colour=NULL,title=fv$label,subtitle=fv$source)+
      ggplot2::theme_classic(base_size=12)+ggplot2::theme(axis.text=ggplot2::element_blank(),axis.ticks=ggplot2::element_blank(),plot.title=ggplot2::element_text(face="bold"))
    p <- p+(if(fv$type=="numeric") ggplot2::scale_colour_viridis_c(option="magma",direction=-1) else ggplot2::guides(colour=ggplot2::guide_legend(override.aes=list(size=3))))
    if(!is.null(cf)) p <- p+ggplot2::facet_wrap(~cond)
    return(p)
  }
  rf <- if(!is.null(cf)) stats$rep_field %||% fx_replicate_field(s,cf,rep_field) else NULL
  d <- data.frame(v=fv$values,g=g,stringsAsFactors=FALSE); if(!is.null(cf)) d$cond <- as.character(m[[cf]]); if(!is.null(rf)) d$rep <- as.character(m[[rf]]); d <- d[keep,,drop=FALSE]
  if(!is.null(cf)) d <- d[!is.na(d$cond),,drop=FALSE]
  d$g <- factor(d$g,levels=fx_order(d$g))
  if(!is.null(cf)) d$cond <- factor(d$cond,levels=fx_cond_levels(s,cf,unique(d$cond),test,reference))
  if(fv$type=="categorical") {
    agg <- if(is.null(cf)) as.data.frame(prop.table(table(g=d$g,level=d$v),1)) else as.data.frame(prop.table(table(g=d$g,cond=d$cond,level=d$v),c(1,2)))
    agg$Freq[is.na(agg$Freq)] <- 0
    p <- ggplot2::ggplot(agg,ggplot2::aes(x=if(is.null(cf)) g else cond,y=100*Freq,fill=level))+ggplot2::geom_col(width=.85)+
      ggplot2::labs(x=NULL,y="% of cells",fill=fv$label,title=paste0(fv$label," by ",if(is.null(cf)) "group" else paste("group and",cf)))+
      ggplot2::theme_bw(base_size=11)+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45,hjust=1),plot.title=ggplot2::element_text(face="bold"))
    if(!is.null(cf)) p <- p+ggplot2::facet_wrap(~g,nrow=1,labeller=ggplot2::label_wrap_gen(14))
    return(p)
  }
  pal <- c("#2E6DA4","#C0392B","#3C8D5A","#8E5EA2","#D98E04","#5B6770","#17A2B8","#E377C2")
  if(is.null(cf)) {
    p <- ggplot2::ggplot(d,ggplot2::aes(g,v))+
      (if(type=="violin") ggplot2::geom_violin(ggplot2::aes(fill=g),scale="width",trim=TRUE,colour=NA,alpha=.85) else ggplot2::geom_boxplot(ggplot2::aes(fill=g),outlier.size=.3,alpha=.85))+
      (if(type=="violin") ggplot2::geom_boxplot(width=.12,outlier.shape=NA,fill="white",alpha=.7) else NULL)+ggplot2::guides(fill="none")
    if(show_p && !is.null(stats$across)) {a <- stats$across; a <- a[a$group %in% levels(d$g),,drop=FALSE]
      top <- max(d$v)+0.04*diff(range(d$v)); p <- p+ggplot2::annotate("text",x=a$group,y=top,label=fx_stars(a$fdr),size=3.3,vjust=0)+
        ggplot2::labs(caption=paste0("Kruskal-Wallis p = ",format.pval(stats$kruskal_p,digits=2),"; stars: each group vs all other cells (Wilcoxon, BH)"))}
  } else {
    lv <- levels(d$cond)
    dg <- ggplot2::position_dodge(width=.85)
    p <- ggplot2::ggplot(d,ggplot2::aes(g,v,fill=cond))+
      (if(type=="violin") ggplot2::geom_violin(scale="width",trim=TRUE,colour=NA,alpha=.85,position=dg) else ggplot2::geom_boxplot(outlier.size=.3,alpha=.85,position=dg))+
      (if(type=="violin") ggplot2::geom_boxplot(ggplot2::aes(group=interaction(cond,g)),width=.12,outlier.shape=NA,position=dg,fill="white",alpha=.7,show.legend=FALSE) else NULL)+
      ggplot2::scale_fill_manual(values=stats::setNames(pal[seq_along(lv)],lv),name=cf)
    if(!is.null(rf)) {rm <- stats::aggregate(v~g+cond+rep,d,mean);
      p <- p+ggplot2::geom_point(data=rm,ggplot2::aes(g,v,fill=cond),position=ggplot2::position_jitterdodge(jitter.width=.08,dodge.width=.85,seed=1),
        shape=21,size=2.3,colour="black",stroke=.6,inherit.aes=FALSE,show.legend=FALSE)}
    if(show_p && !is.null(stats$within)) {w <- stats$within; w <- w[w$group %in% levels(d$g),,drop=FALSE]
      top <- max(d$v)+0.04*diff(range(d$v)); p <- p+ggplot2::annotate("text",x=w$group,y=top,label=ifelse(w$fdr_primary<0.001,"p<0.001",paste0("p=",signif(w$fdr_primary,2))),size=3,vjust=0)+
        ggplot2::labs(caption=paste0(stats$test," vs ",stats$reference,": BH-adjusted ",unique(w$test_primary)[1],if(!is.null(rf)) paste0("; outlined dots = mean per ",rf) else ""))}
  }
  p+ggplot2::labs(x=NULL,y=fv$label,title=paste0(fv$label,if(!is.null(cf)) paste0(" by group and ",cf) else " by group"),subtitle=fv$source)+
    ggplot2::theme_bw(base_size=11)+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45,hjust=1),plot.title=ggplot2::element_text(face="bold"),legend.position="top")
}
fx_cond_levels <- function(s,cf,present,test=NULL,reference=NULL) {d <- s$condition$design; same <- !is.null(d) && identical(d$condition_field,cf)
  first <- c(reference %||% (if(same) d$reference),test %||% (if(same) d$test)); c(intersect(first,present),setdiff(sort(present),first))}
fx_plot_size <- function(s,type,group_by,groups=NULL,cond=FALSE) {k <- if(length(groups)) length(groups) else length(unique(fx_groups(s,group_by)))
  if(identical(type,"umap")) c(width=if(cond) 11 else 6.5,height=if(cond) 5.5 else 5.5) else c(width=min(22,3+(if(cond) 0.85 else 0.55)*k),height=5.2)}

# Aggregate result for the agent / Explain (no cell-level data).
fx_stats_brief <- function(st,max_rows=40) {r <- list(feature=st$feature,type=st$type,source=st$source,group_by=st$group_by,notes=st$notes)
  rnd <- function(d) {if(is.null(d)) return(NULL); d <- utils::head(d,max_rows); num <- vapply(d,is.numeric,TRUE); d[num] <- lapply(d[num],signif,3); d}
  r$across <- rnd(st$across); r$within <- rnd(st$within); r$kruskal_p <- st$kruskal_p; r$chisq_p <- st$chisq_p; r$test <- st$test; r$reference <- st$reference; r}

# One table for download: both comparisons, columns filled where they differ.
fx_stats_table <- function(st) {parts <- list(
    if(!is.null(st$within)) data.frame(feature=st$feature,comparison=paste(st$test,"vs",st$reference,"within group"),st$within,check.names=FALSE),
    if(!is.null(st$across)) data.frame(feature=st$feature,comparison="group vs all other cells",st$across,check.names=FALSE))
  parts <- Filter(Negate(is.null),parts); if(!length(parts)) return(data.frame(feature=st$feature,note=paste(st$notes,collapse=" ")))
  cols <- unique(unlist(lapply(parts,names)))
  do.call(rbind,lapply(parts,function(d) {for(k in setdiff(cols,names(d))) d[[k]] <- NA; d[cols]}))}
