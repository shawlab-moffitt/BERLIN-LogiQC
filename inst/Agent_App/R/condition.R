# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Condition comparison: treatment or genotype differences within each cluster, and cluster composition.
#
# Experimental design (saved by the researcher, part of the study context):
#   condition column + reference and test groups, the biological replicate column (mouse, donor, sample),
#   and a short description of each group. The condition and replicate columns are written into the study
#   context (Playbook) as condition_field / donor_field, so the QC playbook audit and the report use them too.
# Cell groupings: clusters, identities, any metadata column, or researcher-defined groups that merge clusters,
#   identities or metadata levels under new names (e.g. "Tpex: 0, 1").
# Differential expression per group: pseudobulk edgeR quasi-likelihood on summed counts per replicate
#   (replicate-aware, recommended) or a cell-level Wilcoxon test (exploratory: cells are not independent).
# Composition: proportions per replicate or condition, with a propeller-style test (arcsine-square-root
#   proportions per replicate, t-test, BH) when each condition has at least two replicates.
# The agent sees aggregate tables only (counts, statistics, gene names); replicate names are not sent.

cmp_default <- function() list(design=NULL,groupings=list(),diffexp=NULL,composition=NULL)

cmp_meta_fields <- function(s,max_levels=40) {
  if(is.null(s$object)) return(character())
  m <- s$object[[]]; n <- ncol(s$object)
  skip <- grepl("^seurat_clusters$|_snn_res\\.|^nCount_|^nFeature_|^percent\\.mt$|^S\\.Score$|^G2M\\.Score$|pANN|^cmp_",names(m))
  ok <- vapply(names(m),function(k) {v<-m[[k]]; u<-length(unique(v[!is.na(v)]))
    if(is.numeric(v) && (u>20 || any(abs(v-round(v))>1e-8,na.rm=TRUE))) return(FALSE); u>=2 && u<=max_levels && u<n/5},TRUE)
  names(m)[ok & !skip]
}
cmp_levels <- function(s,field) {v<-as.character(s$object[[field]][,1]); sort(unique(v[!is.na(v)&nzchar(v)]))}

# Suggested design: study-context fields first, then column names; reference = a control-like level.
cmp_suggest <- function(s) {
  f <- cmp_meta_fields(s,12); c <- s$playbook$context
  pick <- function(cands,pat) {x<-cands[cands %in% f]; if(length(x)) return(x[1]); y<-f[grepl(pat,f,ignore.case=TRUE)]; if(length(y)) y[1] else ""}
  cond <- pick(c$condition_field,"^(condition|genotype|treatment|group|arm|status|stim|disease)")
  rep <- pick(c$donor_field,"^(sample|sample_id|mouse|donor|patient|subject|replicate|orig\\.ident)$")
  if(identical(rep,cond)) rep <- ""
  lev <- if(nzchar(cond)) cmp_levels(s,cond) else character()
  ctrl <- lev[grepl("^(wt|wildtype|wild[ _-]?type|ctrl|control|vehicle|untreated|naive|pbs|dmso|mock|healthy|normal|baseline|pre|day ?0)",lev,ignore.case=TRUE)]
  ref <- if(length(ctrl)) ctrl[1] else if(length(lev)) lev[1] else ""
  test <- setdiff(lev,ref); test <- if(length(test)) test[1] else ""
  list(condition_field=cond,reference=ref,test=test,replicate_field=rep,descriptions="")
}

cmp_set_design <- function(s,condition_field,reference,test,replicate_field="none",descriptions="") {
  need(s,"loaded")
  if(!condition_field %in% cmp_meta_fields(s,12)) stop("Choose a condition column (treatment or genotype) with 2-12 groups.")
  lev <- cmp_levels(s,condition_field)
  if(!reference %in% lev || !test %in% lev || identical(reference,test)) stop("Choose two different groups of the condition column as reference and test.")
  if(is.null(replicate_field) || !nzchar(replicate_field)) replicate_field <- "none"
  if(!identical(replicate_field,"none")) {
    if(!replicate_field %in% names(s$object[[]])) stop("Replicate column not found in metadata.")
    if(identical(replicate_field,condition_field)) stop("The replicate column must identify mice, donors or samples, not the condition.")
  }
  if(!is.character(descriptions) || length(descriptions)!=1 || nchar(descriptions)>500) stop("Group descriptions must be one text of at most 500 characters.")
  s$condition$design <- list(condition_field=condition_field,reference=reference,test=test,replicate_field=replicate_field,
    descriptions=trimws(descriptions),saved=format(Sys.time(),tz="UTC",usetz=TRUE))
  # Part of the study design: the playbook context and design audit use the same columns.
  ctx <- s$playbook$context
  if(!identical(ctx$condition_field,condition_field) || (!identical(replicate_field,"none") && !identical(ctx$donor_field,replicate_field))) {
    ctx$condition_field <- condition_field
    if(!identical(replicate_field,"none") && replicate_field %in% names(s$raw[[]])) ctx$donor_field <- replicate_field
    s$playbook$context <- ctx; s$playbook$comparison <- NULL
  }
  s$condition$diffexp <- NULL; s$condition$composition <- NULL
  s
}

cmp_need_design <- function(s) {
  d <- s$condition$design
  if(is.null(d)) stop("Confirm the comparison design (condition column, reference and test groups) in the Condition comparison tab first.")
  if(!d$condition_field %in% names(s$object[[]])) stop("Confirm the comparison design again: its condition column is no longer in the metadata.")
  d
}

# Replicates per condition (counts only), and whether each replicate sits in one condition.
cmp_design_check <- function(s) {
  d <- s$condition$design; if(is.null(d)) return(NULL)
  m <- s$object[[]]; cond <- as.character(m[[d$condition_field]])
  out <- list(cells=as.list(table(factor(cond[cond %in% c(d$reference,d$test)],levels=c(d$reference,d$test)))))
  if(!identical(d$replicate_field,"none")) {
    rep <- as.character(m[[d$replicate_field]]); k <- cond %in% c(d$reference,d$test) & !is.na(rep)
    pr <- unique(data.frame(c=cond[k],r=rep[k]))
    out$replicates <- as.list(table(factor(pr$c,levels=c(d$reference,d$test))))
    out$replicate_spans_conditions <- any(duplicated(pr$r))
    out$pseudobulk_possible <- all(unlist(out$replicates)>=2) && !out$replicate_spans_conditions
  } else out$pseudobulk_possible <- FALSE
  out
}

# ---- what each group is: every table carries an identity column ----
cl_identity <- function(s,k) {id <- tryCatch(de_cluster_identity(s,as.character(k))$cell_type,error=function(e) "")
  if(!length(id) || is.null(id) || !nzchar(id) || id %in% c("Unresolved","Unassigned")) "not annotated" else id}
# Active cluster(s) that a group's cells fall in, with their identity, e.g. "cluster 3 (CD8 T cell) 92%".
cmp_group_identity <- function(s,group_by,groups) {
  if(identical(group_by,"cluster")) return(vapply(groups,function(k) cl_identity(s,k),""))
  if(!startsWith(group_by,"level:") && !startsWith(group_by,"custom:")) return(as.character(groups))
  g <- cmp_group_vector(s,group_by); cl <- as.character(s$object$seurat_clusters)
  vapply(groups,function(k) {t <- sort(table(cl[g==k]),decreasing=TRUE); if(!length(t)) return("")
    top <- head(t[t/sum(t)>=0.2],2); paste(paste0("cluster ",names(top)," (",vapply(names(top),function(x) cl_identity(s,x),""),") ",round(100*top/sum(t)),"%"),collapse="; ")},"")
}

# ---- cell groupings ----
cmp_identity <- function(s) {
  cl <- as.character(s$object$seurat_clusters); lev <- unique(cl)
  lab <- vapply(lev,function(k) {id<-tryCatch(de_cluster_identity(s,k)$cell_type,error=function(e) "")
    if(length(id) && nzchar(id) && !id %in% c("Unresolved","Unassigned")) id else paste("Cluster",k)},"")
  unname(lab[match(cl,lev)])
}
cmp_group_choices <- function(s) {
  if(is.null(s$object)) return(character())
  ch <- c()
  if(at_least(s,"clustered")) ch <- c("Clusters"="cluster","Cell identities (reviewed, proposed or top-ranked)"="identity")
  if(!is.null(s$clustering) && length(s$clustering$levels)>1) ch <- c(ch,setNames(paste0("level:",s$clustering$levels),paste0("Clusters at resolution ",cl_fmt(s$clustering$levels))))
  if(length(s$condition$groupings)) ch <- c(ch,setNames(paste0("custom:",names(s$condition$groupings)),paste0("Your grouping: ",names(s$condition$groupings))))
  f <- setdiff(cmp_meta_fields(s),c(s$condition$design$condition_field,s$condition$design$replicate_field))
  c(ch,labelled(f,paste0("Metadata: ",f)))
}
cmp_source_values <- function(s,source) if(startsWith(source,"level:")) {r<-as.numeric(sub("^level:","",source)); if(!cl_col(r) %in% names(s$object[[]])) stop("That clustering level is not kept; recluster first.")
  as.character(s$object[[cl_col(r)]][,1])} else switch(source,cluster={need(s,"clustered");as.character(s$object$seurat_clusters)},
  identity={need(s,"clustered");cmp_identity(s)},{if(!source %in% names(s$object[[]])) stop("Grouping source column not found.");as.character(s$object[[source]][,1])})

cmp_group_vector <- function(s,group_by) {
  if(startsWith(group_by,"custom:")) {
    g <- s$condition$groupings[[sub("^custom:","",group_by)]]; if(is.null(g)) stop("Unknown grouping; define it under Cell groupings first.")
    if(identical(g$source,"subset")) return(ifelse(colnames(s$object) %in% g$cells,g$label,g$other))
    v <- cmp_source_values(s,g$source); out <- unname(g$map[v]); out[is.na(out)] <- g$other; return(out)
  }
  cmp_source_values(s,group_by)
}

# mapping text: one group per line, "Name: level, level" (levels of the source).
cmp_parse_mapping <- function(text) {
  lines <- trimws(strsplit(text,"\n|;",perl=TRUE)[[1]]); lines <- lines[nzchar(lines)]
  if(!length(lines)) stop("Write one group per line, e.g. 'Tpex: 0, 1'.")
  map <- character()
  for(l in lines) {
    if(!grepl(":",l,fixed=TRUE)) stop(paste0("Each line needs 'Group name: level, level' (missing ':' in '",substr(l,1,40),"')."))
    nm <- trimws(sub(":.*$","",l)); lv <- trimws(strsplit(sub("^[^:]*:","",l),",",fixed=TRUE)[[1]]); lv <- lv[nzchar(lv)]
    if(!nzchar(nm) || !length(lv)) stop("Each line needs a group name and at least one level.")
    dup <- intersect(lv,names(map)); if(length(dup)) stop(paste0("Level assigned to two groups: ",dup[1],"."))
    map <- c(map,setNames(rep(nm,length(lv)),lv))
  }
  map
}
cmp_define_grouping <- function(s,name,source,mapping,other="Other") {
  need(s,"loaded")
  name <- trimws(name)
  if(!grepl("^[A-Za-z][A-Za-z0-9 _.-]{0,39}$",name)) stop("Choose a grouping name of 1-40 letters, digits, spaces, '_', '.' or '-', starting with a letter.")
  if(!source %in% c("cluster","identity",cmp_meta_fields(s)) && !startsWith(source,"level:")) stop("Choose the grouping source: cluster, identity or a categorical metadata column.")
  map <- if(is.character(mapping) && length(mapping)==1) cmp_parse_mapping(mapping) else mapping
  vals <- unique(cmp_source_values(s,source)); unknown <- setdiff(names(map),vals)
  if(length(unknown)) stop(paste0("No such level in '",source,"': ",paste(head(unknown,3),collapse=", "),". Levels are: ",paste(head(sort(vals),12),collapse=", ")))
  s$condition$groupings[[name]] <- list(source=source,map=map,other=if(nzchar(trimws(other))) trimws(other) else "Other",
    unmapped=length(setdiff(vals,names(map))))
  s$condition$composition <- NULL
  s
}

# ---- differential expression within each group ----
# Both methods loop over the groups: each group's cells are subset, then test vs reference is compared inside it.
cmp_pseudobulk_edger <- function(counts,rep,cond,ref,test) {
  f <- factor(rep); X <- Matrix::sparse.model.matrix(~0+f); colnames(X) <- levels(f)
  pb <- as.matrix(counts %*% X)
  rc <- tapply(cond,rep,function(z) z[1])[colnames(pb)]
  grp <- factor(rc,levels=c(ref,test))
  y <- edgeR::DGEList(pb,group=grp); keep <- edgeR::filterByExpr(y,group=grp)
  if(sum(keep)<10) stop("Too few expressed genes for pseudobulk testing.")
  y <- edgeR::calcNormFactors(y[keep,,keep.lib.sizes=FALSE])
  des <- stats::model.matrix(~grp); y <- edgeR::estimateDisp(y,des)
  fit <- edgeR::glmQLFit(y,des,robust=TRUE); qt <- edgeR::glmQLFTest(fit,coef=2)
  tt <- edgeR::topTags(qt,n=Inf,sort.by="none")$table
  data.frame(gene=rownames(tt),log2FC=tt$logFC,logCPM=tt$logCPM,p_value=tt$PValue,fdr=tt$FDR,stringsAsFactors=FALSE)
}
cmp_wilcox <- function(s,cells,cond,ref,test) {
  a <- expr_assay(s); q <- subset(s$object,cells=cells); Seurat::DefaultAssay(q) <- a
  q$cmp_cond <- cond; Seurat::Idents(q) <- "cmp_cond"
  x <- Seurat::FindMarkers(q,ident.1=test,ident.2=ref,assay=a,recorrect_umi=FALSE,logfc.threshold=0,min.pct=0.05,verbose=FALSE)
  data.frame(gene=rownames(x),log2FC=x$avg_log2FC,logCPM=NA_real_,p_value=x$p_val,fdr=x$p_val_adj,stringsAsFactors=FALSE)
}

cmp_de <- function(s,group_by="cluster",method="pseudobulk",min_cells=10,fdr=0.05,min_log2fc=0.5) {
  need(s,"clustered"); d <- cmp_need_design(s)
  if(!method %in% c("pseudobulk","wilcox")) stop("Choose method pseudobulk (replicate-aware) or wilcox (cell-level, exploratory).")
  chk <- cmp_design_check(s)
  if(method=="pseudobulk" && !isTRUE(chk$pseudobulk_possible)) stop("Pseudobulk needs a replicate column with at least 2 replicates per group, each replicate in one group. Choose wilcox, or set the replicate column in the design.")
  if(method=="pseudobulk" && !requireNamespace("edgeR",quietly=TRUE)) stop("Pseudobulk testing requires the edgeR package installed (BiocManager::install('edgeR')).")
  g <- cmp_group_vector(s,group_by); m <- s$object[[]]; cond <- as.character(m[[d$condition_field]])
  rep <- if(identical(d$replicate_field,"none")) rep(NA_character_,length(cond)) else as.character(m[[d$replicate_field]])
  counts <- get_counts(s); data <- SeuratObject::LayerData(s$object,assay="RNA",layer="data")
  groups <- sort(unique(g)); tabs <- list(); summ <- list()
  for(k in groups) {
    j <- which(g==k & cond %in% c(d$reference,d$test)); cj <- cond[j]
    n_ref <- sum(cj==d$reference); n_test <- sum(cj==d$test); note <- ""; res <- NULL
    reps_ok <- if(method=="pseudobulk") {rc<-table(rep[j]); good<-names(rc)[rc>=min_cells]
      rr<-tapply(cj,rep[j],function(z) z[1])[good]; c(sum(rr==d$reference),sum(rr==d$test))} else c(NA,NA)
    if(n_ref<min_cells || n_test<min_cells) note <- paste0("skipped: fewer than ",min_cells," cells in a group")
    else if(method=="pseudobulk" && any(reps_ok<2)) note <- paste0("skipped: fewer than 2 replicates with >= ",min_cells," cells in a group")
    else {
      res <- tryCatch(if(method=="pseudobulk") {jj<-j[rep[j] %in% good]; cmp_pseudobulk_edger(counts[,jj,drop=FALSE],rep[jj],cj[match(jj,j)],d$reference,d$test)}
        else cmp_wilcox(s,colnames(s$object)[j],cj,d$reference,d$test),error=function(e) {note<<-paste("failed:",conditionMessage(e));NULL})
    }
    if(!is.null(res)) {
      jr <- j[cj==d$reference]; jt <- j[cj==d$test]; gi <- match(res$gene,rownames(counts))
      res$pct_reference <- round(100*Matrix::rowMeans(counts[gi,jr,drop=FALSE]>0),1); res$pct_test <- round(100*Matrix::rowMeans(counts[gi,jt,drop=FALSE]>0),1)
      res$mean_log_reference <- round(Matrix::rowMeans(data[gi,jr,drop=FALSE]),3); res$mean_log_test <- round(Matrix::rowMeans(data[gi,jt,drop=FALSE]),3)
      res <- res[order(res$p_value),,drop=FALSE]; res <- cbind(group=k,identity=unname(cmp_group_identity(s,group_by,k)),comparison=paste(d$test,"vs",d$reference),res)
      rownames(res) <- NULL; tabs[[k]] <- res
    }
    sig <- if(!is.null(res)) res$fdr<fdr & abs(res$log2FC)>=min_log2fc else logical()
    summ[[k]] <- data.frame(group=k,identity=unname(cmp_group_identity(s,group_by,k)),comparison=paste(d$test,"vs",d$reference),cells_reference=n_ref,cells_test=n_test,replicates_reference=reps_ok[1],replicates_test=reps_ok[2],
      genes_tested=if(is.null(res)) 0L else nrow(res),up_in_test=sum(sig & res$log2FC>0),down_in_test=sum(sig & res$log2FC<0),
      top_up=if(is.null(res)) "" else paste(head(res$gene[sig & res$log2FC>0],5),collapse=", "),
      top_down=if(is.null(res)) "" else paste(head(res$gene[sig & res$log2FC<0],5),collapse=", "),note=note,stringsAsFactors=FALSE)
  }
  s$condition$diffexp <- list(assay=if(method=="pseudobulk") "RNA counts (summed per replicate)" else expr_assay_label(expr_assay(s)),group_by=group_by,group_label=cmp_group_label(s,group_by),method=method,min_cells=min_cells,fdr=fdr,min_log2fc=min_log2fc,
    design=d[c("condition_field","reference","test","replicate_field")],summary=do.call(rbind,summ),tables=tabs,
    time=format(Sys.time(),tz="UTC",usetz=TRUE),
    caveat=if(method=="wilcox") "Per-cluster FindMarkers (each cluster subset, test vs reference, Wilcoxon). It treats cells as independent, so p-values are inflated by pseudoreplication; confirm with pseudobulk across replicates."
      else "Pseudobulk edgeR quasi-likelihood: counts summed per replicate within each group; replicates are the units of testing.")
  s
}
cmp_group_label <- function(s,group_by) {ch<-cmp_group_choices(s); n<-names(ch)[match(group_by,ch)]; if(length(n)&&!is.na(n)) n else group_by}

# ---- composition ----
cmp_composition <- function(s,group_by="cluster",bars_by="replicate") {
  need(s,"clustered"); d <- cmp_need_design(s); m <- s$object[[]]
  g <- cmp_group_vector(s,group_by); cond <- as.character(m[[d$condition_field]])
  rep <- if(identical(d$replicate_field,"none")) NULL else as.character(m[[d$replicate_field]])
  if(identical(bars_by,"replicate") && is.null(rep)) bars_by <- "condition"
  bar <- switch(bars_by,replicate=rep,condition=cond,{if(!bars_by %in% names(m)) stop("Bar column not found.");as.character(m[[bars_by]])})
  keep <- !is.na(bar) & !is.na(g)
  tb <- as.data.frame(table(bar=bar[keep],group=g[keep]),stringsAsFactors=FALSE); names(tb)[3] <- "cells"
  tot <- tapply(tb$cells,tb$bar,sum); tb$proportion <- round(as.numeric(tb$cells/as.numeric(tot[tb$bar])),5); tb$cells <- as.integer(tb$cells)
  bc <- tapply(cond[keep],bar[keep],function(z) {u<-unique(z); if(length(u)==1) u else "mixed"}); tb$condition <- unname(bc[tb$bar])
  idn <- cmp_group_identity(s,group_by,unique(tb$group)); tb$identity <- unname(idn[tb$group]); tb <- tb[,c("bar","condition","group","identity","cells","proportion")]
  stats <- NULL
  if(!is.null(rep)) {
    k <- cond %in% c(d$reference,d$test) & !is.na(rep)
    pr <- as.data.frame.matrix(table(rep[k],g[k])); pr <- pr/rowSums(pr)
    rc <- tapply(cond[k],rep[k],function(z) z[1])[rownames(pr)]
    nref <- sum(rc==d$reference); ntest <- sum(rc==d$test)
    stats <- do.call(rbind,lapply(colnames(pr),function(cl) {p<-pr[[cl]]; a<-p[rc==d$reference]; b<-p[rc==d$test]
      pv <- if(nref>=2 && ntest>=2) tryCatch(stats::t.test(asin(sqrt(b)),asin(sqrt(a)))$p.value,error=function(e) NA_real_) else NA_real_
      data.frame(group=cl,mean_prop_reference=round(mean(a),4),mean_prop_test=round(mean(b),4),
        log2_ratio=round(log2((mean(b)+1e-3)/(mean(a)+1e-3)),3),p_value=pv,stringsAsFactors=FALSE)}))
    stats$fdr <- stats::p.adjust(stats$p_value,"BH"); stats <- stats[order(stats$p_value,na.last=TRUE),]
    stats <- data.frame(group=stats$group,identity=unname(cmp_group_identity(s,group_by,stats$group)),stats[,-1,drop=FALSE],stringsAsFactors=FALSE,check.names=FALSE)
  }
  s$condition$composition <- list(group_by=group_by,group_label=cmp_group_label(s,group_by),bars_by=bars_by,table=tb,stats=stats,
    reference=d$reference,test=d$test,condition_field=d$condition_field,
    caveat=if(is.null(stats)) "No replicate column: proportions are descriptive only." else if(any(is.na(stats$p_value))) "Fewer than 2 replicates in a group: no test; proportions are descriptive." else
      "Test: t-test on arcsine-square-root proportions per replicate (as in propeller), BH-adjusted; few replicates give low power.")
  s
}

cmp_palette <- function(n) {
  base <- c("#1F77B4","#FF7F0E","#2CA02C","#D62728","#9467BD","#8C564B","#E377C2","#7F7F7F","#BCBD22","#17BECF",
            "#AEC7E8","#FFBB78","#98DF8A","#FF9896","#C5B0D5","#C49C94","#F7B6D2","#C7C7C7","#DBDB8D","#9EDAE5")
  if(n<=length(base)) base[seq_len(n)] else grDevices::hcl.colors(n,"Dark 3")
}
cmp_composition_plot <- function(s,layout=c("bars","groups")) {
  layout <- match.arg(layout); z <- s$condition$composition; if(is.null(z)) return(NULL); tb <- z$table
  lev <- unique(tb$group); lev <- lev[order(suppressWarnings(as.numeric(lev)),lev)]; tb$group <- factor(tb$group,levels=lev)
  ord <- unique(tb[order(match(tb$condition,c(z$reference,z$test,sort(unique(tb$condition)))),tb$bar),"bar"]); tb$bar <- factor(tb$bar,levels=ord)
  if(layout=="bars") {
    p <- ggplot2::ggplot(tb,ggplot2::aes(x=bar,y=proportion,fill=group))+ggplot2::geom_col(width=.8,colour="white",linewidth=.2)+
      ggplot2::geom_text(ggplot2::aes(label=ifelse(proportion>=.05,paste0(round(100*proportion),"%"),"")),position=ggplot2::position_stack(vjust=.5),size=3,colour="white")+
      ggplot2::scale_fill_manual(values=cmp_palette(length(lev)))+ggplot2::scale_y_continuous(labels=function(x) paste0(100*x,"%"),expand=c(0,0))+
      ggplot2::labs(x=NULL,y="Share of cells",fill=z$group_label)
    if(identical(z$bars_by,"replicate")) p <- p+ggplot2::facet_grid(~factor(condition,levels=unique(c(z$reference,z$test,condition))),scales="free_x",space="free_x")
  } else {
    # Normalized to each condition's total cells, so a larger condition does not look enriched everywhere.
    w <- stats::aggregate(cells~group+condition,tb,sum); w <- w[w$condition %in% c(z$reference,z$test),]
    w$frac <- w$cells/as.numeric(tapply(w$cells,w$condition,sum)[w$condition]); w$share <- w$frac/as.numeric(tapply(w$frac,w$group,sum)[as.character(w$group)])
    w$condition <- factor(w$condition,levels=c(z$reference,z$test))
    p <- ggplot2::ggplot(w,ggplot2::aes(x=group,y=share,fill=condition))+ggplot2::geom_col(width=.8,colour="white",linewidth=.2)+
      ggplot2::geom_hline(yintercept=.5,linetype=2,colour="#333333")+
      ggplot2::scale_fill_manual(values=cmp_palette(length(unique(w$condition))))+ggplot2::scale_y_continuous(labels=function(x) paste0(100*x,"%"),expand=c(0,0))+
      ggplot2::labs(x=z$group_label,y="Condition share (normalized)",fill=z$condition_field,
        caption="Each condition's cells are first scaled to the same total; 50% = no enrichment.")
  }
  p+ggplot2::theme_classic(base_size=12)+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45,hjust=1),strip.background=ggplot2::element_blank(),
    strip.text=ggplot2::element_text(face="bold"))
}

cmp_group_title <- function(x,group) {id <- x$tables[[group]]$identity[1] %||% ""
  pre <- if(identical(x$group_by,"cluster")) "Cluster " else if(startsWith(x$group_by,"level:")) paste0("Res ",cl_fmt(as.numeric(sub("^level:","",x$group_by)))," cluster ") else ""
  paste0(pre,group,if(nzchar(id) && !identical(id,group)) paste0(" \u00b7 ",id) else "")}
# Short Excel sheet name: "C3 CD8 T cell" for clusters, "r1.0 C3" for other resolution levels, else the group name.
cmp_sheet_name <- function(x,group) {id <- x$tables[[group]]$identity[1] %||% ""
  if(identical(x$group_by,"cluster")) paste0("C",group,if(nzchar(id) && id!="not annotated") paste0(" ",id) else "")
  else if(startsWith(x$group_by,"level:")) paste0("r",cl_fmt(as.numeric(sub("^level:","",x$group_by)))," C",group) else group}
cmp_volcano <- function(s,group,n_label=12) {
  x <- s$condition$diffexp; t <- x$tables[[group]]; if(is.null(t)) return(NULL)
  t$sig <- ifelse(t$fdr<x$fdr & t$log2FC>=x$min_log2fc,"Up in test",ifelse(t$fdr<x$fdr & t$log2FC<= -x$min_log2fc,"Down in test","Not significant"))
  t$y <- -log10(pmax(t$p_value,1e-300)); lab <- head(t[t$sig!="Not significant",],n_label)
  p <- ggplot2::ggplot(t,ggplot2::aes(log2FC,y,colour=sig))+ggplot2::geom_point(size=1,alpha=.7)+
    ggplot2::scale_colour_manual(values=c("Up in test"="#C0392B","Down in test"="#2E86C1","Not significant"="#BBBBBB"))+
    ggplot2::geom_vline(xintercept=c(-1,1)*x$min_log2fc,linetype=2,colour="#999999")+
    ggplot2::labs(x=paste0("log2 fold change (",x$design$test," vs ",x$design$reference,")"),y="-log10 p",colour=NULL,
      title=paste0(cmp_group_title(x,group),": ",x$design$test," vs ",x$design$reference),subtitle=if(x$method=="pseudobulk") "Pseudobulk edgeR" else "Per-cluster FindMarkers, Wilcoxon (exploratory)")+
    ggplot2::theme_classic(base_size=12)
  if(nrow(lab)) p <- p+(if(requireNamespace("ggrepel",quietly=TRUE)) ggrepel::geom_text_repel(data=lab,ggplot2::aes(label=gene),size=3,show.legend=FALSE,max.overlaps=Inf)
    else ggplot2::geom_text(data=lab,ggplot2::aes(label=gene),size=3,vjust=-.6,show.legend=FALSE))
  p
}

cmp_xlsx_sheet <- function(x) {x <- gsub("\u00b7","-",x); x <- iconv(x,"UTF-8","ASCII//TRANSLIT",sub=""); x[is.na(x)] <- "group"
  x <- gsub("[][*?/\\:']","_",x); x <- trimws(gsub("\\s+"," ",x)); x[!nzchar(x)] <- "group"; substr(x,1,28)}
write_condition_xlsx <- function(s,file) {
  if(!requireNamespace("openxlsx",quietly=TRUE)) stop("The Excel export needs the openxlsx package: install.packages('openxlsx')")
  x <- s$condition$diffexp; if(is.null(x)) stop("Run the differential comparison first.")
  wb <- openxlsx::createWorkbook(); hdr <- openxlsx::createStyle(textDecoration="bold",fgFill="#E7F0F2")
  put <- function(nm,d) {openxlsx::addWorksheet(wb,nm); openxlsx::writeData(wb,nm,d,headerStyle=hdr); openxlsx::freezePane(wb,nm,firstRow=TRUE); openxlsx::setColWidths(wb,nm,1:ncol(d),"auto")}
  d <- s$condition$design
  put("Design",data.frame(item=c("Condition column","Reference group","Test group","Replicate column","Group descriptions","Grouping","Method","FDR cutoff","Min |log2FC|","Min cells","Note"),
    value=c(d$condition_field,d$reference,d$test,d$replicate_field,d$descriptions,x$group_label,x$method,x$fdr,x$min_log2fc,x$min_cells,x$caveat)))
  put("Summary",x$summary)
  if(length(x$tables)) put("All groups",do.call(rbind,x$tables))
  used <- c("Design","Summary","All groups")
  # Sheet names: ASCII only, no []*?/\: or apostrophes, <= 31 characters, unique ignoring case (as Excel requires).
  for(k in names(x$tables)) {nm <- cmp_xlsx_sheet(cmp_sheet_name(x,k)); i <- 1L
    while(tolower(nm) %in% tolower(used)) {i <- i+1L; nm <- paste0(substr(cmp_xlsx_sheet(cmp_sheet_name(x,k)),1,26),"_",i)}
    used <- c(used,nm); put(nm,x$tables[[k]])}
  if(!is.null(s$condition$composition)) {z<-s$condition$composition; put("Composition",z$table); if(!is.null(z$stats)) put("Composition test",z$stats)}
  openxlsx::saveWorkbook(wb,file,overwrite=TRUE)
}

# Aggregate summary for the agent and report (no replicate names, no per-cell data).
cmp_agent_summary <- function(s) {
  d <- s$condition$design; if(is.null(d)) return(list(design="not confirmed",suggested=cmp_suggest(s)[c("condition_field","reference","test","replicate_field")]))
  out <- list(design=list(condition_field=d$condition_field,reference=d$reference,test=d$test,replicate_field=d$replicate_field,group_descriptions=d$descriptions),
    design_check=cmp_design_check(s),groupings=lapply(s$condition$groupings,function(g) list(source=g$source,groups=unique(unname(g$map)))))
  if(!is.null(s$condition$diffexp)) {x<-s$condition$diffexp; out$differential_expression<-list(grouping=x$group_label,method=x$method,fdr=x$fdr,min_log2fc=x$min_log2fc,
    summary=x$summary[,c("group","identity","cells_reference","cells_test","up_in_test","down_in_test","top_up","top_down","note")],caveat=x$caveat)}
  if(!is.null(s$condition$composition)) {z<-s$condition$composition; out$composition<-list(grouping=z$group_label,
    by_condition={a<-stats::aggregate(cells~group+condition,z$table[z$table$condition %in% c(z$reference,z$test),],sum)
      data.frame(group=as.character(a$group),condition=as.character(a$condition),cells=as.integer(a$cells),stringsAsFactors=FALSE)},stats=z$stats,caveat=z$caveat)}
  out
}

condition_ui <- function() tabPanel("Condition comparison",value="condition",
  panel("1 · Experimental design",
    tags$p("Which groups to compare. Saving writes the condition and replicate columns into the study context (Playbook), so the design audit, the report and the agent use the same design."),
    div(class="inline-inputs",uiOutput("cmp_cond_ui"),uiOutput("cmp_ref_ui"),uiOutput("cmp_test_ui"),uiOutput("cmp_rep_ui")),
    textAreaInput("cmp_desc","Describe the groups (no identifiers)","",rows=2,placeholder="e.g. KO = Bcl11b conditional knockout OT-I; WT = littermate control OT-I"),
    action("cmp_save","Save to experimental design"),uiOutput("cmp_design_status"),
    subtitle="The replicate column names the biological unit (mouse, donor or sample). Pseudobulk testing needs at least 2 replicates per group."),
  panel("2 · Cell groupings (optional)",
    tags$p("Merge clusters, identities or metadata levels into named groups for the plots and tests below, e.g. progenitor vs terminally exhausted states."),
    div(class="inline-inputs",textInput("cmp_grp_name","Grouping name","T cell states"),uiOutput("cmp_grp_source_ui"),textInput("cmp_grp_other","Label for unlisted levels","Other")),
    textAreaInput("cmp_grp_map","One group per line: Name: level, level","",rows=4,placeholder="Tpex: 0, 1\nTtex: 3, 5\nProliferating: 4"),
    uiOutput("cmp_grp_levels"),action("cmp_grp_save","Save grouping"),DTOutput("cmp_grp_table")),
  panel("3 · Composition",
    div(class="inline-inputs",uiOutput("cmp_comp_group_ui"),
      selectInput("cmp_comp_bars","One bar per",c("Replicate (faceted by condition)"="replicate","Condition"="condition")),
      radioButtons("cmp_comp_layout","Layout",c("Each bar sums to 100%"="bars","Condition share within each group"="groups"),inline=TRUE)),
    action("cmp_comp_run","Draw composition"),fig_output("cmp_comp_plot",height=430),
    div(class="download-row",downloadButton("cmp_comp_csv","Proportions CSV")),
    tags$h4("Difference in proportion across replicates"),DTOutput("cmp_comp_stats"),textOutput("cmp_comp_caveat")),
  panel("4 · Differential genes within each group",
    div(class="inline-inputs",uiOutput("cmp_de_group_ui"),
      radioButtons("cmp_de_method","Method",c("Pseudobulk across replicates (edgeR)"="pseudobulk","Per-cluster FindMarkers, test vs reference (Wilcoxon, exploratory)"="wilcox"),inline=TRUE)),
    div(class="inline-inputs",numericInput("cmp_de_min","Min cells per group",10,3,500),numericInput("cmp_de_fdr","FDR",.05,.001,.25,step=.01),
      numericInput("cmp_de_lfc","Min |log2FC|",.5,0,5,step=.25)),
    action("cmp_de_run","Find differential genes"),textOutput("cmp_de_caveat"),DTOutput("cmp_de_summary"),
    uiOutput("cmp_de_pick_ui"),uiOutput("cmp_de_heading"),fig_output("cmp_de_volcano",height=420),DTOutput("cmp_de_table"),
    div(class="download-row",downloadButton("cmp_de_xlsx","All results (Excel)")),
    subtitle=paste("Both methods loop over the groups: each cluster's cells are subset and test is compared with reference inside it.",
      "Positive log2FC = higher in the test group; for FindMarkers, log2FC = avg_log2FC, pct_test / pct_reference = pct.1 / pct.2, p_value / fdr = p_val / p_val_adj.",
      "Every table names the cluster and its identity. The Excel file has the design, a summary, every group's full unfiltered table (one sheet per cluster, named with its identity) and the composition.")),
  panel("5 · Biological findings and lead genes",
    tags$p("Groups the test-vs-reference results of this session (differential genes above, GSEA and functional-program scores if run) into biological themes, and plots each theme's lead genes for reference and test side by side in every group. The same summary leads the analysis report and the slide deck."),
    action("cmp_bf_run","Summarize findings"),uiOutput("cmp_bf_text"),
    fig_output("cmp_bf_evidence",height=420),
    tags$h4("Lead-gene dot plot"),
    uiOutput("cmp_bf_theme_ui"),
    div(class="inline-inputs",numericInput("cmp_bf_per","Genes per theme",4,1,15),uiOutput("cmp_bf_group_ui")),
    div(class="inline-inputs",textInput("cmp_bf_extra","Add your own genes (comma-separated)","",placeholder="e.g. Bcl11b, Tcf7, Tox"),uiOutput("cmp_bf_groups_ui"),
      uiOutput("cmp_bf_missing"),
      radioButtons("cmp_bf_scale","Colour",c("Mean z-scored across panels"="z","Mean log-expression"="mean"),inline=TRUE)),
    fig_output("cmp_bf_genes",height=780),
    div(class="download-row",downloadButton("cmp_bf_csv","Lead-gene values CSV"),downloadButton("cmp_bf_table_csv","Theme table CSV")),
    DTOutput("cmp_bf_table"),
    subtitle=paste("Strong = two or more analyses agree in direction; moderate = one analysis shows it broadly (>= 4 genes or >= 2 cell types) or a source is split;",
      "suggestive otherwise; mixed = analyses disagree. Lead genes are the significant theme genes with the largest change in the theme's direction.",
      "Dot size = % of cells detecting the gene; colour = mean expression, z-scored across all panels of that gene unless 'Mean log-expression' is chosen. Text is written by fixed rules, not by the model.")))
