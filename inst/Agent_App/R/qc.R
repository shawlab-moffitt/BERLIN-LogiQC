# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# QC workbench: descriptive diagnostics, preview-only agent tools, explicit manual approval.
qc_default_config <- function() list(group_field="", preparation="unknown", data_kind="unknown",doublet_rate=0)
qc_configure <- function(s,group_field="",preparation="unknown",data_kind="unknown",doublet_rate=0) {
  need(s,"loaded")
  stopifnot(preparation %in% c("unknown","scRNA","snRNA"),data_kind %in% c("unknown","called_cells","unfiltered_droplets"))
  if(nzchar(group_field)) {
    if(!group_field %in% names(s$raw[[]])) stop("Unknown metadata column.")
    a <- s$raw[[]][[group_field]]
    if(!is.atomic(a) || length(unique(a[!is.na(a)]))>100) stop("Select a capture/library grouping with at most 100 levels.")
  }
  if(!is.numeric(doublet_rate) || length(doublet_rate)!=1 || !is.finite(doublet_rate) || doublet_rate<0 || doublet_rate>.3) stop("Provide 0 (unknown) or a confirmed doublet fraction up to 0.3.")
  if(!identical(s$qc_config$preparation,preparation)||!identical(s$qc_config$group_field,group_field)||!identical(s$qc_config$data_kind,data_kind)) s<-ann_invalidate(s,"QC preparation or capture context changed",reconfirm=TRUE)
  s$qc_config <- list(group_field=group_field,preparation=preparation,data_kind=data_kind,doublet_rate=doublet_rate)
  s$qc_diagnostics <- s$qc_preview <- s$qc_doublets <- s$qc_post <- NULL
  s$berlin$df <- NULL
  s$narrative <- s$qc_narrative <- NULL
  s
}
qc_group_info <- function(s) {
  cfg <- s$qc_config
  g <- if(nzchar(cfg$group_field)) as.character(s$raw[[]][[cfg$group_field]]) else rep("Pooled",ncol(s$raw))
  missing <- is.na(g) | !nzchar(trimws(g))
  levels <- sort(unique(g[!missing]))
  code <- if(length(levels)) paste0("G",seq_along(levels)) else character()
  out <- setNames(code,levels)
  mapped <- unname(out[g])
  mapped[missing] <- "Missing"
  if(!nzchar(cfg$group_field)) mapped[] <- "Pooled"
  map <- data.frame(group=if(nzchar(cfg$group_field)) code else "Pooled",
                   local_group=if(nzchar(cfg$group_field)) levels else "Pooled",stringsAsFactors=FALSE)
  if(any(missing)) map <- rbind(map,data.frame(group="Missing",local_group="(missing metadata)"))
  list(group=mapped,map=map,missing=sum(missing))
}
qnum <- function(x,p=.5) {
  v <- x[is.finite(x)]
  if(!length(v)) return(NA_real_)
  unname(as.numeric(quantile(v,p,na.rm=TRUE,type=7)))
}
qfmt <- function(x) ifelse(is.na(x),"unavailable",format(round(x,2),trim=TRUE,big.mark=","))
qpercent <- function(x) if(length(x)) round(100*mean(x),2) else NA_real_
qc_percent <- function(mat,genes,umis) {
  if(!length(genes)) return(rep(NA_real_,length(umis)))
  x <- as.numeric(Matrix::colSums(mat[genes,,drop=FALSE]))
  ifelse(umis>0,100*x/umis,NA_real_)
}
qc_identity_screen <- function(mat,group) {
  # Small symbol panels; support only descriptive follow-up, never sample identity assignment.
  g<-toupper(rownames(mat))
  panel<-list(XIST=c("XIST"),Y=c("DDX3Y","EIF2S3Y","KDM5D","UTY","USP9Y","UBA1Y","RPS4Y1","ZFY"),
    T=c("CD3D","CD3E","TRAC","CD2"),B=c("MS4A1","CD79A","CD79B","CD19"),
    Myeloid=c("LYZ","LST1","FCER1G","TYROBP"),Epithelial=c("EPCAM","KRT8","KRT18","KRT19"))
  ix<-lapply(panel,function(v) which(rownames(mat) %in% gene_resolve(v,rownames(mat))))
  positive<-lapply(names(ix),function(n) {
    min_detected<-if(n=="XIST") 1L else 2L
    if(length(ix[[n]])<min_detected) rep(NA,length(group)) else as.numeric(Matrix::colSums(mat[ix[[n]],,drop=FALSE]>0))>=min_detected
  })
  names(positive)<-names(ix)
  combined<-list(XIST_detected=positive$XIST,Y_two_genes=positive$Y,T_B=positive$T & positive$B,
    T_myeloid=positive$T & positive$Myeloid,B_myeloid=positive$B & positive$Myeloid,
    epithelial_immune=positive$Epithelial & (positive$T|positive$B|positive$Myeloid))
  # Require each relevant panel to be evaluable, including all immune panels for the last comparison.
  if(any(lengths(ix)[c("T","B","Myeloid","Epithelial")]<2)) combined$epithelial_immune<-rep(NA,length(group))
  for(n in c("T_B","T_myeloid","B_myeloid")) {
    pair<-switch(n,T_B=c("T","B"),T_myeloid=c("T","Myeloid"),B_myeloid=c("B","Myeloid"))
    if(any(lengths(ix)[pair]<2)) combined[[n]]<-rep(NA,length(group))
  }
  positive_umi<-Matrix::colSums(mat)>0
  rows<-do.call(rbind,lapply(sort(unique(group)),function(gr) {
    ok<-group==gr & positive_umi
    data.frame(group=gr,positive_umi_cells=sum(ok),t(vapply(combined,function(v) {
      x<-v[ok];if(!length(x)||anyNA(x)) NA_real_ else qpercent(x)
    },numeric(1))),check.names=FALSE)
  }))
  list(coverage=data.frame(panel=names(ix),matched_genes=lengths(ix)),groups=rows,
    caveat="Percent of positive-UMI columns with detection of XIST or at least two genes per relevant panel. Sex-linked expression is not donor-sex assignment; dropout, species, X/Y aneuploidy and tumor biology can alter expression. Multiple lineage markers can reflect real biology, ambient RNA or multiplets. Broad panels are not universal cell labels.")
}
qc_metrics <- function(s) {
  need(s,"loaded")
  mat <- methods::as(SeuratObject::LayerData(s$raw,assay="RNA",layer="counts"),"dgCMatrix")
  genes <- rownames(mat); g <- toupper(genes)
  umis <- as.numeric(Matrix::colSums(mat))
  detected <- as.numeric(Matrix::colSums(mat>0))
  gene_sets <- list(mt=genes[grepl("^MT-",g)],ribosomal=genes[grepl("^RP[SL][0-9]",g)],
                   hemoglobin=genes[g %in% c("HBA1","HBA2","HBA-A1","HBA-A2","HBB","HBB-BS","HBB-BT","HBB-B1","HBB-B2","HBD","HBG1","HBG2","HBE1","HBZ")],
                   stress=genes[g %in% c("FOS","FOSB","JUN","JUNB","JUND","ATF3","DUSP1","HSPA1A","HSPA1B","HSP90AA1","IER2","IER3","EGR1","DNAJB1","BTG2")])
  p <- mat@p; x <- mat@x
  # Sparse column-wise calculation without densifying the expression matrix.
  top <- vapply(seq_len(ncol(mat)),function(i) {
    if(umis[i]<=0 || p[i+1]<=p[i]) return(NA_real_)
    a <- x[seq.int(p[i]+1L,p[i+1])]
    k <- min(length(a),20L)
    if(length(a)>k) a <- sort(a,partial=length(a)-k+1L)[seq.int(length(a)-k+1L,length(a))]
    100*sum(a)/umis[i]
  },numeric(1))
  info <- qc_group_info(s)
  cells <- data.frame(cell=colnames(mat),group=info$group,umis=umis,features=detected,
    mt_pct=qc_percent(mat,gene_sets$mt,umis),ribo_pct=qc_percent(mat,gene_sets$ribosomal,umis),
    hb_pct=qc_percent(mat,gene_sets$hemoglobin,umis),stress_pct=qc_percent(mat,gene_sets$stress,umis),
    features_per_umi=ifelse(umis>0,detected/umis,NA_real_),top20_pct=top,
    row.names=colnames(mat),stringsAsFactors=FALSE)
  totals <- Matrix::rowSums(mat)
  present <- sum(totals>0)
  high <- head(order(totals,decreasing=TRUE),10)
  top_genes <- data.frame(gene=genes[high],pct_total=if(sum(totals)>0)round(100*totals[high]/sum(totals),2) else NA_real_)
  list(cells=cells,map=info$map,missing=info$missing,identity=qc_identity_screen(mat,info$group),
    coverage=data.frame(metric=names(gene_sets),matched_genes=lengths(gene_sets)),
    dataset=list(cells=ncol(mat),genes=nrow(mat),expressed_genes=present,zero_genes=nrow(mat)-present,
      zero_cells=sum(umis==0),matrix_zero_pct=round(100*(1-Matrix::nnzero(mat)/(as.double(nrow(mat))*ncol(mat))),3),
      ensembl_like_pct=round(100*mean(grepl("^ENS[A-Z]*G[0-9]",g)),2),top_genes=top_genes))
}
# Median ± k scaled MAD. Log1p depth/features for asymmetric library sizes.
# Degenerate MAD and missing gene sets are explicit unavailable cutoffs, not forced zero filters.
qc_bound <- function(x,k,direction,log=FALSE) {
  v <- x[is.finite(x)]
  if(length(v)<30) return(NA_real_)
  if(log) v <- log1p(v)
  m <- median(v); spread <- stats::mad(v,center=m,constant=1.4826)
  if(!is.finite(spread)||spread<=0) return(NA_real_)
  b <- m + if(direction=="low") -k*spread else k*spread
  if(log) b <- expm1(b)
  max(0,b)
}
qc_rules <- data.frame(metric=c("umis","features","mt_pct","umis","features","top20_pct","features_per_umi","ribo_pct","hb_pct","stress_pct"),
  direction=c("low","low","high","high","high","high","low","high","high","high"),
  flag=c("low_umi","low_features","high_mito","high_umi","high_features","high_top20","low_complexity","high_ribo","high_hb","high_stress"),
  log=c(TRUE,TRUE,FALSE,TRUE,TRUE,FALSE,FALSE,FALSE,FALSE,FALSE),stringsAsFactors=FALSE)
qc_thresholds <- function(cells,k=3,by_group=TRUE) {
  # group-specific if adequate size and variable; fallback to pooled is labeled, never hidden.
  pos <- cells$umis>0
  pooled <- vapply(seq_len(nrow(qc_rules)),function(i) qc_bound(cells[[qc_rules$metric[i]]][pos],k,qc_rules$direction[i],qc_rules$log[i]),numeric(1))
  groups <- sort(unique(cells$group))
  do.call(rbind,lapply(groups,function(gr) {
    idx <- cells$group==gr & pos
    b <- if(by_group && gr!="Missing") vapply(seq_len(nrow(qc_rules)),function(i)
      qc_bound(cells[[qc_rules$metric[i]]][idx],k,qc_rules$direction[i],qc_rules$log[i]),numeric(1)) else rep(NA_real_,nrow(qc_rules))
    src <- ifelse(is.finite(b),if(gr=="Pooled") "pooled" else "capture","pooled fallback")
    b[!is.finite(b)] <- pooled[!is.finite(b)]
    src[!is.finite(b)] <- "unavailable"
    if(!by_group) src[is.finite(b)] <- "pooled"
    data.frame(group=gr,flag=qc_rules$flag,metric=qc_rules$metric,direction=qc_rules$direction,
       cutoff=b,source=src,n_positive=sum(idx),stringsAsFactors=FALSE)
  }))
}
qc_flags <- function(cells,thresholds) {
  out <- matrix(FALSE,nrow=nrow(cells),ncol=nrow(qc_rules),dimnames=list(cells$cell,qc_rules$flag))
  for(i in seq_len(nrow(thresholds))) {
    t <- thresholds[i,]; if(!is.finite(t$cutoff)) next
    idx <- which(cells$group==t$group & is.finite(cells[[t$metric]]) & cells$umis>0)
    out[idx,t$flag] <- if(t$direction=="low") cells[[t$metric]][idx]<t$cutoff else cells[[t$metric]][idx]>t$cutoff
  }
  out
}
qc_distributions <- function(cells) {
  metrics <- c("umis","features","mt_pct","ribo_pct","hb_pct","stress_pct","features_per_umi","top20_pct")
  do.call(rbind,lapply(c("All",sort(unique(cells$group))),function(gr) {
    m <- if(gr=="All") cells else cells[cells$group==gr,,drop=FALSE]
    do.call(rbind,lapply(metrics,function(metric) {
      x <- m[[metric]]
      data.frame(group=gr,metric=metric,n_available=sum(is.finite(x)),median=round(qnum(x),4),
        p05=round(qnum(x,.05),4),p25=round(qnum(x,.25),4),p75=round(qnum(x,.75),4),p95=round(qnum(x,.95),4))
    }))
  }))
}
qc_group_summary <- function(cells,flags,pooled_flags=flags) {
  do.call(rbind,lapply(sort(unique(cells$group)),function(gr) {
    i <- cells$group==gr; m<-cells[i,,drop=FALSE]; f<-flags[i,,drop=FALSE]
    data.frame(group=gr,cells=nrow(m),zero_umi=sum(m$umis==0),
      median_umi=round(qnum(m$umis),1),median_features=round(qnum(m$features),1),median_mt=round(qnum(m$mt_pct),2),
      low_depth_pct=qpercent(f[,"low_umi"]|f[,"low_features"]),
      pooled_low_depth_pct=qpercent(pooled_flags[i,"low_umi"]|pooled_flags[i,"low_features"]),
      high_mito_pct=if(all(is.na(m$mt_pct))) NA_real_ else qpercent(f[,"high_mito"]),
      high_complexity_pct=qpercent(f[,"high_umi"]|f[,"high_features"]),
      low_complexity_pct=qpercent(f[,"high_top20"]|f[,"low_complexity"]),
      high_stress_pct=if(all(is.na(m$stress_pct))) NA_real_ else qpercent(f[,"high_stress"]))
  }))
}
qc_findings <- function(q,config,thresholds,flags,groups) {
  cells <- q$cells
  rows <- list()
  add <- function(level,issue,evidence,action) rows[[length(rows)+1L]] <<- data.frame(level,issue,evidence,action,stringsAsFactors=FALSE)
  if(config$data_kind=="unfiltered_droplets")
    add("STOP","Unfiltered droplet matrix","User marked input as unfiltered.","Run cell calling on raw droplets (e.g. EmptyDrops or an appropriate platform pipeline). Do not apply ordinary called-cell QC.")
  else if(config$data_kind=="unknown")
    add("REVIEW","Cell-calling status unknown","No confirmation that columns are called cells.","Confirm input is a called-cell count matrix; seek raw droplet and cell-calling metrics if available.")
  if(config$preparation=="unknown") add("REVIEW","Preparation unknown","scRNA vs snRNA not specified.","Confirm preparation; avoid imposing mitochondrial cutoffs until biology and protocol are known.")
  if(config$preparation=="snRNA") add("REVIEW","Nuclei preparation","Nuclear RNA often has a different mitochondrial and intronic profile.","Inspect mitochondrial counts in protocol context; retain low-RNA nuclei as appropriate. Intronic fraction cannot be derived from this matrix.")
  if(!nzchar(config$group_field)) add("REVIEW","Pooled QC only","No capture/library grouping selected.","Attach capture metadata and compare library-level distributions; do not infer biological replicates from cells.")
  if(q$missing>0) add("REVIEW","Missing group metadata",paste(q$missing,"columns lack a capture label."),"Resolve missing labels; pooled thresholds are used as a fallback.")
  if(q$dataset$zero_cells>0) add("HIGH","Zero-UMI columns",paste(q$dataset$zero_cells,"columns have no counts."),"Exclude zero-count columns; confirm matrix export and cell calling.")
  if(q$dataset$expressed_genes<20) add("HIGH","Very low gene coverage",paste(q$dataset$expressed_genes,"genes have any counts."),"Check assay, feature type, alignment and quantification input.")
  if(q$coverage$matched_genes[q$coverage$metric=="mt"]==0) add("HIGH","Mitochondrial metric unavailable","No MT-/mt- gene symbols matched.","Map identifiers to correct organism/build; absence of matched genes is not 0% mitochondrial RNA.")
  if(q$dataset$ensembl_like_pct>50) add("REVIEW","Identifier mapping needed",paste(q$dataset$ensembl_like_pct,"% of features look like Ensembl gene IDs."),"Supply mapped gene symbols or an annotation-aware preprocessing step for mitochondrial and marker panels.")
  if(any(thresholds$source=="unavailable")) add("REVIEW","Unavailable adaptive thresholds",paste(sum(thresholds$source=="unavailable"),"group-metric cutoffs have missing or degenerate distributions."),"Review the quantile table; do not treat unavailable flags as negative evidence.")
  if(nrow(groups)>1) {
    min_n <- min(groups$cells); max_n <- max(groups$cells)
    if(min_n<30) add("REVIEW","Small capture group",paste("Smallest group:",min_n,"columns."),"Capture-specific robust cutoffs may be unstable; use pooled fallback and scrutinize sample loss.")
    if(max_n/min_n>=4) add("REVIEW","Capture size imbalance",paste("Largest/smallest group ratio:",round(max_n/min_n,1)),"Check loading, cell recovery, viability and whether expected capture sizes differ.")
    depth <- groups$median_umi[groups$median_umi>0]
    if(any(groups$pooled_low_depth_pct-groups$low_depth_pct>=20)) add("HIGH","Capture-adaptive thresholds may mask globally low depth",paste(sum(groups$pooled_low_depth_pct-groups$low_depth_pct>=20),"groups have ≥20 percentage point excess pooled low-depth flags."),"Compare pooled and capture-adaptive results, expected cell type/RNA content, sequencing depth, viability, and sample processing. Avoid indiscriminate removal of an entire capture.")
    if(length(depth)>1 && max(depth)/min(depth)>=2) add("HIGH","Capture depth disparity",paste("Largest/smallest positive median UMI:",round(max(depth)/min(depth),2)),"Check sequencing depth, chemistry, sample quality and tissue composition; compare per-capture cutoffs and downstream PCs.")
  }
  flagspec <- list(
    list(c("low_umi","low_features"),"Low-depth candidates","Potential debris, low-RNA types, damaged cells or shallow sequencing. Review both count and gene distributions; confirm cell calling."),
    list("high_mito","Mitochondrial outliers","Potential damage or tissue-specific biology. Compare depth, preparation, capture and cell identity before excluding."),
    list(c("high_umi","high_features"),"High-complexity candidates","Potential multiplets or large/high-RNA cells. Use scDblFinder with capture information and expected rate; do not remove on complexity alone."),
    list(c("high_top20","low_complexity"),"Low-complexity / dominant-transcript candidates","Check dominant genes and depth; complexity is depth- and cell-type-dependent."),
    list("high_stress","Stress / immediate-early signature","Check dissociation, handling, stimulation and authentic stress biology. This small gene panel is a proxy, not a viability assay."),
    list("high_hb","Hemoglobin enrichment","Possible erythroid cells or extracellular RNA. Check cell identity and raw droplet profiles; do not assume contamination."),
    list("high_ribo","Ribosomal enrichment","Possible composition, translation or technical differences. Contextual review only."))
  for(item in flagspec) {
    cols <- item[[1]]; n <- sum(rowSums(flags[,cols,drop=FALSE])>0)
    if(n>0) add("REVIEW",item[[2]],paste(n,"columns flagged (",round(100*n/nrow(cells),2),"%).",sep=" "),item[[3]])
  }
  if(any(is.finite(q$identity$groups$Y_two_genes)) || any(is.finite(q$identity$groups$XIST_detected)))
    add("INFO","Sex-linked expression consistency","XIST and/or Y-linked marker detection summarized per capture.","Compare with expected sample and tumor design only if independently known. Do not infer donor sex or swaps from RNA alone.")
  mix<-q$identity$groups[,c("T_B","T_myeloid","B_myeloid","epithelial_immune"),drop=FALSE]
  if(any(as.matrix(mix)>=5,na.rm=TRUE)) add("REVIEW","Mixed lineage-marker detection","At least one capture has ≥5% of positive-UMI columns with one of the exploratory overlapping panels.","Inspect markers, cluster UMAP, sample biology and actual multiplet scores. Mixed expression alone does not establish doublets or contamination.")
  add("INFO","Ambient RNA not estimated","Only the loaded count matrix and aggregate gene profiles were inspected.","Obtain raw and called droplet matrices per capture for SoupX or appropriate decontamination method. Enrichment alone does not diagnose ambient RNA.")
  add("INFO","Upstream sequencing metrics unavailable","UMI matrix cannot establish read quality, mapping rate, library saturation, intronic read fraction or valid barcode rate.","Review Cell Ranger / platform summary, FASTQ QC and sample processing history.")
  do.call(rbind,rows)
}
qc_sensitivity <- function(cells,k_values=c(2.5,3,4),use_mt=FALSE) {
  do.call(rbind,lapply(k_values,function(k) do.call(rbind,lapply(c(FALSE,TRUE),function(by_group) {
    f <- qc_flags(cells,qc_thresholds(cells,k,by_group))
    keep <- cells$umis>0 & !f[,"low_umi"] & !f[,"low_features"]
    if(use_mt) keep <- keep & !f[,"high_mito"]
    data.frame(method=if(by_group) "capture-adaptive" else "pooled-adaptive",mad=k,cells=nrow(cells),retained=sum(keep),
      retained_pct=qpercent(keep),mt_filter=use_mt)
  }))))
}
qc_diagnose <- function(s,mad_k=3) {
  need(s,"loaded")
  q <- qc_metrics(s); t <- qc_thresholds(q$cells,mad_k,TRUE); f <- qc_flags(q$cells,t)
  gr <- qc_group_summary(q$cells,f,qc_flags(q$cells,qc_thresholds(q$cells,mad_k,FALSE)))
  s$qc_diagnostics <- c(q,list(mad_k=mad_k,thresholds=t,flags=f,groups=gr,distributions=qc_distributions(q$cells),
    findings=qc_findings(q,s$qc_config,t,f,gr),
    sensitivity=qc_sensitivity(q$cells,use_mt=identical(s$qc_config$preparation,"scRNA")),
    flag_counts=data.frame(flag=colnames(f),count=colSums(f),percent_original_columns=round(100*colMeans(f),2),
      evaluable_columns=vapply(colnames(f),function(flag) {
        tt<-t[t$flag==flag & is.finite(t$cutoff),,drop=FALSE]
        if(!nrow(tt)) return(0L)
        sum(q$cells$umis>0 & q$cells$group %in% tt$group & is.finite(q$cells[[tt$metric[1]]]))
      },integer(1)))))
  # Cell-cycle estimation (S, G2M, phase, proliferation, CC.Difference) on log-normalized counts; scores go into the data's metadata.
  cc <- tryCatch(qc_cell_cycle(s),error=function(e) list(error=conditionMessage(e)))
  if(is.null(cc$error)) {s$qc_diagnostics$cell_cycle <- cc[setdiff(names(cc),"cells")]; s$qc_diagnostics$cell_cycle$cells <- cc$cells[,c("S.Score","G2M.Score","Phase","Proliferation.Score","CC.Difference","group")]
    for(k in c("S.Score","G2M.Score","Phase","Proliferation.Score","CC.Difference")) s$raw[[k]] <- cc$cells[[k]]
    s$qc_diagnostics$findings <- rbind(s$qc_diagnostics$findings,cc_findings(cc))}
  else s$qc_diagnostics$findings <- rbind(s$qc_diagnostics$findings,data.frame(level="INFO",issue="Cell cycle not scored",evidence=cc$error,action="Cell-cycle scores can still be computed at normalization if measured genes allow.",stringsAsFactors=FALSE))
  s$qc_preview <- NULL
  s$narrative <- s$qc_narrative <- NULL
  s
}
qc_preview <- function(s,mode="global",min_features=200,max_features=6000,min_umis=0,max_umis=1e8,max_mt=20,
                       mad_k=3,use_mt=0,by_group=1,remove_doublets=0) {
  need(s,"loaded")
  if(is.null(s$qc_diagnostics)) stop("Run QC diagnostics first.")
  if(s$qc_config$data_kind=="unfiltered_droplets") stop("Perform cell calling before called-cell filtering.")
  d <- s$qc_diagnostics; m <- d$cells
  if(mode=="global") {
    if(max_features<min_features || max_umis<min_umis) stop("Invalid min/max thresholds.")
    f <- cbind(zero_umi=m$umis<=0,low_features=m$features<min_features,high_features=m$features>max_features,
       low_umi=m$umis<min_umis,high_umi=m$umis>max_umis,
       high_mito=if(use_mt==1) !is.na(m$mt_pct)&m$mt_pct>max_mt else FALSE)
    cutoffs <- data.frame(metric=c("features","features","umis","umis","mt_pct"),direction=c("min","max","min","max","max"),
      cutoff=c(min_features,max_features,min_umis,max_umis,if(use_mt==1) max_mt else NA_real_))
  } else if(mode=="adaptive") {
    t <- qc_thresholds(m,mad_k,by_group==1)
    all_f <- qc_flags(m,t)
    cols<-c("low_umi","low_features",if(use_mt==1) "high_mito")
    f<-cbind(zero_umi=m$umis<=0,all_f[,cols,drop=FALSE]); cutoffs<-t[t$flag %in% cols,,drop=FALSE]
  } else stop("Unknown preview mode.")
  info <- character()
  if(mode=="adaptive") {
    # A metric whose median/MAD bound is degenerate (e.g. most cells at 0% MT) is not filtered; say so explicitly.
    miss<-cutoffs[!is.finite(cutoffs$cutoff),,drop=FALSE]
    label<-c(low_umi="low-UMI",low_features="low-gene",high_mito="mitochondrial")
    for(fl in unique(miss$flag)) info<-c(info,paste0("No adaptive ",label[[fl]]," cutoff could be computed for ",
      paste(unique(miss$group[miss$flag==fl]),collapse=", "),
      " (too few cells or zero spread, e.g. most values identical); no cells are excluded by that metric there.",
      if(fl=="high_mito") " Use a global mitochondrial cutoff if mitochondrial filtering is needed." else ""))
  }
  if(use_mt==1 && all(is.na(m$mt_pct))) info<-c(info,"Mitochondrial filtering unavailable: no usable mitochondrial values. No cells excluded by that metric.")
  if(use_mt==1 && s$qc_config$preparation!="scRNA") info<-c(info,"Mitochondrial exclusion was requested without whole-cell preparation confirmation; review carefully.")
  if(remove_doublets==1) {
    if(is.null(s$qc_doublets)) stop("Run optional doublet scoring first.")
    db <- s$qc_doublets$calls[match(m$cell,s$qc_doublets$calls$cell),]
    f <- cbind(f,predicted_doublet=!is.na(db$class)&db$class=="doublet")
    info<-c(info,paste("Doublet scores unavailable for",sum(is.na(db$class)),"columns; these are not removed by the doublet classifier."))
  }
  if(s$qc_config$data_kind=="unknown") info<-c(info,"Cell-calling status is unknown; confirm the loaded data contain called cells before approval.")
  keep <- rowSums(f)==0
  group <- do.call(rbind,lapply(sort(unique(m$group)),function(g) {
    i <- m$group==g
    data.frame(group=g,before=sum(i),retained=sum(keep&i),removed=sum(!keep&i),
      retained_pct=round(100*sum(keep&i)/sum(i),2))
  }))
  if(any(group$retained_pct<50)) info <- c(info,"At least one group would lose over half its columns. Review capture-specific loss and alternative thresholds.")
  if(any(group$retained==0)) info <- c(info,"At least one group would be entirely removed; confirmation is required.")
  if(sum(keep)<30) info <- c(info,"Fewer than 30 cells would remain. This plan cannot be applied.")
  summary <- list(mode=mode,before=nrow(m),retained=sum(keep),removed=sum(!keep),retained_pct=qpercent(keep),
    use_mt=use_mt==1,remove_predicted_doublets=remove_doublets==1,cutoffs_available=if(mode=="adaptive") sum(is.finite(cutoffs$cutoff)) else sum(is.finite(cutoffs$cutoff)),
    warnings=as.list(info),groups=group,reasons=data.frame(reason=colnames(f),count=colSums(f),percent=round(100*colMeans(f),2)),
    overlap_multiple=sum(rowSums(f)>1))
  s$qc_preview <- list(id=s$revision+1L,summary=summary,keep=setNames(keep,m$cell),reasons=f,cutoffs=cutoffs)
  s$narrative <- s$qc_narrative <- NULL; s
}
qc_approve <- function(s,preview_id) {
  need(s,"loaded")
  p <- s$qc_preview
  if(is.null(p)||p$id!=preview_id) stop("Preview has changed or is missing. Review the current plan first.")
  if(s$qc_config$data_kind!="called_cells") stop("Confirm called-cell input in QC settings before applying a plan.")
  keep <- names(p$keep)[p$keep]
  if(length(keep)<30) stop("Fewer than 30 cells would remain.")
  if(exists("pb_audit",mode="function")) s<-pb_audit(s) # audit baseline before any approval changes state
  s <- clear_downstream(s)
  s$object <- subset(s$raw,cells=keep)
  s$stage <- "filtered"
  s$qc <- list(before=p$summary$before,after=p$summary$retained,removed=p$summary$removed,mode=p$summary$mode,
    preview_id=preview_id,mt_filter=p$summary$use_mt,doublet_exclusion=p$summary$remove_predicted_doublets)
  s$qc_applied <- list(summary=p$summary,cutoffs=p$cutoffs,config=s$qc_config,group_map=s$qc_diagnostics$map,keep=p$keep)
  if(exists("pb_save_qc_version",mode="function")) s<-pb_save_qc_version(s,s$qc_applied)
  s$qc_preview <- NULL
  s
}
qc_score_doublets <- function(s,expected_rate) {
  need(s,"loaded")
  if(s$qc_config$data_kind!="called_cells") stop("Confirm called-cell input before running scDblFinder.")
  if(s$qc_config$doublet_rate<=0 || abs(s$qc_config$doublet_rate-expected_rate)>1e-8) stop("Confirm the expected doublet fraction in the QC settings; the tool cannot choose it.")
  if(is.null(s$qc_diagnostics)) stop("Run QC diagnostics first.")
  pkgs<-c("SingleCellExperiment","scDblFinder","BiocParallel")
  if(!all(vapply(pkgs,requireNamespace,logical(1),quietly=TRUE))) stop("Install optional scDblFinder and dependencies using install_qc_optional.R.")
  # Use a prior preview or approved QC as an eligibility gate, or positive counts alone.
  m<-s$qc_diagnostics$cells; eligible<-m$umis>0
  if(!is.null(s$qc_preview)) eligible<-eligible & unname(s$qc_preview$keep[m$cell])
  else if(!is.null(s$qc_applied)) eligible<-eligible & unname(s$qc_applied$keep[m$cell])
  if(sum(eligible)<100 || any(table(m$group[eligible])<100)) stop("Fewer than 100 eligible cells in a capture group. Review grouping and eligibility.")
  if(any(m$group[eligible]=="Missing")) stop("Resolve missing capture metadata before group-specific doublet calling.")
  mat<-SeuratObject::LayerData(s$raw,assay="RNA",layer="counts")[,m$cell[eligible],drop=FALSE]
  sce<-SingleCellExperiment::SingleCellExperiment(assays=list(counts=mat))
  set.seed(seed)
  args<-list(sce, dbr=expected_rate,BPPARAM=BiocParallel::SerialParam())
  if(length(unique(m$group[eligible]))>1) args$samples<-m$group[eligible]
  ans<-do.call(scDblFinder::scDblFinder,args)
  calls<-data.frame(cell=colnames(ans),score=as.numeric(ans$scDblFinder.score),class=as.character(ans$scDblFinder.class),
                    group=m$group[match(colnames(ans),m$cell)],stringsAsFactors=FALSE)
  by<-do.call(rbind,lapply(sort(unique(calls$group)),function(g) {
    a<-calls[calls$group==g,,drop=FALSE]
    data.frame(group=g,scored=nrow(a),predicted_doublets=sum(a$class=="doublet"),predicted_pct=qpercent(a$class=="doublet"))
  }))
  s$qc_doublets<-list(calls=calls,summary=list(method="scDblFinder",expected_rate=expected_rate,scored=nrow(calls),
    not_scored=nrow(m)-nrow(calls),groups=by,caveat="Model-based predictions, not ground truth. Expected rate must match capture protocol; homotypic multiplets can be missed. Unscored columns are not assumed singlets."))
  s$qc_preview<-NULL; s$narrative<-NULL; s
}
qc_cluster_review <- function(s) {
  need(s,"clustered")
  if(is.null(s$qc_diagnostics)) stop("Run raw QC diagnostics first.")
  m<-s$qc_diagnostics$cells[colnames(s$object),,drop=FALSE]
  m$cluster<-as.character(s$object$seurat_clusters)
  base_group<-prop.table(table(m$group))
  rows<-do.call(rbind,lapply(sort(unique(m$cluster)),function(k) {
    z<-m[m$cluster==k,,drop=FALSE]; n<-nrow(z)
    g<-sort(table(z$group),decreasing=TRUE)
    dominant<-names(g)[1]; frac<-as.numeric(g[1])/n
    data.frame(cluster=k,cells=n,median_umi=round(qnum(z$umis),1),median_features=round(qnum(z$features),1),
      median_mt=round(qnum(z$mt_pct),2),median_top20=round(qnum(z$top20_pct),2),
      median_stress=round(qnum(z$stress_pct),2),dominant_group=dominant,dominant_pct=round(100*frac,2),
      overall_group_pct=round(100*as.numeric(base_group[dominant]),2),n_groups=length(g),
      review_capture_dominance=length(base_group)>1 && frac>=.8 && frac-as.numeric(base_group[dominant])>=.25)
  }))
  pc<-Seurat::Embeddings(s$object,"pca")[rownames(m),,drop=FALSE]
  metrics<-c("umis","features","mt_pct","top20_pct","stress_pct","ribo_pct")
  corr<-do.call(rbind,lapply(seq_len(min(10,ncol(pc))),function(j) do.call(rbind,lapply(metrics,function(metric) {
    x<-m[[metric]]; y<-pc[,j]; ok<-is.finite(x)&is.finite(y)
    rho<-if(sum(ok)>=10 && length(unique(x[ok]))>1 && length(unique(y[ok]))>1) suppressWarnings(cor(x[ok],y[ok],method="spearman")) else NA_real_
    data.frame(pc=colnames(pc)[j],metric=metric,n=sum(ok),rho=round(rho,3),review=is.finite(rho)&&abs(rho)>=.5)
  }))))
  s$qc_post<-list(clusters=rows,correlations=corr,caveat="Capture dominance and QC-PC correlations may reflect real biology. Review sample design and markers before re-filtering or integrating.")
  s$narrative<-NULL; s
}
# API payload: bounded, no cell identifiers, original group labels or user metadata field names.
qc_agent_summary <- function(s) {
  d<-s$qc_diagnostics
  out<-list(scDblFinder_installed=all(vapply(c("SingleCellExperiment","scDblFinder","BiocParallel"),function(p) length(find.package(p,quiet=TRUE))>0,logical(1))),preparation=s$qc_config$preparation,data_kind=s$qc_config$data_kind,capture_grouping=nzchar(s$qc_config$group_field),
    approval_required=TRUE,confirmed_expected_doublet_rate=if(s$qc_config$doublet_rate>0) s$qc_config$doublet_rate else NULL,diagnostics_ready=!is.null(d))
  if(!is.null(d)) {
    out$dataset<-d$dataset; out$gene_panel_coverage<-d$coverage;out$findings<-head(d$findings,20)
    out$pooled_distributions<-d$distributions[d$distributions$group=="All",]
    out$groups<-head(d$groups[order(-d$groups$cells),],20);out$total_groups<-nrow(d$groups)
    out$identity_review<-list(coverage=d$identity$coverage,groups=head(d$identity$groups,20),caveat=d$identity$caveat)
    out$flags<-d$flag_counts;out$mad_k<-d$mad_k;out$sensitivity<-d$sensitivity
    out$thresholds<-head(d$thresholds,60)
  }
  if(!is.null(s$qc_preview)) {
    out$preview<-s$qc_preview$summary;out$preview$groups<-head(out$preview$groups,20)
    out$preview$cutoffs<-head(s$qc_preview$cutoffs,60)
    out$preview$id<-s$qc_preview$id
  }
  if(!is.null(s$qc_applied)) {
    out$applied<-s$qc_applied$summary;out$applied$groups<-head(out$applied$groups,20)
  }
  if(!is.null(s$qc_doublets)) {
    out$doublets<-s$qc_doublets$summary;out$doublets$groups<-head(out$doublets$groups,20)
  }
  if(!is.null(s$qc_post)) out$post_clustering<-list(clusters=head(s$qc_post$clusters,30),
    stronger_correlations=head(s$qc_post$correlations[order(-abs(s$qc_post$correlations$rho)),],15),
    caveat=s$qc_post$caveat)
  out
}
# Dedicated synthetic challenge: injected technical problems with known labels.
qc_demo_data <- function() {
  d<-demo_data(); set.seed(seed+1L)
  extra<-c("HBA1","HBB","RPL13","RPS18","FOS","JUN","ATF3","HSPA1A")
  extra_mat<-matrix(rpois(length(extra)*ncol(d$counts),.2),nrow=length(extra),
                    dimnames=list(extra,colnames(d$counts)))
  d$counts<-rbind(d$counts,extra_mat)
  d$meta$qc_truth<-"baseline"
  d$counts[,1:8]<-0; d$meta$qc_truth[1:8]<-"zero counts"
  d$counts[,9:28]<-matrix(rbinom(nrow(d$counts)*20,as.vector(d$counts[,9:28]),.15),nrow=nrow(d$counts))
  d$meta$qc_truth[9:28]<-"low-depth"
  d$counts[grep("^MT-",rownames(d$counts)),29:48]<-d$counts[grep("^MT-",rownames(d$counts)),29:48]+25
  d$meta$qc_truth[29:48]<-"high mitochondrial"
  d$counts[,49:68]<-d$counts[,49:68]+d$counts[,249:268]
  d$meta$qc_truth[49:68]<-"synthetic multiplets"
  d$counts[c("FOS","JUN","ATF3","HSPA1A"),69:88]<-d$counts[c("FOS","JUN","ATF3","HSPA1A"),69:88]+12
  d$meta$qc_truth[69:88]<-"stress signature"
  d$counts[c("HBA1","HBB"),89:108]<-d$counts[c("HBA1","HBB"),89:108]+25
  d$meta$qc_truth[89:108]<-"hemoglobin enrichment"
  # Deliberately different depth distributions across capture groups.
  a<-which(d$meta$sample_id=="demo_B" & d$meta$qc_truth=="baseline")
  d$counts[,a]<-matrix(rbinom(nrow(d$counts)*length(a),as.vector(d$counts[,a]),.55),nrow=nrow(d$counts))
  d
}
