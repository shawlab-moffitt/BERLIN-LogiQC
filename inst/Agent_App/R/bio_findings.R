# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Biological findings between conditions (genotype or treatment).
# Gathers every test-vs-reference result already computed in the session (pseudobulk/Wilcoxon DE per group, GSEA,
# functional-program scores per replicate, composition, CellChat) and groups the evidence into biological themes.
# Each theme gets a direction (higher or lower in the test condition), the supporting sources and a strength.
# All text is written by fixed rules from these numbers; nothing here calls a model.

bf_themes <- list(
  cytotoxic=list(label="Cytotoxic / effector molecules",
    genes=c("Gzma","Gzmb","Gzmc","Gzmd","Gzme","Gzmf","Gzmg","Gzmk","Prf1","Nkg7","Ifng","Tnf","Fasl","Ctsw","Klrg1","Cx3cr1","Zeb2","Tbx21","Prdm1","Id2","Ccl5","Ccl3","Ccl4"),
    gsea="CYTOTOX|GRANZYME|EFFECTOR|ALLOGRAFT", prog="Cytotoxic|Effector",
    validate="granzyme B / perforin / IFN-\u03b3 by intracellular flow after restimulation, or a killing assay"),
  nk_like=list(label="NK-like / innate receptor program",
    genes=c("Tyrobp","Fcer1g","Ncr1","Klrb1c","Klrb1a","Klrb1b","Klrb1","Klrk1","Klrc1","Klrc2","Klre1","Klrd1","Klra1","Klra3","Klra4","Klra7","Klra8","Klra9","Cd160","Cd244a","Cd244","Zbtb16","Il2rb","Itgam","Itgax","Ncam1","Fcgr3","Fcgr4"),
    gsea="NATURAL.KILLER|NK.CELL", prog="Innate|NK",
    validate="NK1.1 / NKp46 (Ncr1) / NKG2D surface staining by flow on the sorted T cells"),
  exhaustion=list(label="Exhaustion / inhibitory receptors",
    genes=c("Pdcd1","Havcr2","Lag3","Tigit","Ctla4","Tox","Tox2","Entpd1","Nr4a2","Batf","Eomes","Lilrb4a","Cd38","Cd101","Ptger4"),
    gsea="EXHAUST|PD1|PD.1", prog="exhaust",
    validate="PD-1 / TIM-3 / TOX / CD39 co-staining by flow"),
  stemness=list(label="Stem-like / memory (TCF1)",
    genes=c("Tcf7","Lef1","Sell","Ccr7","Il7r","Slamf6","Bach2","Id3","Klf2","S1pr1","Cxcr5","Bcl6","Satb1","Xcl1"),
    gsea="MEMORY|NAIVE|TCF7|STEM", prog="Stemness|Progenitor|Naive",
    validate="TCF1 / Ly108 (Slamf6) / CD62L by flow, or recall expansion after transfer"),
  residency=list(label="Tissue residency",
    genes=c("Itgae","Cd69","Cxcr6","Znf683","Itga1","Rgs1","Rgs2","Cd244a","P2rx7"),
    gsea="RESIDEN|TRM", prog="resident",
    validate="CD103 / CD69 / CD49a by flow; intravascular labelling to separate tissue-resident cells"),
  interferon=list(label="Interferon response",
    genes=c("Isg15","Ifit1","Ifit2","Ifit3","Ifit3b","Irf7","Stat1","Bst2","Oasl1","Oasl2","Oas1a","Mx1","Rsad2","Ly6a","Ifi27l2a","Ifitm3","Usp18","Gbp2","Irf1","Isg20","Ifi44"),
    gsea="INTERFERON", prog="Interferon",
    validate="Sca-1 (Ly6a) or ISG15 staining; check type-I IFN in the tumour"),
  proliferation=list(label="Proliferation / cell cycle",
    genes=c("Mki67","Top2a","Stmn1","Pcna","Birc5","Cdk1","Ccnb1","Ccnb2","Ccna2","Tubb5","Hmgb2","Mcm2","Mcm3","Mcm5","Mcm6","Tyms","Rrm2","Ube2c","Cenpf","Cdc20","H2az1","Tuba1b"),
    gsea="E2F|G2M|MITOTIC|MYC.TARGETS|CELL.CYCLE|DNA.REPLICATION", prog="Prolifer|cycl",
    validate="Ki-67 or EdU/BrdU incorporation by flow"),
  activation=list(label="TCR activation / early-response (NR4A, AP-1)",
    genes=c("Nr4a1","Nr4a3","Fos","Fosb","Jun","Junb","Egr1","Egr2","Egr3","Irf4","Tnfrsf4","Tnfrsf9","Tnfrsf18","Icos","Cd28","Il2ra","Myc","Nfkbid","Dusp1"),
    gsea="IL2.STAT5|TCR|T.CELL.RECEPTOR", prog="activation",
    validate="Nur77 (Nr4a1) reporter or Nur77 / CD69 / 4-1BB staining"),
  inflammation=list(label="Inflammatory signalling (NF-\u03baB / TNF)",
    genes=c("Nfkbia","Nfkbiz","Tnfaip3","Rel","Relb","Nfkb1","Nfkb2","Il1b","Ier3","Cd83","Ccl3","Ccl4","Ptgs2"),
    gsea="TNFA|INFLAMMATORY|IL6|NFKB", prog="Inflammat",
    validate="phospho-p65 or TNF / IL-1 measurement"),
  secreted=list(label="Secreted mediators (cytokines / chemokines)",
    genes=c("Spp1","Xcl1","Csf1","Csf2","Il10","Il21","Il2","Il4","Il13","Il17a","Lta","Ltb","Ccl1","Ccl9","Cxcl10","Lgals1","Lgals3","Tgfb1","Areg"),
    gsea="CYTOKINE|CHEMOKINE", prog="^$",
    validate="cytokine bead array or intracellular staining for the changed mediators"),
  antigen=list(label="Antigen presentation / MHC-II",
    genes=c("H2-Aa","H2-Ab1","H2-Eb1","Cd74","HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","HLA-DQA1","Ciita"),
    gsea="ANTIGEN.PROCESS|MHC.CLASS.II|ANTIGEN.PRESENT", prog="Antigen",
    validate="MHC-II (I-A/I-E) surface staining"),
  metabolism=list(label="Metabolism (glycolysis / OXPHOS / mTOR)",
    genes=c("Ldha","Pgk1","Eno1","Gapdh","Hk2","Slc2a1","Pkm","Tpi1","Bnip3","Cox7a2","Ndufa4","Atp5e"),
    gsea="OXIDATIVE|GLYCOLYSIS|MTORC1|FATTY|HYPOXIA|CHOLESTEROL", prog="Hypoxia|Oxidative|glycoly",
    validate="Seahorse extracellular flux (ECAR / OCR) or 2-NBDG / TMRM staining"),
  stress=list(label="Stress / heat-shock response",
    genes=c("Hspa1a","Hspa1b","Hsph1","Dnajb1","Hspa8","Hsp90aa1","Hspd1","Atf3","Ddit3"),
    gsea="UNFOLDED|HEAT|STRESS", prog="Stress",
    validate="check dissociation time/temperature; stress genes often reflect sample handling"))

bf_has_design <- function(s) {d <- s$condition$design; !is.null(d) && length(d$test) && length(d$reference) && nzchar(d$test %||% "")}
bf_ci <- function(genes,universe) {u <- toupper(universe); m <- match(toupper(genes),u); universe[m[!is.na(m)]]}
bf_group_name <- function(x,g) tryCatch(cmp_sheet_name(x,g),error=function(e) g)

# DE evidence per theme: significant genes (FDR and log2FC filters of the run) in each group.
bf_de <- function(s) {
  x <- s$condition$diffexp; if(is.null(x) || !length(x$tables)) return(NULL)
  fdr <- x$fdr %||% 0.05; lfc <- x$min_log2fc %||% 0.5
  rows <- lapply(names(x$tables),function(g) {t <- x$tables[[g]]; if(is.null(t) || !nrow(t)) return(NULL)
    t <- t[!is.na(t$fdr) & t$fdr<fdr & abs(t$log2FC)>=lfc,,drop=FALSE]; if(!nrow(t)) return(NULL)
    data.frame(group=g,group_name=bf_group_name(x,g),gene=t$gene,log2FC=t$log2FC,fdr=t$fdr,stringsAsFactors=FALSE)})
  sig <- do.call(rbind,rows); if(is.null(sig)) sig <- data.frame(group=character(),group_name=character(),gene=character(),log2FC=numeric(),fdr=numeric())
  out <- lapply(names(bf_themes),function(k) {th <- bf_themes[[k]]; h <- sig[toupper(sig$gene) %in% toupper(th$genes),,drop=FALSE]
    if(!nrow(h)) return(list(n_genes=0L,n_groups=0L,dir=0,genes=character(),groups=character(),table=h))
    up <- sum(h$log2FC>0); dn <- sum(h$log2FC<0); dir <- if(up>=2*max(dn,1) || (up>0 && dn==0)) 1 else if(dn>=2*max(up,1) || (dn>0 && up==0)) -1 else 0
    # Lead genes: strongest per gene, in the theme's direction when there is one.
    hh <- h[if(dir!=0) sign(h$log2FC)==dir else TRUE,,drop=FALSE]; hh <- hh[order(-abs(hh$log2FC)),,drop=FALSE]; hh <- hh[!duplicated(hh$gene),,drop=FALSE]
    op <- h[if(dir!=0) sign(h$log2FC)== -dir else FALSE,,drop=FALSE]; op <- op[order(-abs(op$log2FC)),,drop=FALSE]; op <- op[!duplicated(op$gene) & !op$gene %in% hh$gene,,drop=FALSE]
    list(n_genes=length(unique(h$gene)),n_groups=length(unique(h$group)),dir=dir,up=up,down=dn,mixed=dir==0 && length(unique(h$gene))>=2,
      genes=utils::head(sprintf("%s (%+.1f)",hh$gene,hh$log2FC),6),lead_all=hh$gene,against=utils::head(sprintf("%s (%+.1f)",op$gene,op$log2FC),3),lead=utils::head(hh$gene,6),groups=unique(h$group_name[order(-abs(h$log2FC))]),table=h)})
  names(out) <- names(bf_themes); list(themes=out,sig=sig,fdr=fdr,lfc=lfc,method=x$method,caveat=x$caveat)
}

# GSEA evidence: pathways matching the theme with FDR < 0.05, by cell type.
bf_gsea <- function(s,fdr=0.05) {
  g <- tryCatch(gsea_all(s),error=function(e) data.frame()); if(!nrow(g)) return(NULL)
  g <- g[!is.na(g$FDR) & g$FDR<fdr,,drop=FALSE]
  out <- lapply(bf_themes,function(th) {h <- g[grepl(th$gsea,toupper(g$pathway)),,drop=FALSE]
    if(!nrow(h)) return(list(n=0L,dir=0,cells=character(),pathways=character()))
    up <- sum(h$NES>0); dn <- sum(h$NES<0); dir <- if(up>0 && dn==0) 1 else if(dn>0 && up==0) -1 else if(up>=2*dn) 1 else if(dn>=2*up) -1 else 0
    pw <- tapply(h$NES,h$pathway,function(v) mean(v)); pw <- pw[order(-abs(pw))]
    list(n=length(unique(h$cell_type)),dir=dir,mixed=dir==0,cells=unique(h$cell_type),
      pathways=utils::head(sprintf("%s (NES %+.1f)",bf_pathway_name(names(pw)),pw),3))})
  list(themes=out,fdr=fdr,test=s$gsea$de$test,reference=s$gsea$de$reference)
}
bf_pathway_name <- function(p) {p <- sub("^(HALLMARK|KEGG|REACTOME|GOBP|GO|BIOCARTA|WP)[._]","",p); tolower(gsub("[._]+"," ",p))}

# Functional-program scores: mean per replicate within each group; a group counts when every test replicate lies
# above (or below) every reference replicate. Needs >= 2 replicates per condition.
bf_programs <- function(s) {
  d <- s$condition$design; cols <- grep("^prog_",names(s$object[[]]),value=TRUE); if(!length(cols) || !bf_has_design(s)) return(NULL)
  md <- s$object[[]]; cond <- as.character(md[[d$condition_field]]); keep <- cond %in% c(d$test,d$reference)
  rf <- d$replicate_field %||% "none"; rep <- if(!identical(rf,"none") && rf %in% names(md)) as.character(md[[rf]]) else NULL
  gb <- s$condition$diffexp$group_by %||% "cluster"; grp <- tryCatch(cmp_group_vector(s,gb),error=function(e) as.character(s$object$seurat_clusters))
  x <- s$condition$diffexp; labels <- s$programs$labels %||% stats::setNames(sub("^prog_","",cols),cols)
  res <- lapply(cols,function(cl) {v <- md[[cl]]
    per <- lapply(c("All cells",sort(unique(grp[keep]))),function(g) {ix <- keep & (g=="All cells" | grp==g)
      if(is.null(rep)) return(NULL); m <- tapply(v[ix],paste(cond[ix],rep[ix],sep="\r"),mean); n <- tapply(v[ix],paste(cond[ix],rep[ix],sep="\r"),length)
      m <- m[n>=10]; ct <- sub("\r.*$","",names(m)); a <- m[ct==d$test]; b <- m[ct==d$reference]
      if(length(a)<2 || length(b)<2) return(NULL)
      cons <- if(min(a)>max(b)) 1 else if(max(a)<min(b)) -1 else 0
      data.frame(program=cl,label=if(is.na(labels[cl])) sub("^prog_","",cl) else unname(labels[cl]),group=g,group_name=if(g=="All cells") g else bf_group_name(x %||% list(),g),
        mean_test=mean(a),mean_ref=mean(b),rel_change=(mean(a)-mean(b))/max(abs(mean(b)),1e-6),consistent=cons,n_test=length(a),n_ref=length(b),stringsAsFactors=FALSE)})
    do.call(rbind,per)})
  tab <- do.call(rbind,res); if(is.null(tab) || !nrow(tab)) return(NULL)
  out <- lapply(bf_themes,function(th) {h <- tab[grepl(th$prog,tab$program,ignore.case=TRUE) & th$prog!="^$",,drop=FALSE]
    if(!nrow(h)) return(list(dir=0,all=NULL,text=character()))
    # One call per program: overall shift across replicates, plus the groups where every replicate separates.
    per <- lapply(split(h,h$program),function(p) {al <- p[p$group=="All cells",,drop=FALSE]; gr <- p[p$group!="All cells",,drop=FALSE]
      nu <- sum(gr$consistent==1); nd <- sum(gr$consistent==-1); rel <- if(nrow(al)) al$rel_change[1] else NA_real_
      dir <- if(nrow(al) && al$consistent[1]!=0) al$consistent[1] else if(nu>nd && nu>=1 && (is.na(rel) || rel>0)) 1 else if(nd>nu && nd>=1 && (is.na(rel) || rel<0)) -1 else 0
      list(label=p$label[1],dir=dir,rel=rel,sep=nrow(al) && al$consistent[1]!=0,nu=nu,nd=nd,ng=nrow(gr))})
    dirs <- vapply(per,function(p) p$dir,0); nz <- dirs[dirs!=0]
    dir <- if(length(nz) && length(unique(nz))==1) nz[[1]] else 0
    main <- per[[order(-abs(vapply(per,function(p) if(is.na(p$rel)) 0 else p$rel,0)))[1]]]
    list(dir=dir,mixed=length(unique(nz))>1,rel=main$rel,all=h[h$group=="All cells",,drop=FALSE],
      text=paste(vapply(per,function(p) paste0(p$label," ",if(!is.na(p$rel)) sprintf("%+.0f%%",100*p$rel) else "",if(p$sep) " (all replicates separate)" else "",
        if(p$nu+p$nd) paste0(", separated in ",p$nu+p$nd,"/",p$ng," groups (",p$nu," up, ",p$nd," down)") else ""),""),collapse="; "))})
  list(themes=out,table=tab)
}

# Genes named in the design or experimental model (e.g. "Bcl11b KO"): is the transcript actually lower in the test condition?
bf_target_genes <- function(s) {
  if(!bf_has_design(s)) return(character()); ctx <- tryCatch(ann_context(s),error=function(e) list()); d <- s$condition$design
  txt <- paste(ctx$experimental_model %||% "",ctx$biological_question %||% "",s$upload_name %||% "",d$test,d$reference,s$playbook$context$question %||% "")
  tok <- unique(unlist(strsplit(txt,"[^A-Za-z0-9-]+"))); tok <- tok[nchar(tok)>=3]
  ko <- regmatches(txt,gregexpr("[A-Za-z][A-Za-z0-9-]{1,14}(?=[ _-]*(KO|cKO|knockout|knock-out|-/-|deficient|null|fl/fl|flox|OE|overexpress))",txt,perl=TRUE))[[1]]
  cand <- unique(c(tok[grepl("[0-9]",tok) & grepl("[A-Za-z]",tok)],ko))
  hits <- bf_ci(cand,rownames(s$object[["RNA"]])); unique(hits[!toupper(hits) %in% c("CD8","CD4","OT1","OT-1")])
}
bf_target_check <- function(s) {
  g <- bf_target_genes(s); if(!length(g)) return(NULL); d <- s$condition$design; md <- s$object[[]]
  cond <- as.character(md[[d$condition_field]]); rf <- d$replicate_field %||% "none"; rep <- if(!identical(rf,"none") && rf %in% names(md)) as.character(md[[rf]]) else NULL
  v <- tryCatch(as.matrix(Seurat::FetchData(s$object,vars=paste0("rna_",g),layer="data")),error=function(e) NULL)
  if(is.null(v)) v <- tryCatch({a <- SeuratObject::LayerData(s$object,assay="RNA",layer="data")[g,,drop=FALSE]; t(as.matrix(a))},error=function(e) NULL)
  if(is.null(v)) return(NULL); colnames(v) <- g
  x <- s$condition$diffexp
  rows <- lapply(g,function(gn) {e <- v[,gn]; a <- cond==d$test; b <- cond==d$reference
    pr <- if(!is.null(rep)) {pt <- tapply(e[a|b]>0,paste(cond,rep,sep="\r")[a|b],mean); ct <- sub("\r.*$","",names(pt))
      if(sum(ct==d$test)>=1 && sum(ct==d$reference)>=1) (if(max(pt[ct==d$test])<min(pt[ct==d$reference])) "lower in every test replicate" else if(min(pt[ct==d$test])>max(pt[ct==d$reference])) "higher in every test replicate" else "replicates overlap") else NA} else NA
    de <- if(!is.null(x)) {h <- do.call(rbind,lapply(names(x$tables),function(k) {t <- x$tables[[k]]; t <- t[t$gene==gn,,drop=FALSE]; if(nrow(t)) data.frame(group=bf_group_name(x,k),log2FC=t$log2FC,fdr=t$fdr) else NULL}))
      if(!is.null(h) && nrow(h)) paste0(sum(h$fdr<(x$fdr %||% 0.05) & h$log2FC<0)," of ",nrow(h)," groups significantly lower, ",sum(h$fdr<(x$fdr %||% 0.05) & h$log2FC>0)," higher (median log2FC ",sprintf("%+.2f",stats::median(h$log2FC)),")") else "not tested (too few counts)"} else NA
    data.frame(gene=gn,pct_test=round(100*mean(e[a]>0),1),pct_reference=round(100*mean(e[b]>0),1),mean_test=round(mean(e[a]),3),mean_reference=round(mean(e[b]),3),
      replicates=pr,de=de,stringsAsFactors=FALSE)})
  do.call(rbind,rows)
}

# Composition: largest proportion changes across replicates.
bf_composition <- function(s) {z <- s$condition$composition; if(is.null(z) || is.null(z$stats) || !nrow(z$stats)) return(NULL)
  st <- z$stats; st <- st[order(st$p_value),,drop=FALSE]; lab <- if("identity" %in% names(st)) ifelse(nzchar(st$identity),paste0("C",st[[1]]," ",st$identity),st[[1]]) else st[[1]]
  st$name <- lab; list(sig=st[!is.na(st$fdr) & st$fdr<0.1,,drop=FALSE],top=utils::head(st[abs(st$log2_ratio)>=0.58,,drop=FALSE],3),n=nrow(st))}

# CellChat comparison: interaction totals and pathways that differ.
bf_cellchat <- function(s) {cc <- s$cellchat; if(is.null(cc) || is.null(cc$merged) || is.null(cc$by)) return(NULL); d <- s$condition$design
  ct <- tryCatch(cc_compare_table(cc),error=function(e) NULL); fl <- tryCatch(cc_flow_table(cc),error=function(e) NULL)
  if(is.null(ct)) return(NULL); nm <- names(cc$by)
  tst <- if(bf_has_design(s) && d$test %in% nm) d$test else nm[2]; ref <- if(bf_has_design(s) && d$reference %in% nm) d$reference else nm[1]
  a <- ct[ct$condition==tst,]; b <- ct[ct$condition==ref,]
  only_t <- only_r <- up <- dn <- character()
  if(!is.null(fl) && nrow(fl)) {ft <- fl[[paste0("flow_",tst)]]; fr <- fl[[paste0("flow_",ref)]]; sg <- !is.na(fl$pvalue) & fl$pvalue<0.05
    only_t <- fl$pathway[sg & fr==0 & ft>0]; only_r <- fl$pathway[sg & ft==0 & fr>0]
    up <- fl$pathway[sg & ft>fr & fr>0]; dn <- fl$pathway[sg & ft<fr & ft>0]}
  list(test=tst,reference=ref,n_test=a$n_interactions,n_ref=b$n_interactions,str_test=a$strength,str_ref=b$strength,only_test=only_t,only_ref=only_r,up=up,down=dn)}

# ---- assemble ----
bf_strength <- function(de,gs,pg) {
  dirs <- c(de=if(!is.null(de) && de$n_genes>=2 || (!is.null(de) && de$n_genes>=1 && de$n_groups>=2)) de$dir else 0,
    gsea=if(!is.null(gs) && gs$n>=1) gs$dir else 0, programs=if(!is.null(pg)) pg$dir else 0)
  # A source that is split within itself (e.g. one program up, a related one down) caps the theme at "moderate".
  split <- c(de=isTRUE(de$mixed),gsea=isTRUE(gs$mixed),programs=isTRUE(pg$mixed))
  nz <- dirs[dirs!=0]; if(!length(nz)) return(list(dir=0,strength=if(any(split)) "mixed" else "none",dirs=dirs,split=split))
  if(length(unique(nz))>1) return(list(dir=0,strength="mixed",dirs=dirs,split=split))
  big <- (!is.null(de) && de$n_genes>=4 && de$dir!=0) || (!is.null(gs) && gs$n>=2 && gs$dir!=0)
  st <- if(length(nz)>=2) "strong" else if(big) "moderate" else "suggestive"
  if(any(split) && st=="strong") st <- "moderate"
  list(dir=unname(nz[1]),strength=st,dirs=dirs,split=split)
}
bio_findings <- function(s) {
  if(!bf_has_design(s)) return(NULL); d <- s$condition$design
  de <- bf_de(s); gs <- bf_gsea(s); pg <- bf_programs(s)
  if(is.null(de) && is.null(gs) && is.null(pg) && is.null(s$condition$composition) && is.null(s$cellchat$merged)) return(NULL)
  rows <- lapply(names(bf_themes),function(k) {th <- bf_themes[[k]]; a <- de$themes[[k]]; b <- gs$themes[[k]]; c <- pg$themes[[k]]
    st <- bf_strength(a,b,c); if(st$strength=="none") return(NULL)
    word <- function(v) if(v>0) paste("higher in",d$test) else if(v<0) paste("lower in",d$test) else "mixed"
    cells <- unique(c(if(!is.null(a)) a$groups,if(!is.null(b)) b$cells))
    data.frame(key=k,theme=th$label,direction=if(st$dir!=0) word(st$dir) else "mixed direction",dir=st$dir,strength=st$strength,
      de_genes=if(!is.null(a) && a$n_genes) paste0(a$n_genes," gene",if(a$n_genes>1) "s" else ""," in ",a$n_groups," group",if(a$n_groups>1) "s" else "",": ",paste(a$genes,collapse=", "),
        if(length(a$against)) paste0("; opposite direction: ",paste(a$against,collapse=", ")) else "") else "",
      gsea=if(!is.null(b) && b$n) paste0(b$n," cell type",if(b$n>1) "s" else "",": ",paste(b$pathways,collapse="; ")) else "",
      programs=if(!is.null(c) && length(c$text)) c$text else "",
      cell_types=paste(utils::head(cells,4),collapse="; "),validate=th$validate,
      split=paste(c(de="differential expression",gsea="GSEA",programs="program scores")[names(st$split)[st$split]],collapse=", "),
      de_dir=st$dirs[["de"]],gsea_dir=st$dirs[["gsea"]],prog_dir=st$dirs[["programs"]],
      de_n=if(!is.null(a)) a$n_genes else 0L,gsea_n=if(!is.null(b)) b$n else 0L,prog_rel=if(!is.null(c) && !is.null(c$rel)) c$rel else NA_real_,
      lead=paste(if(!is.null(a)) a$lead else character(),collapse=","),lead_all=paste(if(!is.null(a)) utils::head(a$lead_all,15) else character(),collapse=","),stringsAsFactors=FALSE)})
  tab <- do.call(rbind,rows); if(is.null(tab)) tab <- data.frame()
  if(nrow(tab)) {o <- order(match(tab$strength,c("strong","moderate","suggestive","mixed")),-tab$de_n,-tab$gsea_n); tab <- tab[o,,drop=FALSE]; rownames(tab) <- NULL}
  # Replicate count for caveats
  x <- s$condition$diffexp; nrep <- if(!is.null(x$summary) && nrow(x$summary)) c(test=max(x$summary$replicates_test,na.rm=TRUE),ref=max(x$summary$replicates_reference,na.rm=TRUE)) else NULL
  out <- list(test=d$test,reference=d$reference,field=d$condition_field,themes=tab,de=de,gsea=gs,programs=pg,target=tryCatch(bf_target_check(s),error=function(e) NULL),
    composition=bf_composition(s),cellchat=bf_cellchat(s),replicates=nrep,unassigned=if(!is.null(de)) bf_unassigned(de) else NULL)
  out$text <- bf_text(out); out
}
# Strongest DE genes that are in no theme (so nothing large is hidden by the theme lists).
bf_unassigned <- function(de,n=8) {all <- toupper(unlist(lapply(bf_themes,`[[`,"genes"))); h <- de$sig[!toupper(de$sig$gene) %in% all,,drop=FALSE]
  if(!nrow(h)) return(character()); h <- h[order(-abs(h$log2FC)),,drop=FALSE]; h <- h[!duplicated(h$gene),,drop=FALSE]
  utils::head(sprintf("%s (%+.1f)",h$gene,h$log2FC),n)}

bf_lc1 <- function(x) ifelse(grepl("^[A-Z][a-z]",x),paste0(tolower(substr(x,1,1)),substring(x,2)),x)
bf_text <- function(f) {
  T <- f$test; R <- f$reference; tb <- f$themes; out <- character()
  nr <- if(!is.null(f$replicates)) paste0(" (",f$replicates[["test"]]," vs ",f$replicates[["ref"]]," replicates)") else ""
  if(nrow(tb)) {main <- tb[tb$strength %in% c("strong","moderate"),,drop=FALSE]; if(!nrow(main)) main <- utils::head(tb,3)
    up <- main[main$dir>0,,drop=FALSE]; dn <- main[main$dir<0,,drop=FALSE]
    out <- c(out,paste0("Comparing ",T," with ",R,nr,", the clearest biological differences are",
      if(nrow(up)) paste0(" higher ",paste(bf_lc1(up$theme),collapse=", ")," in ",T) else "",
      if(nrow(up) && nrow(dn)) " and" else "",
      if(nrow(dn)) paste0(" lower ",paste(bf_lc1(dn$theme),collapse=", ")," in ",T) else "",
      if(!nrow(up) && !nrow(dn)) " not consistent in direction across evidence sources" else "","."))
    for(i in seq_len(min(nrow(main),8))) {r <- main[i,]
      ev <- c(if(nzchar(r$de_genes)) paste0("differential expression \u2014 ",r$de_genes),if(nzchar(r$gsea)) paste0("GSEA \u2014 ",r$gsea),if(nzchar(r$programs)) paste0("program scores \u2014 ",r$programs))
      out <- c(out,paste0(r$theme," (",r$direction,", ",r$strength," evidence): ",paste(ev,collapse="; "),
        if(nzchar(r$cell_types)) paste0(". Seen in ",r$cell_types) else "",
        if(nzchar(r$split)) paste0(". Note: the ",r$split," point in both directions within this theme, so part of it may be rewired rather than uniformly changed") else "",
        ". Suggested check: ",r$validate,"."))}
    mx <- tb[tb$strength=="mixed",,drop=FALSE]; if(nrow(mx)) out <- c(out,paste0("Mixed or conflicting evidence (sources disagree in direction): ",paste(mx$theme,collapse="; "),"."))
  } else out <- c(out,paste0("No biological theme differed consistently between ",T," and ",R,nr," in the analyses run so far."))
  if(length(f$unassigned)) out <- c(out,paste0("Strongest DE genes outside these themes: ",paste(f$unassigned,collapse=", "),"."))
  tg <- f$target; if(!is.null(tg) && nrow(tg)) out <- c(out,paste0("Check of the targeted gene",if(nrow(tg)>1) "s" else "",": ",paste0(tg$gene," detected in ",tg$pct_test,"% of ",T," vs ",tg$pct_reference,"% of ",R," cells (mean log-expression ",
    tg$mean_test," vs ",tg$mean_reference,if(!is.na(tg$replicates)) paste0("; ",tg$replicates) else "",if(!is.na(tg$de)) paste0("; DE: ",tg$de) else "",")",collapse="; "),
    ". A targeted deletion can leave transcript from undeleted exons, so detection alone does not show the knockout failed."))
  z <- f$composition; if(!is.null(z)) out <- c(out,if(nrow(z$sig)) paste0("Composition: ",paste0(z$sig$name," ",ifelse(z$sig$log2_ratio>0,"more","less")," frequent in ",T," (log2 ratio ",sprintf("%+.2f",z$sig$log2_ratio),", FDR ",signif(z$sig$fdr,2),")",collapse="; "),".")
    else paste0("Composition: no group changed in proportion at FDR < 0.1 (",z$n," tested)",if(nrow(z$top)) paste0("; largest non-significant shifts: ",paste0(z$top$name," (log2 ratio ",sprintf("%+.2f",z$top$log2_ratio),")",collapse="; ")) else "","."))
  cc <- f$cellchat; if(!is.null(cc)) out <- c(out,paste0("Cell\u2013cell communication: ",cc$n_test," significant interactions in ",cc$test," vs ",cc$n_ref," in ",cc$reference," (summed strength ",round(cc$str_test,1)," vs ",round(cc$str_ref,1),")",
    if(length(cc$only_test)) paste0("; pathways active only in ",cc$test,": ",paste(utils::head(cc$only_test,6),collapse=", ")) else "",
    if(length(cc$only_ref)) paste0("; only in ",cc$reference,": ",paste(utils::head(cc$only_ref,6),collapse=", ")) else "",
    if(length(cc$up)) paste0("; stronger in ",cc$test,": ",paste(utils::head(cc$up,5),collapse=", ")) else "",
    if(length(cc$down)) paste0("; weaker in ",cc$test,": ",paste(utils::head(cc$down,5),collapse=", ")) else "","."))
  cav <- c(if(!is.null(f$replicates) && min(f$replicates)<3) paste0("only ",min(f$replicates)," replicate(s) in the smaller condition, so p-values are fragile and every theme is a hypothesis to test"),
    "evidence strength counts agreement between independent analyses (DE genes, GSEA, program scores), not effect size alone",
    "single-cell RNA differences need confirmation at the protein or functional level")
  c(out,paste0("Caveats: ",paste(cav,collapse="; "),"."))
}

# ---- figures ----
# Evidence grid: themes (rows) x sources (columns); colour = direction in the test condition, label = amount of evidence.
bf_fig_evidence <- function(s,f=bio_findings(s)) {
  tb <- f$themes; if(is.null(tb) || !nrow(tb)) stop("No theme differs between conditions yet; run the condition DE (and optionally GSEA) first.")
  lv <- rev(tb$theme)
  rows <- rbind(data.frame(theme=tb$theme,source="DE genes",dir=tb$de_dir,lab=ifelse(tb$de_n>0,paste0(tb$de_n," gene",ifelse(tb$de_n>1,"s","")),"")),
    data.frame(theme=tb$theme,source="GSEA",dir=tb$gsea_dir,lab=ifelse(tb$gsea_n>0,paste0(tb$gsea_n," cell type",ifelse(tb$gsea_n>1,"s","")),"")),
    data.frame(theme=tb$theme,source="Program scores",dir=tb$prog_dir,lab=ifelse(!is.na(tb$prog_rel),sprintf("%+.0f%%",100*tb$prog_rel),"")),
    data.frame(theme=tb$theme,source="Overall",dir=tb$dir,lab=tb$strength))
  rows$theme <- factor(rows$theme,levels=lv); rows$source <- factor(rows$source,levels=c("DE genes","GSEA","Program scores","Overall"))
  rows$fill <- factor(ifelse(rows$dir>0,paste("Higher in",f$test),ifelse(rows$dir<0,paste("Lower in",f$test),"No call / mixed")),levels=c(paste("Higher in",f$test),paste("Lower in",f$test),"No call / mixed"))
  rows$alpha <- ifelse(rows$source=="Overall",ifelse(rows$lab=="strong",1,ifelse(rows$lab=="moderate",.75,.5)),.85)
  pal <- stats::setNames(c("#C0392B","#2E6DA4","#E5E9EC"),levels(rows$fill))
  ggplot2::ggplot(rows,ggplot2::aes(source,theme))+ggplot2::geom_tile(ggplot2::aes(fill=fill,alpha=alpha),colour="white",linewidth=1.2)+
    ggplot2::geom_text(ggplot2::aes(label=lab),size=3.4,colour=ifelse(rows$dir!=0,"white","#55626B"))+
    ggplot2::scale_fill_manual(values=pal,drop=FALSE,name=NULL)+ggplot2::scale_alpha_identity()+ggplot2::scale_x_discrete(position="top")+
    ggplot2::labs(x=NULL,y=NULL,title=paste0("Biological themes: ",f$test," vs ",f$reference))+
    ggplot2::theme_minimal(base_size=12)+ggplot2::theme(panel.grid=ggplot2::element_blank(),legend.position="bottom",axis.text.x=ggplot2::element_text(face="bold"),plot.title=ggplot2::element_text(face="bold"))
}
bf_fig_size <- function(f) c(width=9.5,height=1.6+0.45*max(1,NROW(f$themes)))

# Lead genes of the main themes: % detected and mean expression per group, test and reference side by side.
# themes: theme keys to include (default: all non-mixed themes with DE genes); per_theme: genes per theme;
# extra: user genes shown as a "Your genes" row block; group_by: grouping (default: the DE run's); groups: subset of group levels.
bf_gene_sets <- function(f,themes=NULL,per_theme=4,n=24) {tb <- f$themes; if(is.null(tb) || !nrow(tb)) return(list())
  if(is.null(themes)) themes <- tb$key[tb$strength!="mixed" & nzchar(tb$lead_all)]
  tb <- tb[tb$key %in% themes & nzchar(tb$lead_all),,drop=FALSE]; used <- character(); out <- list()
  for(i in seq_len(nrow(tb))) {g <- setdiff(strsplit(tb$lead_all[i],",")[[1]],used); g <- utils::head(g[nzchar(g)],per_theme)
    if(length(g)) {out[[tb$theme[i]]] <- g; used <- c(used,g)}}
  # overall cap, trimming the last themes first
  while(length(unlist(out))>n && length(out)) {k <- names(out)[length(out)]; out[[k]] <- utils::head(out[[k]],length(out[[k]])-1); if(!length(out[[k]])) out[[k]] <- NULL}
  out}
bf_lead_genes <- function(f,n=24) unname(unlist(bf_gene_sets(f,n=n)))
bf_gene_data <- function(s,sets,group_by=NULL,groups=NULL,min_cells=10) {
  d <- s$condition$design; md <- s$object[[]]; cond <- as.character(md[[d$condition_field]]); keep <- cond %in% c(d$test,d$reference)
  gname <- bf_group_labels(s,group_by)
  if(length(groups)) keep <- keep & gname %in% groups
  a <- expr_assay(s); genes <- unique(unlist(sets)); genes <- genes[toupper(genes) %in% toupper(rownames(s$object[[a]]))]
  genes <- bf_ci(genes,rownames(s$object[[a]])); if(!length(genes)) stop("None of the genes are in the expression data.")
  m <- SeuratObject::LayerData(s$object,assay=a,layer="data")[genes,keep,drop=FALSE]
  key <- paste(gname[keep],cond[keep],sep="\r")
  df <- do.call(rbind,lapply(unique(key),function(k) {ix <- key==k; mm <- m[,ix,drop=FALSE]
    data.frame(gene=rownames(m),group=sub("\r.*$","",k),condition=sub("^.*\r","",k),pct=100*Matrix::rowMeans(mm>0),avg=Matrix::rowMeans(mm),n_cells=sum(ix),stringsAsFactors=FALSE)}))
  df <- df[df$n_cells>=min_cells,,drop=FALSE]; if(!nrow(df)) stop("No group has enough cells in both conditions.")
  df$z <- stats::ave(df$avg,df$gene,FUN=function(v) if(length(v)>1 && stats::sd(v)>0) (v-mean(v))/stats::sd(v) else 0*v)
  gt <- unlist(lapply(names(sets),function(k) stats::setNames(rep(k,length(sets[[k]])),sets[[k]])))
  names(gt) <- toupper(names(gt)); df$theme <- unname(gt[toupper(df$gene)])
  # order groups as in the data (cluster number), conditions reference then test
  lv <- bf_order_levels(unique(gname[keep]))
  df$group <- factor(df$group,levels=lv); df$condition <- factor(df$condition,levels=c(d$reference,d$test))
  df[order(df$theme,df$gene,df$group,df$condition),c("theme","gene","group","condition","pct","avg","z","n_cells")]
}
bf_group_labels <- function(s,group_by=NULL) {md <- s$object[[]]; x <- s$condition$diffexp; gb <- group_by %||% x$group_by %||% "cluster"
  grp <- tryCatch(cmp_group_vector(s,gb),error=function(e) if(gb %in% names(md)) as.character(md[[gb]]) else as.character(s$object$seurat_clusters))
  if(identical(gb,x$group_by %||% "cluster")) {u <- unique(grp); m <- vapply(u,function(g) bf_group_name(x %||% list(),g),""); unname(m[grp])} else grp}
bf_order_levels <- function(lv) {nm <- suppressWarnings(as.numeric(sub("^C?([0-9]+).*","\\1",lv))); if(!anyNA(nm)) lv[order(nm)] else sort(lv)}
bf_fig_genes <- function(s,f=bio_findings(s),n=24,themes=NULL,per_theme=4,extra=NULL,group_by=NULL,groups=NULL,scale="z") {
  sets <- bf_gene_sets(f,themes,per_theme,n); if(length(extra)) sets[["Your genes"]] <- extra
  if(!length(sets)) stop("No differentially expressed theme genes to show; run differential genes within each group first, or add your own genes.")
  d <- s$condition$design; df <- bf_gene_data(s,sets,group_by,groups)
  if(identical(scale,"mean")) df$z <- df$avg
  short <- stats::setNames(ifelse(names(sets)=="Your genes","Your genes",bf_short(names(sets))),names(sets))
  df$theme <- factor(short[df$theme],levels=unique(short)); gl <- toupper(unname(unlist(sets))); g0 <- as.character(df$gene); df$gene <- factor(g0,levels=rev(unique(g0[order(match(toupper(g0),gl))])))
  ggplot2::ggplot(df,ggplot2::aes(condition,gene))+ggplot2::geom_point(ggplot2::aes(size=pct,colour=z))+
    ggplot2::facet_grid(theme~group,scales="free_y",space="free_y",labeller=ggplot2::labeller(theme=ggplot2::label_wrap_gen(12),group=ggplot2::label_wrap_gen(16)))+
    (if(identical(scale,"mean")) ggplot2::scale_colour_viridis_c(option="magma",direction=-1,name="Mean\nlog-expr") else
      ggplot2::scale_colour_gradient2(low="#2E6DA4",mid="#F2F2F2",high="#C0392B",name="z-scored\nmean"))+
    ggplot2::scale_size_area(max_size=5.5,name="% detected")+
    ggplot2::labs(x=NULL,y=NULL,title=paste0("Lead genes of each theme, ",d$reference," vs ",d$test," per group"))+
    ggplot2::theme_bw(base_size=10.5)+ggplot2::theme(strip.text.y=ggplot2::element_text(angle=0,size=8.5),strip.text.x=ggplot2::element_text(size=8),
      axis.text.x=ggplot2::element_text(angle=45,hjust=1),panel.spacing=grid::unit(2,"pt"),plot.title=ggplot2::element_text(face="bold"))
}
bf_genes_size <- function(s,f,n=24,themes=NULL,per_theme=4,extra=NULL,groups=NULL) {ng <- length(unlist(bf_gene_sets(f,themes,per_theme,n)))+length(extra)
  x <- s$condition$diffexp; k <- if(length(groups)) length(groups) else if(!is.null(x$summary)) nrow(x$summary) else 6
  c(width=min(24,3.5+1.15*k),height=min(18,2+0.26*ng+0.15*NROW(f$themes)))}

bf_short <- function(x) {y <- sub(" \\(.*$","",x); y <- sub(" / .*$","",y); y}

# One short line per theme, for slides.
bf_bullets <- function(f,n=6) {tb <- f$themes; if(is.null(tb) || !nrow(tb)) return(character()); tb <- utils::head(tb[tb$strength!="mixed",,drop=FALSE],n)
  vapply(seq_len(nrow(tb)),function(i) {r <- tb[i,]; lead <- strsplit(r$lead,",")[[1]]; lead <- utils::head(lead[nzchar(lead)],4)
    ev <- c(if(length(lead)) paste(lead,collapse=", "),if(r$gsea_n>0) paste0("GSEA in ",r$gsea_n," cell type",if(r$gsea_n>1) "s" else ""),
      if(!is.na(r$prog_rel) && r$prog_dir!=0) sprintf("program score %+.0f%%",100*r$prog_rel))
    enc2utf8(paste0(enc2utf8(r$theme)," (",r$direction,", ",r$strength,")",if(length(ev)) paste0(": ",paste(ev,collapse="; ")) else ""))},"")}

# Table for reports: one row per theme.
bf_table <- function(f) {tb <- f$themes; if(is.null(tb) || !nrow(tb)) return(data.frame())
  data.frame(Theme=tb$theme,Direction=tb$direction,Evidence=tb$strength,`DE genes (log2FC)`=tb$de_genes,`GSEA pathways`=tb$gsea,`Program scores`=tb$programs,
    `Cell types`=tb$cell_types,`Suggested validation`=tb$validate,check.names=FALSE,stringsAsFactors=FALSE)}

# HTML block for the analysis report.
bf_report_html <- function(s,R,f=bio_findings(s)) {
  if(is.null(f)) return(NULL)
  paste0("<p class=\"note\">Every test-versus-reference result in this session (differential expression within each group, GSEA, functional-program scores per replicate, composition and cell\u2013cell communication) grouped into biological themes. ",
    "A theme is <b>strong</b> when two or more independent analyses agree in direction, <b>moderate</b> when one analysis shows it broadly (\u2265 4 genes or \u2265 2 cell types), <b>suggestive</b> otherwise, and <b>mixed</b> when analyses disagree. Text is generated by fixed rules from the numbers.</p>",
    paste0("<p>",rep_esc(f$text),"</p>",collapse=""),
    if(nrow(f$themes)) paste0(R$fig(bf_fig_evidence(s,f),paste0("Evidence for each theme, ",f$test," vs ",f$reference,": red = higher in ",f$test,", blue = lower; labels give the number of DE genes, the number of cell types with a significant matching GSEA pathway, and the change in mean program score across replicates. The Overall column gives the evidence strength."),
        bf_fig_size(f)[["width"]],bf_fig_size(f)[["height"]]),
      if(length(bf_lead_genes(f))) R$fig(bf_fig_genes(s,f),paste0("Lead differentially expressed genes of each theme per group: dot size = % of cells detecting the gene, colour = mean expression z-scored across all panels (",expr_assay_label(expr_assay(s)),")."),
        bf_genes_size(s,f)[["width"]],bf_genes_size(s,f)[["height"]]) else "",
      rep_tab(bf_table(f),30)) else "",
    if(!is.null(f$target) && nrow(f$target)) paste0("<h3>Targeted gene</h3>",rep_tab(stats::setNames(f$target,c("Gene",paste0("% detected, ",f$test),paste0("% detected, ",f$reference),paste0("Mean, ",f$test),paste0("Mean, ",f$reference),"Replicates","Differential expression")))) else "")
}

# Compact aggregate summary for the AI report writer (no cell-level data).
bf_agent_summary <- function(s) {f <- tryCatch(bio_findings(s),error=function(e) NULL); if(is.null(f)) return(NULL)
  list(test=f$test,reference=f$reference,themes=if(nrow(f$themes)) f$themes[,c("theme","direction","strength","de_genes","gsea","programs","cell_types")] else NULL,
    target_gene=f$target,paragraphs=f$text)}
