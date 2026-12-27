# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# BERLIN adapters. Read-only queries and reversible evidence, never automatic cell deletion/labels.
berlin_tissues <- c("adrenal","brain","eye","heart","immune","intestine","kidney","liver","lung","muscle","pancreas","placenta","spleen","stomach","thymus")
be_default <- function() list(custom_sets=list(),custom_gates=list(),overlap=NULL,dotplot=NULL,cycle=NULL,tsne=NULL,resolutions=NULL,df=NULL,regression=NULL)
be_invalidate <- function(s) {
  x<-s$berlin; s$berlin<-be_default()
  s$berlin$custom_sets<-x$custom_sets;s$berlin$custom_gates<-x$custom_gates
  s
}
be_match <- function(genes,universe) {
  # Unambiguous matches: exact, other letter case, then human<->mouse ortholog (R/gene_symbols.R).
  gene_resolve(genes,universe)
}
be_rda <- function(name) {
  e<-new.env(parent=baseenv());n<-load(file.path("knowledge","berlin_markers",paste0(name,".rda")),envir=e)
  if(length(n)!=1) stop("Unexpected BERLIN marker resource structure.")
  e[[n]]
}
be_clean_sets <- function(z) {
  if(!is.list(z)||is.null(names(z))||anyNA(names(z))||any(!nzchar(names(z)))) stop("Gene sets must be a named list.")
  if(anyDuplicated(names(z))) z<-lapply(split(z,names(z))[unique(names(z))],function(v) unlist(v,use.names=FALSE))
  lapply(z,function(x) unique(as.character(unlist(x,use.names=FALSE))[!is.na(unlist(x,use.names=FALSE)) & nzchar(as.character(unlist(x,use.names=FALSE)))]))
}
be_tissue <- function(tissue) {
  if(!tissue %in% berlin_tissues) stop("Unknown ScType tissue catalog ID.")
  source<-if(tissue=="immune") "immune_system" else tissue
  pos<-be_clean_sets(be_rda(paste0("ScType_",source,"_PosIndicator_Geneset_DB")))
  neg<-if(tissue=="immune") be_clean_sets(be_rda("ScType_immune_system_NegIndicator_Geneset_DB")) else list()
  names(pos)<-sub("_PosIndicator$","",names(pos))
  if(length(neg)) names(neg)<-sub("_NegIndicator$","",names(neg))
  list(pos=pos,neg=neg,description=paste("Original BERLIN ScType",tissue,"marker resource"))
}
be_pathway_sets <- function(s) {
  sp<-ann_species(s)
  if(!sp %in% c("human","mouse")) stop("Confirm human or mouse before using original species-specific BERLIN gene sets.")
  if(!ref_installed("BERLIN")) stop("Install the original BERLIN R package to access its large human/mouse gene-set libraries.")
  e<-new.env(parent=baseenv());nm<-if(sp=="human") "Geneset_list_HS" else "Geneset_list_MM"
  utils::data(list=nm,package="BERLIN",envir=e)
  if(!exists(nm,e,inherits=FALSE)) stop("Original BERLIN gene-set library not found.")
  e[[nm]]
}
be_sets <- function(s,source,query="all") {
  if(source %in% berlin_tissues) {
    if(!ann_species(s) %in% c("human","synthetic")) stop("Original ScType tissue signatures are human-oriented; use species-specific local panels or registered mouse gene sets instead.")
    z<-be_tissue(source)$pos
  } else if(source=="panels") {
    sp<-ann_species(s)
    if(!sp %in% c("human","mouse","synthetic")) stop("Confirm organism to use species-aware panels.")
    z<-lapply(ann_panels,function(p) {x<-ann_panel_for(p,sp);union(x$core,x$support)})
  } else if(source=="custom") z<-s$berlin$custom_sets
  else if(source=="berlin_pathways") {
    if(query=="all") stop("Specify a literal search term or exact name for the large BERLIN pathway library.")
    lib<-be_pathway_sets(s)
    if(!is.list(lib)||is.null(names(lib))) stop("Original gene-set resource is not a named list.")
    idx<-grep(tolower(query),tolower(names(lib)),fixed=TRUE)
    if(length(idx)>200) stop("Narrow the pathway search to at most 200 gene sets.")
    z<-be_clean_sets(lib[idx])
  } else stop("Unknown gene-set source. Use list_berlin_resources.")
  if(query!="all"&&source!="berlin_pathways") z<-z[grep(tolower(query),tolower(names(z)),fixed=TRUE)]
  if(!length(z)) stop("No gene sets found.")
  z
}
be_resource_catalog <- function(s) {
  list(tissue_sctype=as.list(berlin_tissues),gene_set_sources=c("panels","custom","berlin_pathways",berlin_tissues),
    custom_gene_sets=as.list(names(s$berlin$custom_sets)),custom_gate_ids=as.list(names(s$berlin$custom_gates)),
    scType_species="Human-oriented original tissue signatures; mouse needs a species-matched panel/reference.",
    legacy_pathways_available=ref_installed("BERLIN"),
    optional=list(DoubletFinder=ref_version("DoubletFinder"),Rtsne=ref_version("Rtsne"),SeuratDisk=ref_version("SeuratDisk")))
}
be_sctype <- function(s,tissue,min_markers=2L,min_cluster_score=.25) {
  ann_need(s)
  if(!ann_species(s) %in% c("human","synthetic")) stop("Use species-matched panels/references; these original ScType signatures are human-oriented.")
  db<-be_tissue(tissue)
  x<-SeuratObject::LayerData(s$object,assay="RNA",layer="data")
  pos<-lapply(db$pos,be_match,universe=rownames(x))
  neg<-lapply(db$neg,be_match,universe=rownames(x))
  genes<-union(unlist(pos,use.names=FALSE),unlist(neg,use.names=FALSE))
  if(length(genes)<min_markers) stop("Insufficient matched ScType markers.")
  z<-x[genes,,drop=FALSE];mu<-Matrix::rowMeans(z)
  sd<-sqrt(pmax(0,(Matrix::rowMeans(z*z)-mu^2)*ncol(z)/(ncol(z)-1)))
  names(sd)<-names(mu)<-rownames(z)
  valid<-rownames(z)[is.finite(sd)&sd>1e-8]
  pos<-lapply(pos,intersect,y=valid);neg<-lapply(neg,intersect,y=valid)
  freq<-table(unlist(pos,use.names=FALSE));w<-setNames(rep(1,length(valid)),valid)
  if(length(pos)>1) w[names(freq)]<-pmax(0,(length(pos)-as.numeric(freq))/(length(pos)-1))
  score_set<-function(g) {
    if(!length(g)) return(rep(0,ncol(x)))
    coef<-w[g]/sd[g]
    as.numeric(Matrix::colSums(Matrix::Diagonal(x=as.numeric(coef)) %*% z[g,,drop=FALSE])-sum(coef*mu[g]))/sqrt(length(g))
  }
  ok<-lengths(pos)>=min_markers
  if(!any(ok)) stop("No tissue signature has adequate variable positive marker coverage.")
  sets<-names(pos)[ok]
  # Stream signatures across cells; no dense genes-by-cells standardized matrix.
  best<-second<-rep(-Inf,ncol(x));raw<-rep(NA_character_,ncol(x));cl<-as.character(s$object$seurat_clusters)
  levels<-sort(unique(cl));cm<-matrix(NA_real_,length(sets),length(levels),dimnames=list(sets,levels))
  for(k in sets) {
    sc<-score_set(pos[[k]])-score_set(neg[[k]])
    cm[k,]<-vapply(levels,function(g) mean(sc[cl==g]),numeric(1))
    up<-sc>best;second<-ifelse(up,best,pmax(second,sc));best[up]<-sc[up];raw[up]<-k
  }
  margin<-best-second;retained<-ifelse(best>0 & margin>1e-8,raw,NA_character_)
  prov<-list(resource=db$description,source_commit="f06896b7cc0545906d42874b89d4a760e90945fc",
    score_type="Standardized weighted expression score (not probability)",context_fit=ref_tissue_fit(s,tissue),
    tissue=tissue,declared_study_tissue=s$playbook$context$tissue,min_markers=min_markers,minimum_cluster_mean=min_cluster_score,
    coverage=data.frame(label=names(pos),positive_nominal=lengths(db$pos),positive_variable=lengths(pos),negative_present=vapply(names(pos),function(k)length(neg[[k]]),integer(1))),
    method="BERLIN ScType-style specificity-weighted standardized log-expression; negative immune markers subtracted",
    caution="Human-oriented marker resource; no orthology inferred. Scores are not probabilities. Marker evidence overlaps DE/gates; rare/disease-specific states may be absent. No labels applied.")
  rows<-ref_cell_rows(s,colnames(x),raw,retained,best,ifelse(is.finite(margin),margin,NA_real_))
  s<-ref_store(s,paste0("sctype_",tissue,"_cell"),"ScType (BERLIN)",tissue,rows,"cell",prov)
  cr<-do.call(rbind,lapply(levels,function(g) {
    v<-sort(cm[,g],decreasing=TRUE);m<-if(length(v)>1) v[1]-v[2] else NA_real_
    data.frame(unit=g,cluster=g,raw_label=names(v)[1],label=if(v[1]>=min_cluster_score&&(is.na(m)||m>1e-8)) names(v)[1] else NA_character_,
      score=unname(v[1]),auxiliary=unname(m),scored=TRUE,stringsAsFactors=FALSE)
  }))
  ref_store(s,paste0("sctype_",tissue,"_cluster"),"ScType (BERLIN)",tissue,cr,"cluster",prov)
}
be_overlap <- function(s,source,query="all",min_fc=.25,min_pct=.1,max_p=.05) {
  ann_need(s);z<-be_sets(s,source,query)
  if(length(z)>200) stop("Select at most 200 marker sets.")
  universe<-rownames(s$object)
  hits<-lapply(z,be_match,universe=universe)
  out<-do.call(rbind,lapply(ann_cluster_ids(s),function(k) {
    m<-ann_marker_table(s,k);g<-unique(m$gene[which(m$logFC>=min_fc&m$marker_pct_in>=min_pct&m$adjusted_p<=max_p)])
    do.call(rbind,lapply(names(z),function(n) {
      h<-intersect(g,hits[[n]]);u<-union(g,hits[[n]])
      data.frame(cluster=k,set=n,matched=length(h),markers=length(g),set_present=length(hits[[n]]),set_nominal=length(z[[n]]),
        jaccard=if(length(u)&&length(hits[[n]])) length(h)/length(u) else NA_real_,
        set_overlap_pct=if(length(hits[[n]])) 100*length(h)/length(hits[[n]]) else NA_real_,
        shared=paste(h,collapse=", "),stringsAsFactors=FALSE)
    }))
  }))
  out<-out[order(out$cluster,-out$jaccard,-out$matched,na.last=TRUE),,drop=FALSE]
  s$berlin$overlap<-list(table=out,source=source,query=query,min_fc=min_fc,min_pct=min_pct,max_p=max_p,
    caveat="Descriptive intersection and Jaccard over observed genes; no enrichment p-value. Marker cutoffs depend on previous DE run.")
  ref_new_evidence(s,"New BERLIN marker-overlap evidence")
}
be_dot_compute <- function(s,found) {
  a<-expr_assay(s);x<-SeuratObject::LayerData(s$object,assay=a,layer="data");c<-if(a=="RNA") get_counts(s) else SeuratObject::LayerData(s$object,assay=a,layer="counts")
  cl<-as.character(s$object$seurat_clusters)
  do.call(rbind,lapply(sort(unique(cl)),function(k) {
    j<-which(cl==k)
    data.frame(cluster=k,gene=found,mean_log=as.numeric(Matrix::rowMeans(x[found,j,drop=FALSE])),
      detected_pct=100*as.numeric(Matrix::rowMeans(c[found,j,drop=FALSE]>0)),stringsAsFactors=FALSE)
  }))
}
# Default grouped gene list (mouse symbols; converted to the dataset's species by gene_map).
be_default_gene_groups <- paste(c(
  "Pan_Immune: Ptprc",
  "B_Cells: Cd19, Ms4a1, Cd79a, Cd79b, Pax5",
  "T_Cells: Cd3d, Cd3e, Cd3g, Trac",
  "CD4_T: Cd4, Il7r",
  "CD8_T: Cd8a, Cd8b1, Nkg7",
  "NK_Cells: Ncr1, Klrb1c, Gzmb",
  "Myeloid: Lyz2, Itgam, Csf1r, Tyrobp",
  "Monocytes: Ly6c2, Ccr2, S100a8",
  "Macrophages: Adgre1, Cd68, C1qa, Apoe",
  "Dendritic: Itgax, Flt3, H2-Ab1",
  "cDC1: Xcr1, Clec9a, Batf3, Irf8",
  "cDC2: Sirpa, Cd209a, Irf4, Clec10a",
  "pDC: Siglech, Bst2, Tcf4, Spib, Ly6d",
  "Neutrophil: Mpo, Ly6g, S100a9, Elane, Csf3r, Retnlg"),collapse="\n")
# Parse a gene list into gene -> group. Accepts plain "A, B, C"; one group per line ("Group: A, B" or "Group = A, B");
# or R list syntax (Group = c("A","B"), ...), curly quotes included. Returns a data frame gene/group (group NA if ungrouped).
be_parse_gene_groups <- function(txt) {
  txt <- paste(txt,collapse="\n"); txt <- gsub("[\u201c\u201d\u2018\u2019\"'`]","",txt)
  txt <- sub("^\\s*[A-Za-z_.][A-Za-z0-9_.]*\\s*(<-|=)\\s*list\\s*\\(","",txt); txt <- sub("\\)\\s*$","",txt)
  split_genes <- function(x) {x<-trimws(strsplit(x,"[,;[:space:]]+")[[1]]); x[nzchar(x)]}
  rx <- "([A-Za-z0-9_.+/ -]+?)\\s*=\\s*c\\(([^)]*)\\)"
  if(grepl(rx,txt,perl=TRUE)) {
    m <- regmatches(txt,gregexpr(rx,txt,perl=TRUE))[[1]]
    out <- lapply(m,function(x) {p<-regmatches(x,regexec(rx,x,perl=TRUE))[[1]]; g<-split_genes(p[3]); if(length(g)) data.frame(gene=g,group=trimws(p[2]),stringsAsFactors=FALSE)})
  } else {
    out <- lapply(strsplit(txt,"\n",fixed=TRUE)[[1]],function(l) {l<-trimws(l); if(!nzchar(l)) return(NULL)
      if(grepl("^[^,:=]+[:=]",l)) {grp<-trimws(sub("[:=].*$","",l)); g<-split_genes(sub("^[^:=]+[:=]","",l))} else {grp<-NA_character_; g<-split_genes(l)}
      if(length(g)) data.frame(gene=g,group=grp,stringsAsFactors=FALSE)})
  }
  d <- do.call(rbind,out); if(is.null(d)) d <- data.frame(gene=character(),group=character())
  d[!duplicated(d$gene),,drop=FALSE]
}
be_dotplot <- function(s,genes) {
  need(s,"clustered"); q <- be_parse_gene_groups(genes)
  if(!nrow(q)||nrow(q)>80) stop("Choose 1–80 gene symbols (optionally in groups, one group per line).")
  m<-gene_map(q$gene,expr_genes(s)); q$found<-m$gene[match(q$gene,m$query)]
  f<-q[!is.na(q$found)&!duplicated(q$found),,drop=FALSE]; if(!nrow(f)) stop("No supplied genes observed.")
  grouped <- any(!is.na(f$group)); if(grouped) f$group[is.na(f$group)] <- "Other"; f$group <- gsub("_"," ",f$group)
  s$berlin$dotplot<-list(assay=expr_assay(s),table=be_dot_compute(s,f$found),missing=q$gene[is.na(q$found)],genes=f$found,
    group_of=if(grouped) setNames(f$group,f$found) else NULL,
    source=if(grouped) paste0("Your gene list (",length(unique(f$group))," groups)") else "Your gene list",note=gene_map_note(m));s
}
# Top upregulated markers of each cluster (rank_markers: adjusted p < 0.05, detected in >= 25%, ranked by log2FC x detection difference, unnamed genes left out), each gene once.
be_top_markers <- function(s,top_n=3) {
  m<-s$markers;if(is.null(m)||!nrow(m)) stop("Run find_markers first.")
  fc<-intersect(c("avg_log2FC","avg_logFC"),names(m))[1]
  m<-rank_markers(m,fc);if(!nrow(m)) stop("No upregulated markers pass adjusted p < 0.05 (detected in >= 25% of the cluster).")
  cl<-sort(unique(as.character(s$object$seurat_clusters)));cl<-cl[order(suppressWarnings(as.numeric(cl)),cl)]
  pick<-character();from<-character()
  for(k in cl) {z<-m[as.character(m$cluster)==k,,drop=FALSE];g<-setdiff(z$gene,pick);g<-head(g,top_n)
    pick<-c(pick,g);from<-c(from,rep(k,length(g)))}
  data.frame(gene=pick,cluster=from,stringsAsFactors=FALSE)
}
be_marker_dotplot <- function(s,top_n=3) {
  need(s,"clustered");if(top_n<1||top_n>10) stop("Choose 1–10 markers per cluster.")
  tm<-be_top_markers(s,top_n);found<-intersect(tm$gene,expr_genes(s))
  s$berlin$dotplot<-list(assay=expr_assay(s),table=be_dot_compute(s,found),missing=character(),genes=found,marker_of=setNames(tm$cluster,tm$gene)[found],
    source=paste0("Top ",top_n," upregulated markers per cluster"));s
}
# Cluster label for plots: "3 · CD8 T cell" when an identity is known (reviewed, proposed or top-ranked).
be_cluster_label <- function(s,k) {
  id<-if(exists("de_cluster_identity",mode="function")) tryCatch(de_cluster_identity(s,k)$cell_type,error=function(e) "") else ""
  id<-sub(" \\(outside sort, potentially false\\)"," [outside sort]",id)
  if(length(id)&&nzchar(id)&&!identical(id,"Unresolved")) paste0(k," \u00b7 ",id) else as.character(k)
}
be_cycle <- function(s) {
  need(s,"normalized")
  ctx<-ann_species(s)
  if(!ctx %in% c("human","mouse","synthetic")) stop("Confirm species for cell-cycle marker scoring.")
  e<-new.env(parent=baseenv());utils::data("cc.genes.updated.2019",package="Seurat",envir=e)
  if(!exists("cc.genes.updated.2019",e,inherits=FALSE)) stop("Seurat cell-cycle marker resource unavailable.")
  db<-e$cc.genes.updated.2019;u<-rownames(s$object)
  sf<-be_match(db$s.genes,u);gf<-be_match(db$g2m.genes,u)
  if(min(length(sf),length(gf))<5) stop("Insufficient S or G2M marker coverage.")
  # Seurat's module score: matched marker bins and randomly selected controls.
  q<-Seurat::CellCycleScoring(s$object,s.features=sf,g2m.features=gf,set.ident=FALSE,seed=42,ctrl=min(10L,length(sf),length(gf)))
  m<-q[[]];s$object<-q
  grp<-if(at_least(s,"clustered")) as.character(q$seurat_clusters) else rep("all",ncol(q))
  s$berlin$cycle<-list(table=as.data.frame(table(cluster=grp,phase=m$Phase)),S_matched=length(sf),G2M_matched=length(gf),
     caveat="Seurat expression scores, not cell-cycle measurement. Mouse symbol matching is not verified orthology. No regression performed.")
  s
}
be_tsne <- function(s,dims=20L,perplexity=30) {
  need(s,"embedded");n<-ncol(s$object)
  if(3*perplexity>=n-1) stop("Perplexity must be below (cell count−1)/3.")
  dims<-min(dims,ncol(Seurat::Embeddings(s$object,"pca")))
  q<-Seurat::RunTSNE(s$object,reduction="pca",dims=seq_len(dims),perplexity=perplexity,seed.use=42,check_duplicates=FALSE,verbose=FALSE)
  s$object<-q;s$berlin$tsne<-list(dims=dims,perplexity=perplexity,cells=n,seed=42);s
}
be_ari <- function(a,b) {
  t<-table(a,b);choose2<-function(x) x*(x-1)/2
  n<-sum(t);if(n<2) return(NA_real_)
  ix<-sum(choose2(t));r<-sum(choose2(rowSums(t)));c<-sum(choose2(colSums(t)));ex<-r*c/choose2(n)
  d<-(r+c)/2-ex;if(abs(d)<1e-12) return(if(ix==ex) 1 else NA_real_)
  (ix-ex)/d
}
be_resolution <- function(s,resolutions="0.2,0.5,0.8,1.0") {
  need(s,"clustered")
  r<-sort(unique(suppressWarnings(as.numeric(strsplit(resolutions,",",fixed=TRUE)[[1]]))))
  if(length(r)<2||length(r)>8||any(!is.finite(r)|r<.05|r>3)) stop("Supply 2–8 comma-separated resolutions from 0.05 to 3.")
  q<-s$object;cl<-as.character(q$seurat_clusters);assignments<-list()
  for(v in r) {
    temp<-Seurat::FindClusters(q,resolution=v,random.seed=42,verbose=FALSE)
    assignments[[as.character(v)]]<-as.character(temp$seurat_clusters)
  }
  tab<-data.frame(resolution=r,n_clusters=vapply(assignments,function(a)length(unique(a)),integer(1)),
    ARI_vs_current=vapply(assignments,function(a)be_ari(a,cl),numeric(1)))
  s$berlin$resolutions<-list(table=tab,assignments=assignments,cells=colnames(q),
    caveat="Same graph, resolution-only sensitivity; not bootstrap stability. No new clustering adopted.")
  s
}
be_custom_sets <- function(s,z) {
  need(s,"loaded")
  if(!all(c("set","gene") %in% names(z))||nrow(z)>20000||!nrow(z)||anyNA(z[,c("set","gene")])) stop("Use set,gene CSV with 1–20,000 rows.")
  z$set<-trimws(as.character(z$set));z$gene<-trimws(as.character(z$gene))
  if(any(!nzchar(z$set)|!nzchar(z$gene)|nchar(z$set)>150|nchar(z$gene)>100)||length(unique(z$set))>200) stop("Invalid set/gene names or more than 200 sets.")
  s$berlin$custom_sets<-lapply(split(z$gene,z$set),unique);s$berlin$overlap<-NULL;s
}
be_register_gate <- function(s,z,id,label,species) {
  need(s,"loaded");if(!grepl("^[A-Za-z0-9_]{1,40}$",id)||!nzchar(label)||nchar(label)>100||!species %in% c("human","mouse")) stop("Invalid gate ID, biological label or species.")
  if(!all(c("levels","use_as","name","signature") %in% names(z))||!nrow(z)||nrow(z)>30||anyNA(z)) stop("Use the original BERLIN scGate format: levels,use_as,name,signature (semicolon-separated symbols).")
  z<-z[,c("levels","use_as","name","signature"),drop=FALSE]
  if(any(!grepl("^level[1-9][0-9]*$",z$levels))||any(!z$use_as %in% c("positive","negative"))||any(!nzchar(z$name))||any(!nzchar(z$signature))) stop("Invalid gate model format.")
  if(!identical(sort(unique(as.integer(sub("level","",z$levels)))),seq_len(length(unique(z$levels))))) stop("Gate levels must be consecutive from level1.")
  s$berlin$custom_gates[[id]]<-list(model=z,label=label,species=species);s
}
be_run_gate <- function(s,id,pos_thr=.2,neg_thr=.2) {
  ann_need(s);ref_require("scGate")
  g<-s$berlin$custom_gates[[id]];if(is.null(g)||ann_species(s)!=g$species) stop("Register a species-matched custom gate first.")
  z<-g$model;u<-rownames(s$object)
  for(i in seq_len(nrow(z))) {
    genes<-trimws(strsplit(z$signature[i],";",fixed=TRUE)[[1]])
    found<-be_match(genes,u)
    if(length(found)<2) stop("A custom gate signature has fewer than two observed markers.")
    z$signature[i]<-paste(found,collapse=";")
  }
  ref_run_gate(s,z,paste0("berlin_custom_gate_",id),g$label,list(model="Researcher-registered BERLIN hierarchical model",species=g$species,signature_count=nrow(z),context_fit="Researcher-defined gate; check study context"),pos_thr,neg_thr)
}
be_summary <- function(s) {
  x<-s$berlin
  list(resources=be_resource_catalog(s),
    marker_overlap=if(!is.null(x$overlap)) list(source=x$overlap$source,query=x$overlap$query,top=be_bounded_overlap(x$overlap$table,30),caveat=x$overlap$caveat),
    dotplot=if(!is.null(x$dotplot)) list(table=head(x$dotplot$table,60),missing=x$dotplot$missing),
    cycle=x$cycle,tsne=x$tsne,resolution_sensitivity=if(!is.null(x$resolutions)) list(table=x$resolutions$table,caveat=x$resolutions$caveat),
    regression_preview=x$regression,
    doubletfinder=if(!is.null(x$df)) list(table=x$df$table,caveat=x$df$caveat))
}
be_export <- function(s) {
  if(exists("prog_write_final",mode="function")) s<-prog_write_final(s)
  q<-s$object;md<-q[[]];cells<-colnames(q)
  for(id in names(s$reference$runs)) {
    r<-s$reference$runs[[id]];x<-r$predictions
    j<-if(r$scope=="cluster") match(as.character(q$seurat_clusters),x$cluster) else match(cells,x$unit)
    nm<-paste0("BERLIN_",make.names(id))
    md[[paste0(nm,"_raw")]]<-x$raw_label[j];md[[paste0(nm,"_label")]]<-x$label[j];md[[paste0(nm,"_score")]]<-x$score[j]
  }
  if(!is.null(s$berlin$resolutions)) for(n in names(s$berlin$resolutions$assignments)) md[[paste0("BERLIN_res_",n)]]<-s$berlin$resolutions$assignments[[n]][match(cells,s$berlin$resolutions$cells)]
  if(!is.null(s$berlin$df)) {
    x<-s$berlin$df$predictions;j<-match(cells,x$cell);md$BERLIN_DoubletFinder_class<-x$classification[j];md$BERLIN_DoubletFinder_pANN<-x$pANN[j]
  }
  q<-Seurat::AddMetaData(q,md);q
}
# DoubletFinder uses an independently specified rate and pK, per actual capture, on a temporary object.
be_doubletfinder <- function(s,expected_rate,pK=.01,pcs=20L) {
  need(s,"loaded");ref_require("DoubletFinder")
  cfg<-s$qc_config
  if(cfg$data_kind!="called_cells"||!nzchar(cfg$group_field)||cfg$doublet_rate<=0||abs(cfg$doublet_rate-expected_rate)>1e-8) stop("Confirm called cells, capture grouping and expected doublet rate in QC settings.")
  if(is.null(s$qc_diagnostics)) stop("Run QC diagnostics first.")
  groups<-qc_group_info(s)$group
  if(anyNA(groups)||any(groups=="Missing")) stop("Missing capture metadata; resolve first.")
  x<-SeuratObject::LayerData(s$raw,assay="RNA",layer="counts")
  eligible<-Matrix::colSums(x)>0
  if(!is.null(s$qc_applied)) eligible<-eligible & unname(s$qc_applied$keep[colnames(x)])
  else if(!is.null(s$qc_preview)) eligible<-eligible & unname(s$qc_preview$keep[colnames(x)])
  pred<-list();tab<-list()
  for(g in unique(groups[eligible])) {
    j<-which(groups==g & eligible)
    if(length(j)<100L||length(j)>6000L) stop("This DoubletFinder adapter supports 100–6,000 eligible cells per capture to bound quadratic memory. Use scDblFinder or run externally for other sizes.")
    q<-Seurat::CreateSeuratObject(x[,j,drop=FALSE],min.cells=0,min.features=0)
    set.seed(42)
    q<-Seurat::NormalizeData(q,verbose=FALSE);q<-Seurat::FindVariableFeatures(q,nfeatures=min(2000,nrow(q)-1),verbose=FALSE)
    q<-Seurat::ScaleData(q,verbose=FALSE);d<-min(pcs,length(Seurat::VariableFeatures(q))-2,ncol(q)-2)
    if(d<3) stop("Too few variable features for DoubletFinder.")
    q<-Seurat::RunPCA(q,npcs=d,seed.use=42,verbose=FALSE)
    nExp<-max(1L,round(length(j)*expected_rate))
    q<-DoubletFinder::doubletFinder(q,PCs=seq_len(d),pN=.25,pK=pK,nExp=nExp,reuse.pANN=FALSE,sct=FALSE)
    m<-q[[]];pn<-grep("^pANN",names(m),value=TRUE);cn<-grep("^DF.classifications",names(m),value=TRUE)
    if(length(pn)!=1||length(cn)!=1) stop("Unexpected DoubletFinder output.")
    pred[[g]]<-data.frame(cell=rownames(m),pANN=m[[pn]],classification=as.character(m[[cn]]))
    tab[[g]]<-data.frame(group=g,eligible=length(j),expected=nExp,predicted=sum(m[[cn]]=="Doublet"),median_pANN=median(m[[pn]]))
  }
  if(!length(pred)) stop("No eligible cells.")
  s$berlin$df<-list(predictions=do.call(rbind,pred),table=do.call(rbind,tab),pK=pK,pcs=pcs,expected_rate=expected_rate,
    caveat="Exploratory user-selected pK; no optimized sweep or homotypic adjustment. Thresholded by expected rate; not proof of doublets. No cells removed.")
  s
}
# Local-only import of single capture, Matrix Market (10x plain or gzipped).
be_read_mtx <- function(mtx,barcodes,features,feature_col=2L) {
  con<-function(f) if(grepl("\\.gz$",f$name,ignore.case=TRUE)) gzfile(f$datapath,"rt") else file(f$datapath,"rt")
  read_tsv<-function(f) {h<-con(f);on.exit(close(h));utils::read.delim(h,header=FALSE,stringsAsFactors=FALSE,quote="",comment.char="",colClasses="character")}
  h<-con(mtx);on.exit(close(h));x<-Matrix::readMM(h);bc<-read_tsv(barcodes);ft<-read_tsv(features)
  if(nrow(ft)!=nrow(x)||nrow(bc)!=ncol(x)||ncol(ft)<feature_col) stop("Matrix, feature and barcode dimensions do not agree.")
  keep<-if(ncol(ft)>=3) ft[[3]]=="Gene Expression" else rep(TRUE,nrow(ft))
  if(!any(keep)) stop("No Gene Expression features.")
  x<-x[keep,,drop=FALSE];rownames(x)<-ft[[feature_col]][keep];colnames(x)<-bc[[1]]
  validate_counts(x)
}
be_merge_mtx <- function(captures) {
  if(!length(captures)) stop("Stage at least one capture.")
  genes<-rownames(captures[[1]])
  if(any(!vapply(captures,function(x)setequal(rownames(x),genes),logical(1)))) stop("Captures have different gene universes. Harmonize the reference upstream.")
  mats<-lapply(seq_along(captures),function(i) {
    x<-captures[[i]][genes,,drop=FALSE];colnames(x)<-paste0("CAP",sprintf("%03d",i),"_",colnames(x));x
  })
  x<-do.call(cbind,mats);g<-rep(sprintf("CAP%03d",seq_along(mats)),vapply(mats,ncol,integer(1)))
  list(counts=x,meta=data.frame(capture_id=g,row.names=colnames(x)))
}

be_bounded_overlap <- function(x,n=40L) {z<-head(x,n);z$shared<-substr(z$shared,1,300);z}

be_original_signatures <- function() {
 z<-be_rda("scGate_Signatures")
 if(!is.data.frame(z)&&!is.matrix(z)) stop("Unexpected original signature library format.")
 if(ncol(z)<2) stop("Unexpected signature library columns.")
 lapply(split(as.character(z[,2]),as.character(z[,1])),function(x)unique(x[!is.na(x)&nzchar(x)]))
}
be_legacy_gate <- function(s,signature_id,pos_thr=.2,neg_thr=.2) {
 ann_need(s);ref_require("scGate")
 if(!ann_species(s) %in% c("human","synthetic")) stop("Original signature catalog has no explicit mouse-orthology validation. Use species-matched local or official models for mouse.")
 z<-be_original_signatures()
 if(!signature_id %in% names(z)) stop("Select exact original signature ID from list_berlin_gate_signatures.")
 if(grepl("negative|neg_",signature_id,ignore.case=TRUE)) stop("Negative signature must be incorporated in a registered custom hierarchical model, not used as a positive identity gate.")
 g<-be_match(z[[signature_id]],rownames(s$object));if(length(g)<2) stop("Insufficient matched markers.")
 model<-scGate::gating_model(name=make.names(signature_id),signature=g)
 ref_run_gate(s,model,paste0("berlin_signature_",make.names(signature_id)),signature_id,
              list(model="Original BERLIN scGate signature",context_fit="Check tissue, compartment and signature semantics",markers_present=g,nominal=length(z[[signature_id]])),pos_thr,neg_thr)
}
# Regression sensitivity: intentionally preview only. Never optimize by UMAP attractiveness.
be_regression_preview <- function(s,covariate,dims=20L) {
  need(s,"embedded")
  allowed<-c("nCount_RNA","nFeature_RNA","percent.mt","S.Score","G2M.Score","cycle_difference")
  if(!covariate %in% allowed) stop("Select an allowed measured QC or cycle covariate.")
  q<-s$object;md<-q[[]]
  if(covariate=="cycle_difference") {
    if(!all(c("S.Score","G2M.Score") %in% names(md))) stop("Score cell cycle first.")
    q$cycle_difference<-md$S.Score-md$G2M.Score;md<-q[[]]
  }
  if(!covariate %in% names(md)) stop("Selected covariate is unmeasured.")
  v<-md[[covariate]]
  if(!is.numeric(v)||any(!is.finite(v))||sd(v)==0) stop("Covariate must be numeric, variable, and complete.")
  n<-min(dims,ncol(Seurat::Embeddings(q,"pca")),length(Seurat::VariableFeatures(q))-2)
  if(n<3) stop("Not enough PCs.")
  before<-Seurat::Embeddings(q,"pca")[,seq_len(n),drop=FALSE]
  q<-Seurat::ScaleData(q,features=Seurat::VariableFeatures(q),vars.to.regress=covariate,verbose=FALSE)
  q<-Seurat::RunPCA(q,npcs=n,seed.use=42,verbose=FALSE)
  after<-Seurat::Embeddings(q,"pca")[,seq_len(n),drop=FALSE]
  corr<-function(m)as.numeric(apply(m,2,function(a)suppressWarnings(cor(a,v,method="spearman"))))
  a<-corr(before);b<-corr(after)
  s$berlin$regression<-list(covariate=covariate,table=data.frame(pc=seq_len(n),rho_baseline=a,rho_preview=b),
    caveat="Copy-only sensitivity. PCs can rotate and change order; correlations alone do not measure biological preservation. No regression was adopted. Consider biological purpose and independent marker/cluster stability.")
  s
}
