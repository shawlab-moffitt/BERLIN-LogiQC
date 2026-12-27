# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Context-aware, evidence-based annotation. All labels are provisional and human-reviewed.
ann_kb <- jsonlite::fromJSON("knowledge/cell_identity_panels.json",simplifyVector=FALSE)
ann_panels <- setNames(ann_kb$panels,vapply(ann_kb$panels,function(p)p$id,character(1)))
ann_states <- setNames(ann_kb$state_panels,vapply(ann_kb$state_panels,function(p)p$id,character(1)))
ann_default_context <- function() list(organism="auto",specimen="unknown",enrichment="unknown",
  model="",expected=character(),unexpected=character(),notes="",confirmed=FALSE)
ann_default <- function() list(context=ann_default_context(),ranking=NULL,proposals=list(),reviews=list(),
  active=list(),invalidations=list())
ann_invalidate <- function(s,reason="Analysis changed",reconfirm=FALSE) {
  a<-s$cell_annotation
  if(is.null(a)) a<-ann_default()
  if(!is.null(a$ranking)||length(a$proposals)||length(a$active)) a$invalidations[[length(a$invalidations)+1L]]<-
    list(revision=s$revision+1L,reason=reason,active_labels=length(a$active))
  a$ranking<-NULL;a$proposals<-list();a$active<-list()
  # Cluster-level results from model or rule steps describe the old clusters, so they go too.
  a$harmonized<-NULL;a$debate<-NULL;a$agent_markers<-NULL;a$harmonized_levels<-NULL
  if(reconfirm) a$context$confirmed<-FALSE
  s$cell_annotation<-a;s$annotation<-NULL
  s<-ref_invalidate(s,reason)
  s$berlin$overlap<-NULL
  if(!is.null(s$object)) for(n in intersect(c("cluster_label","annotation_state","annotation_status"),names(s$object[[]]))) s$object[[n]]<-NULL
  s
}
ann_configure <- function(s,organism,specimen,enrichment,model="",expected="",unexpected="",notes="") {
  need(s,"loaded")
  if(!organism %in% c("auto","human","mouse","mixed","other","synthetic")) stop("Invalid organism choice.")
  if(!specimen %in% c("unknown","blood","marrow","lymphoid","tumor","tissue","kidney","lung","liver","brain","nervous","spleen","culture","heart","pancreas","adipose","tonsil")) stop("Invalid specimen category.")
  if(!enrichment %in% ann_enrichment_choices) stop("Invalid enrichment choice.")
  tokenize<-function(x) {
    if(!length(x)||all(!nzchar(x))) return(character())
    v<-unique(trimws(unlist(strsplit(as.character(x),"[,;]"))))
    v<-v[nzchar(v)]
    if(!all(v %in% c(names(ann_panels),unique(vapply(ann_panels,function(p)p$lineage,character(1)))))) stop("Expected/unexpected selections must be panel or lineage IDs.")
    v
  }
  exp<-sort(tokenize(expected));unexp<-sort(tokenize(unexpected))
  if(length(intersect(exp,unexp))) stop("A selection cannot be both expected and unexpected.")
  for(v in list(model,notes)) if(length(v)!=1||!is.character(v)||is.na(v)||nchar(v)>800) stop("Annotation context field invalid.")
  c<-list(organism=organism,specimen=specimen,enrichment=enrichment,model=trimws(model),expected=exp,
    unexpected=unexp,notes=trimws(notes),confirmed=TRUE)
  if(!identical(c,s$cell_annotation$context)) s<-ann_invalidate(s,"Researcher changed annotation context")
  s$cell_annotation$context<-c;s$narrative<-NULL;s
}
ann_species <- function(s) {
  a<-s$cell_annotation$context$organism
  if(a!="auto") return(a)
  p<-tolower(trimws(s$playbook$context$species))
  if(grepl("homo sapiens|human",p)&&!grepl("mouse|murine|mixed|xeno",p)) return("human")
  if(grepl("mus musculus|mouse|murine",p)&&!grepl("human|mixed|xeno",p)) return("mouse")
  if(grepl("synthetic|simulat",p)) return("synthetic")
  "other"
}
ann_context <- function(s) {
  x<-s$playbook$context
  a<-s$cell_annotation$context
  list(species=ann_species(s),declared_species=x$species,tissue=x$tissue,preparation=s$qc_config$preparation,
    chemistry=x$chemistry,specimen=a$specimen,enrichment=a$enrichment,experimental_model=a$model,
    biological_question=x$question,expected_cell_types_text=x$expected_cell_types,
    expected_panel_or_lineage_ids=as.list(a$expected),unexpected_panel_or_lineage_ids=as.list(a$unexpected),
    notes=a$notes,context_confirmed=a$confirmed)
}
ann_cluster_ids <- function(s) if(at_least(s,"clustered")) sort(unique(as.character(s$object$seurat_clusters))) else character()
ann_need <- function(s,ranking=FALSE) {
  need(s,"clustered")
  if(is.null(s$markers)) stop("Run positive cluster marker discovery before annotation.")
  if(!isTRUE(s$cell_annotation$context$confirmed)) stop("Save annotation experimental context before ranking cell identities.")
  if(ranking&&is.null(s$cell_annotation$ranking)) stop("Rank candidates from current markers first.")
}
ann_marker_table <- function(s,cluster) {
  z<-s$markers
  out<-data.frame(gene=character(),logFC=numeric(),marker_pct_in=numeric(),marker_pct_out=numeric(),adjusted_p=numeric(),stringsAsFactors=FALSE)
  if(is.null(z)||!nrow(z)) return(out)
  fc<-intersect(c("avg_log2FC","avg_logFC"),names(z))[1]
  if(is.na(fc)||!all(c("cluster","gene","pct.1","pct.2","p_val_adj") %in% names(z))) stop("Marker table requires gene, cluster, positive fold change, adjusted p and detection columns.")
  z<-z[as.character(z$cluster)==cluster,,drop=FALSE];if(!nrow(z)) return(out)
  out<-data.frame(gene=as.character(z$gene),logFC=as.numeric(z[[fc]]),marker_pct_in=as.numeric(z$pct.1),
    marker_pct_out=as.numeric(z$pct.2),adjusted_p=as.numeric(z$p_val_adj),stringsAsFactors=FALSE)
  out<-out[is.finite(out$logFC)&out$logFC>0,,drop=FALSE]
  out[order(-out$logFC,out$adjusted_p),,drop=FALSE]
}
ann_marker_positive <- function(m) {
  with(m,is.finite(logFC)&logFC>=.25&is.finite(adjusted_p)&adjusted_p<=.05&
    is.finite(marker_pct_in)&is.finite(marker_pct_out)&marker_pct_in>=.10&marker_pct_in-marker_pct_out>=.05)
}
ann_evidence <- function(s,cluster,genes,markers=NULL) {
  if(!cluster %in% ann_cluster_ids(s)) stop("Unknown graph cluster.")
  genes<-unique(toupper(trimws(genes)));genes<-genes[nzchar(genes)]
  if(!length(genes)) return(data.frame())
  mat<-get_counts(s); ids<-rownames(mat); upper<-toupper(ids)
  # Exact, then other letter case, then human<->mouse ortholog (gene_map); ambiguous case-only matches stay unavailable.
  gm<-gene_map(genes,ids);ix<-match(gm$gene[match(genes,gm$query)],ids);ambiguous<-is.na(ix)&genes %in% upper[duplicated(upper)];present<-!is.na(ix)
  actual<-ifelse(present,ids[ix],genes)
  grp<-as.character(s$object$seurat_clusters)==cluster
  # Counts and normalized data are kept local; only per-gene aggregates returned.
  out<-data.frame(query=genes,gene=actual,available=present,ambiguous_symbol=ambiguous,
    pct_in=NA_real_,pct_out=NA_real_,mean_log_normalized_in=NA_real_,mean_log_normalized_out=NA_real_,
    marker_returned=FALSE,logFC=NA_real_,marker_pct_in=NA_real_,marker_pct_out=NA_real_,adjusted_p=NA_real_,positive_DE=FALSE,stringsAsFactors=FALSE)
  if(any(present)) {
    use<-ids[ix[present]]
    a<-mat[use,,drop=FALSE]
    out$pct_in[present]<-as.numeric(Matrix::rowMeans(a[,grp,drop=FALSE]>0))
    if(any(!grp)) out$pct_out[present]<-as.numeric(Matrix::rowMeans(a[,!grp,drop=FALSE]>0))
    norm<-SeuratObject::LayerData(s$object,assay="RNA",layer="data")
    if(all(use %in% rownames(norm))) {
      b<-norm[use,colnames(mat),drop=FALSE]
      out$mean_log_normalized_in[present]<-as.numeric(Matrix::rowMeans(b[,grp,drop=FALSE]))
      if(any(!grp)) out$mean_log_normalized_out[present]<-as.numeric(Matrix::rowMeans(b[,!grp,drop=FALSE]))
    }
  }
  m<-if(is.null(markers)) ann_marker_table(s,cluster) else markers
  j<-match(toupper(out$gene),toupper(m$gene));ok<-out$available&!is.na(j)
  out$marker_returned[ok]<-TRUE
  for(n in c("logFC","marker_pct_in","marker_pct_out","adjusted_p")) out[[n]][ok]<-m[[n]][j[ok]]
  if(any(ok)) out$positive_DE[ok]<-ann_marker_positive(out[ok,,drop=FALSE])
  out$status<-ifelse(!out$available,"unavailable/ambiguous",ifelse(out$positive_DE,"positive DE",
     ifelse(!is.na(out$pct_in)&out$pct_in>=.10,"detected; qualifying positive DE not returned","low detection; not proof of absence")))
  out
}
# Mouse orthologs whose symbols differ from the human name used in the panels (matching is case-insensitive).
# Conservative: only one-to-one or well-established equivalents.
ann_mouse_alias <- list(CD8B="CD8B1",LYZ=c("LYZ2","LYZ1"),KLRB1="KLRB1C",FCGR3A=c("FCGR3","FCGR4"),
  "HLA-DRA"="H2-EA","HLA-DRB1"="H2-EB1","HLA-DQA1"="H2-AA","HLA-DQB1"="H2-AB1","HLA-DPA1"="H2-AA","HLA-DPB1"="H2-AB1",
  TRGC1="TCRG-C1",TRGC2="TCRG-C2",CD209="CD209A",MS4A4A="MS4A4C",IL3RA="IL3RA",CLEC4C="SIGLECH")
ann_mouse_expand <- function(g) unique(c(g,unlist(ann_mouse_alias[intersect(toupper(g),names(ann_mouse_alias))],use.names=FALSE)))
ann_panel_for <- function(panel,sp) {
  h<-panel$species_panels$human;m<-panel$species_panels$mouse
  flat<-function(v) as.character(unlist(v,use.names=FALSE))
  if(sp %in% c("human","mouse")) {
    z<-panel$species_panels[[sp]]
    fx<-if(sp=="mouse") function(v) ann_mouse_expand(flat(v)) else flat
    return(list(core=fx(z$core),support=fx(z$support),anchors=lapply(z$anchors,fx)))
  }
  # Synthetic demo uses union; mixed/other species get shared symbols only, with explicit limitations.
  combine<-if(sp=="synthetic") union else intersect
  n<-min(length(h$anchors),length(m$anchors))
  anchors<-if(n) lapply(seq_len(n),function(i) combine(flat(h$anchors[[i]]),flat(m$anchors[[i]]))) else list()
  list(core=combine(flat(h$core),flat(m$core)),support=combine(flat(h$support),flat(m$support)),anchors=anchors)
}
ann_enrichment_choices <- c("unknown","unselected","immune","t_cell","cd8_t","cd4_t","b_cell","epithelial","myeloid","culture","other")
# Sorted populations: identities outside the sort are flagged as potentially false (not excluded).
# panels = curated panel IDs inside the sort; consistent = pattern for reference/scGate label names inside the sort.
ann_sorts <- list(
  t_cell=list(label="T cells",lineages="T",panels=NULL,
    consistent="(^|[^a-z])(t|tcell|t[ ._-]?cells?|cd4|cd8|treg|tfh|th[0-9]+|mait|nkt|gdt|gd[ ._-]?t|gamma.?delta|tgd|alphabeta|talphabeta|cytotoxic t|ctl|tex|tpex|trm|tem|tcm|temra|tinn|naive.?like|thymocyte)"),
  cd8_t=list(label="CD8 T cells",lineages=NULL,panels=c("t_cell","cd8_t","naive_cd8_t","cytotoxic_cd8_t"),
    consistent="cd8|(^|[^a-z])(t|tcell|t[ ._-]?cells?|alphabeta|talphabeta|tcell[._]alphabeta|cytotoxic t|ctl|tex|tpex|trm|tem|tcm|temra|tinn|mait|effector memory t|central memory t)($|[^a-z])"),
  cd4_t=list(label="CD4 T cells",lineages=NULL,panels=c("t_cell","cd4_t","naive_cd4_t","treg","tfh","th1_like","th2_like","th17_like"),
    consistent="cd4|treg|tfh|th[0-9]+|th1|th2|th17|regulatory t|helper|(^|[^a-z])(t|tcell|t[ ._-]?cells?|alphabeta|talphabeta|naive.?like)($|[^a-z])"),
  b_cell=list(label="B cells",lineages="B",panels=NULL,consistent="(^|[^a-z])(b|bcell|b[ ._-]?cells?|plasma|plasmablast|panbcell|germinal)"),
  myeloid=list(label="myeloid cells",lineages="Myeloid",panels=NULL,consistent="myeloid|mono|macro|momac|dc|dendritic|neutro|granulo|mast|tam|kupffer|microglia"),
  epithelial=list(label="epithelial cells",lineages="Epithelial",panels=NULL,consistent="epithel|keratin|alveolar|hepatocyte|enterocyte|basal|luminal|club|ciliated|tumou?r|malignant|cancer"))
ann_sort <- function(ctx) {e<-if(is.null(ctx$enrichment)) "unknown" else ctx$enrichment; ann_sorts[[e]]}
ann_in_sort <- function(panel,sort) if(!is.null(sort$panels)) panel$id %in% sort$panels else panel$lineage %in% sort$lineages
# For a free-text label from a reference, scGate model or custom call: TRUE inside the sort, FALSE outside, NA if no sort declared or no label.
ann_label_in_sort <- function(label,ctx) {
  so<-ann_sort(ctx);if(is.null(so)) return(rep(NA,length(label)))
  l<-tolower(trimws(as.character(label)));l<-gsub("\u03b3\u03b4","gammadelta ",l);out<-grepl(so$consistent,l,perl=TRUE)
  if(identical(ctx$enrichment,"cd8_t")) out<-out&!grepl("cd4|treg|tfh|th[0-9]|helper|regulatory t|(^|[^a-z])(gdt|gd[ ._-]?t|tgd|gamma.?delta|nkt)($|[^a-z])",l,perl=TRUE)
  if(identical(ctx$enrichment,"cd4_t")) out<-out&!grepl("cd8|cytotoxic t|ctl|(^|[^a-z])(gdt|tgd|gamma.?delta|mait)($|[^a-z])",l,perl=TRUE)
  out[is.na(label)|!nzchar(l)|l %in% c("unassigned","unresolved","multi","na")|grepl("unresolved",l)]<-NA;out
}
ann_sort_note <- function(ctx,label) {so<-ann_sort(ctx);if(is.null(so)) return("")
  paste0("Cells were sorted as ",so$label,"; ",label," is outside the sorted population and is potentially false. Check contamination, doublets, ambient RNA and marker overlap",
    if(ctx$enrichment %in% c("cd8_t","t_cell")) " (activated or exhausted CD8 T cells express NK-like genes such as NKG7, KLRD1, GZMB and PRF1)" else "",
    " before accepting it.")}
ann_context_fit <- function(panel,ctx) {
  ex<-unlist(ctx$expected_panel_or_lineage_ids);ux<-unlist(ctx$unexpected_panel_or_lineage_ids)
  if(any(c(panel$id,panel$lineage) %in% ux)) return(list(status="explicitly unexpected",adjust=-.08,reason="Researcher listed this identity or lineage as unexpected; investigate rather than exclude."))
  if(any(c(panel$id,panel$lineage) %in% ex)) return(list(status="explicitly expected",adjust=.08,reason="Researcher listed this identity or lineage as expected; this is prior context, not molecular proof."))
  # A sorted population: identities outside it are flagged as potentially false (never silently excluded).
  so<-ann_sort(ctx)
  if(!is.null(so)) {
    if(!ann_in_sort(panel,so)) return(list(status="outside sorted population",adjust=-.2,reason=ann_sort_note(ctx,panel$label)))
    return(list(status="compatible with sorted population",adjust=.05,reason=paste0("Inside the declared sort (",so$label,"); requires researcher confirmation.")))
  }
  # Broader enrichment is a cautious review cue, never a hard biological exclusion.
  expected_by_sort<-switch(ctx$enrichment,immune=c("T","NK","B","Myeloid","HSPC"),NULL)
  if(length(expected_by_sort)&&!panel$lineage %in% expected_by_sort)
    return(list(status="less expected for enrichment",adjust=-.05,reason="Does not match declared enrichment; residual cells, contamination, marker ambiguity or a real unexpected population are possible."))
  if(length(expected_by_sort)&&panel$lineage %in% expected_by_sort)
    return(list(status="compatible with enrichment",adjust=.04,reason="Compatible with declared enrichment; requires researcher confirmation."))
  if(ctx$specimen %in% unlist(panel$tissue_hints))
    return(list(status="compatible tissue clue",adjust=.03,reason="Small curated tissue hint matches specimen; not a validated tissue prevalence prior."))
  list(status="context unresolved",adjust=0,reason="No explicit design match; ask whether this population could occur under tissue, processing and study design.")
}
ann_weight <- function(e) {
  v<-rep(0,nrow(e));ok<-e$positive_DE
  v[ok]<-.5*pmin(e$logFC[ok]/1.5,1)+.5*pmin((e$marker_pct_in[ok]-e$marker_pct_out[ok])/.4,1)
  v
}
ann_rank_cluster <- function(s,cluster) {
  ctx<-ann_context(s);sp<-ctx$species
  specs<-lapply(ann_panels,ann_panel_for,sp=sp)
  all_genes<-unique(toupper(c(unlist(lapply(specs,function(x)c(x$core,x$support,unlist(x$anchors)))),
    unlist(ann_kb$lineage_markers),unlist(lapply(ann_states,function(x)x$genes)))))
  all_genes<-all_genes[nzchar(all_genes)]
  m<-ann_marker_table(s,cluster)
  e<-ann_evidence(s,cluster,all_genes,m)
  rownames(e)<-e$query
  rows<-list();detail<-list()
  for(id in names(ann_panels)) {
    p<-ann_panels[[id]];spec<-specs[[id]];core<-toupper(unique(spec$core));supp<-toupper(setdiff(spec$support,core))
    pos<-e[unique(c(core,supp)),,drop=FALSE];ec<-e[core,,drop=FALSE];es<-e[supp,,drop=FALSE]
    # Nominal panel denominator prevents unavailable genes from inflating score.
    core_strength<-if(length(core)) sum(ann_weight(ec))/length(core) else 0
    supp_strength<-if(length(supp)) sum(ann_weight(es))/length(supp) else 0
    anch<-vapply(spec$anchors,function(a) {
      if(!length(a)) return(FALSE)
      z<-e[toupper(a),,drop=FALSE]
      any(z$available&is.finite(z$pct_in)&z$pct_in>=.10)
    },logical(1))
    ng<-length(anch);nanchor<-sum(anch);anchor_fraction<-if(ng) nanchor/ng else 0
    anti<-list()
    for(l in unlist(p$review_lineages)) {
      g<-toupper(unlist(ann_kb$lineage_markers[[l]]))
      z<-e[g,,drop=FALSE]
      u<-z$query[which(z$positive_DE %in% TRUE)]
      if(length(u)>=2) anti[[l]]<-u
    }
    nbad<-length(anti);opp<-unique(unlist(anti,use.names=FALSE))
    up<-pos$query[which(pos$positive_DE %in% TRUE)]
    ncore<-sum(ec$positive_DE);np<-sum(pos$available);fit<-ann_context_fit(p,ctx)
    score<-max(0,min(1,.55*core_strength+.25*supp_strength+.20*anchor_fraction-.12*min(2,nbad)))
    # Context cannot create evidence when there are no qualifying DE markers.
    adjust<-if(length(up)>0) fit$adjust else 0
    combined<-max(0,min(1,score+adjust))
    tier<-if(length(up)==0||ncore==0||np<3||ng==0) "insufficient"
      else if(nbad>0) "conflicting"
      else if(ncore>=2&&length(up)>=3&&nanchor==ng) "strong marker support"
      else if(length(up)>=2&&nanchor==ng) "limited marker support" else "weak marker support"
    rows[[id]]<-data.frame(candidate_id=id,cell_type=p$label,lineage=p$lineage,score=round(combined,4),
      molecular_score=round(score,4),context_adjustment=adjust,context_fit=fit$status,evidence_tier=tier,
      core_up=ncore,upregulated_markers=length(up),panel_available=np,panel_total=nrow(pos),
      anchors_supported=nanchor,anchors_total=ng,conflicting_lineages=if(length(anti))paste(names(anti),collapse=", ") else "",
      support_genes=paste(up,collapse=", "),conflicting_genes=paste(opp,collapse=", "),stringsAsFactors=FALSE)
    detail[[id]]<-list(panel=p,fit=fit,anchor_groups=spec$anchors,anchor_supported=as.list(anch),
      evidence=pos,conflicts=if(length(opp)) e[opp,,drop=FALSE] else e[FALSE,,drop=FALSE],
      caution=p$caution)
  }
  ranks<-do.call(rbind,rows);rownames(ranks)<-NULL
  # Evidence class first, heuristic score second; explicit context prior never rescues unsupported evidence.
  priority<-match(ranks$evidence_tier,c("strong marker support","limited marker support","weak marker support","conflicting","insufficient"))
  ranks<-ranks[order(priority,-ranks$score,-ranks$core_up,ranks$candidate_id),,drop=FALSE]
  ranks$rank<-seq_len(nrow(ranks));ranks<-ranks[,c("rank",setdiff(names(ranks),"rank"))]
  adequate<-ranks$evidence_tier %in% c("strong marker support","limited marker support")
  recommendation<-if(any(adequate)) ranks$candidate_id[which(adequate)[1]] else "unassigned"
  state_rows<-lapply(ann_states,function(p) {
    z<-e[toupper(unlist(p$genes)),,drop=FALSE];nup<-sum(z$positive_DE);n_present<-sum(z$available)
    data.frame(state_id=p$id,state=p$label,upregulated_markers=nup,panel_available=n_present,
      panel_total=nrow(z),support_genes=paste(z$query[z$positive_DE],collapse=", "),
      state_evidence=if(nup>=2) "multiple upregulated genes" else if(nup==1) "single positive marker" else "not established",
      caution=p$caution,stringsAsFactors=FALSE)
  })
  states<-do.call(rbind,state_rows);rownames(states)<-NULL;states<-states[order(-states$upregulated_markers),,drop=FALSE]
  top<-head(m,30)
  list(cluster=cluster,n_cells=sum(as.character(s$object$seurat_clusters)==cluster),ranking=ranks,
    details=detail,states=states,marker_table=top,qualifying_markers=sum(ann_marker_positive(m)),
    suggested_candidate=recommendation,
    caution="Rank is a hand-authored prioritization heuristic (not a classifier probability). Positive DE contrasts graph cluster versus all others; lack of returned differential markers is not absence. Incompatible marker co-enrichment is not proof of doublets. Always confirm experimental plausibility.")
}
# One readable label for a ranked cluster. Identities with insufficient or conflicting evidence are
# reported as "Unresolved" (all candidates may tie, and a tie must not be broken by name order).
# A functional state program is appended only when its markers are actually upregulated.
ann_top_label <- function(x,with_state=TRUE) {
  r <- x$ranking
  id <- if(!NROW(r) || r$evidence_tier[1] %in% c("insufficient","conflicting")) "Unresolved" else as.character(r$cell_type[1])
  if(id!="Unresolved" && "context_fit" %in% names(r) && identical(r$context_fit[1],"outside sorted population")) id <- paste0(id," (outside sort, potentially false)")
  st <- x$states
  if(with_state && NROW(st) && isTRUE(st$upregulated_markers[1]>0)) paste0(id," \u00b7 ",sub(" /.*$","",st$state[1])) else id
}
ann_rank <- function(s) {
  ann_need(s)
  groups<-ann_cluster_ids(s)
  # Keep input state intact; store only aggregate tables, not copies of expression matrices.
  rankings<-setNames(lapply(groups,function(g) ann_rank_cluster(s,g)),groups)
  s$cell_annotation$ranking<-list(kb_version=ann_kb$version,context=ann_context(s),clusters=rankings,
    marker_criteria=list(abs_logFC_min=.25,adjusted_p_max=.05,pct_in_min=.10,pct_in_minus_out_min=.05,
    scope="Cluster-versus-rest positive markers; exploratory, not independent replicate DE. Detection fractions computed on all active cells; DE marker pct may reflect subsampling."),
    time=format(Sys.time(),tz="UTC",usetz=TRUE))
  s
}
ann_question <- function(s,cell_type,cluster,state="none") {
  ctx<-ann_context(s)
  if(cell_type=="Unassigned") return(paste0("Given the ",ctx$species," ",ctx$tissue," specimen (",ctx$specimen,"), preparation ",ctx$preparation,", enrichment ",ctx$enrichment,", is any cell identity justified for cluster ",cluster," or should it remain unassigned? Consider the experimental design and available markers."))
  text<-paste0("Would a ",cell_type," population",if(state!="none") paste0(" with a ",state," program") else "",
    " reasonably occur in graph cluster ",cluster," given the ",ctx$species," ",ctx$tissue," specimen (",ctx$specimen,
    "), preparation ",ctx$preparation,", enrichment/sorting ",ctx$enrichment,
    if(nzchar(ctx$experimental_model)) paste0(", model: ",ctx$experimental_model) else "",
    "? Consider the experimental design, sampling, sorting gates, disease/treatment, and alternatives such as contamination, multiplets or a genuine unexpected population.")
  if(isFALSE(ann_label_in_sort(cell_type,ctx))) text<-paste(ann_sort_note(ctx,cell_type),text)
  text
}
ann_get_cluster <- function(s,cluster,candidate_id="none") {
  ann_need(s,TRUE);x<-s$cell_annotation$ranking$clusters[[cluster]]
  if(is.null(x)) stop("Unknown cluster.")
  o<-list(cluster=cluster,n_cells=x$n_cells,context=ann_context(s),marker_table=x$marker_table,
    qualifying_markers=x$qualifying_markers,top_candidates=head(x$ranking,10),states=x$states,
    suggested_candidate=x$suggested_candidate,caution=x$caution,reference_evidence=ref_cluster_evidence(s,cluster))
  if(candidate_id!="none") {
    if(!candidate_id %in% names(x$details)) stop("Unknown candidate. Use ranked panel ID.")
    o$candidate_details<-x$details[[candidate_id]]
    o$context_question<-ann_question(s,x$details[[candidate_id]]$panel$label,cluster)
  }
  if(!is.null(s$cell_annotation$proposals[[cluster]])) o$current_proposal<-s$cell_annotation$proposals[[cluster]]
  o
}
ann_token_genes <- function(x) {
  if(!nzchar(trimws(x))||tolower(trimws(x))=="none") return(character())
  g<-unique(toupper(trimws(unlist(strsplit(x,"[,;[:space:]]+")))))
  g<-g[nzchar(g)];if(length(g)>20) stop("At most 20 gene references per list.")
  g
}
ann_propose <- function(s,cluster,candidate_id,label="none",state_id="none",support_genes="auto",contrary_genes="auto",
                        rationale="Marker-panel suggestion for researcher review.") {
  ann_need(s,TRUE);x<-s$cell_annotation$ranking$clusters[[cluster]]
  if(is.null(x)) stop("Unknown cluster.")
  if(!candidate_id %in% c(names(ann_panels),"custom","unassigned")) stop("Unknown candidate.")
  if(!state_id %in% c("none",names(ann_states))) stop("Unknown functional state panel.")
  if(!nzchar(trimws(rationale))||nchar(rationale)>1500) stop("Provide rationale.")
  if(candidate_id %in% names(ann_panels)) {
    p<-ann_panels[[candidate_id]];label<-p$label;d<-x$details[[candidate_id]]
    row<-x$ranking[x$ranking$candidate_id==candidate_id,,drop=FALSE]
    auto_s<-d$evidence$query[d$evidence$positive_DE]
    auto_c<-d$conflicts$query
    fit<-d$fit; tier<-row$evidence_tier
  } else {
    if(candidate_id=="unassigned") label<-"Unassigned" else {
      if(label=="none"||!nzchar(trimws(label))||nchar(label)>100) stop("Provide a provisional custom identity label.")
      if(trimws(tolower(label))=="unassigned") stop("Use the explicit unassigned candidate.")
    }
    auto_s<-auto_c<-character();fit<-list(status="requires contextual review",reason="Custom/unassigned label is not a curated reference match.")
    tier<-if(candidate_id=="unassigned") "unassigned" else "custom hypothesis"
  }
  g<-if(support_genes=="auto") head(auto_s,15) else ann_token_genes(support_genes)
  anti<-if(contrary_genes=="auto") head(auto_c,15) else ann_token_genes(contrary_genes)
  if(candidate_id=="custom"&&length(g)<2) stop("Custom identity requires at least two measured positive DE gene references.")
  if(candidate_id=="unassigned"&&state_id!="none") stop("Leave state unassigned when identity remains unresolved.")
  e<-ann_evidence(s,cluster,unique(c(g,anti)))
  if(length(g)&&!all(g %in% e$query[e$positive_DE])) stop("Support must reference qualifying positive DE genes from this cluster (inspect measured evidence first).")
  if(length(anti)&&!all(anti %in% e$query[e$available])) stop("Contrary genes must reference measured features; unavailable marker is not absence.")
  if(any(g %in% anti)) stop("A marker cannot be listed as both support and contrary; explain ambiguity in rationale.")
  # Curated support and conflicts are carried even if model chooses a restricted gene list.
  if(candidate_id %in% names(ann_panels)) {
    d<-x$details[[candidate_id]]
    panel_support<-d$evidence[d$evidence$positive_DE,,drop=FALSE]
    panel_contrary<-d$conflicts
  } else {
    panel_support<-if(nrow(e)) e[e$query %in% g,,drop=FALSE] else data.frame()
    panel_contrary<-if(nrow(e)) e[e$query %in% anti,,drop=FALSE] else data.frame()
  }
  if(candidate_id=="unassigned") panel_support<-data.frame()
  st<-NULL;st_label<-"none"
  if(state_id!="none") {
    r<-x$states[x$states$state_id==state_id,,drop=FALSE]
    if(!nrow(r)||r$upregulated_markers<2) stop("State proposal requires at least two qualifying positive DE genes from its panel.")
    st<-ann_evidence(s,cluster,as.character(unlist(ann_states[[state_id]]$genes)))
    st_label<-ann_states[[state_id]]$label
  }
  eligible_support<-if(nrow(panel_support)) nrow(panel_support) else 0
  # weak/conflicting/custom calls require a stronger human exception; context alone cannot rescue zero evidence.
  eligible<-candidate_id=="unassigned"||eligible_support>=1
  exception<-candidate_id=="custom"||tier %in% c("weak marker support","conflicting","insufficient")||
    fit$status %in% c("explicitly unexpected","less expected for enrichment","outside sorted population")
  p<-list(proposal_id=paste0("A",s$revision+1L,"-",cluster),cluster=cluster,candidate_id=candidate_id,cell_type=label,
    state_id=state_id,state=st_label,context=ann_context(s),context_fit=fit,evidence_tier=tier,
    support=if(nrow(e)) e[e$query %in% g,,drop=FALSE] else data.frame(),
    contrary=if(nrow(e)) e[e$query %in% anti,,drop=FALSE] else data.frame(),panel_support=panel_support,panel_conflicts=panel_contrary,
    state_evidence=st,alternatives=head(x$ranking[x$ranking$candidate_id!=candidate_id,c("candidate_id","cell_type","evidence_tier","context_fit")],5),
    reference_epoch=s$reference$epoch,reference_evidence=ref_cluster_evidence(s,cluster),
    rationale=rationale,question=ann_question(s,label,cluster,st_label),eligible=eligible,requires_exception=exception,
    potentially_false=identical(fit$status,"outside sorted population")||isFALSE(ann_label_in_sort(label,ann_context(s))),
    needs_human=TRUE,status="pending_context_review",created_revision=s$revision+1L)
  s$cell_annotation$proposals[[cluster]]<-p;s
}
ann_commit <- function(s,cluster,proposal_id,plausibility,decision,user_note) {
  ann_need(s,TRUE)
  p<-s$cell_annotation$proposals[[cluster]]
  if(is.null(p)||!identical(p$proposal_id,proposal_id)||p$status!="pending_context_review") stop("Proposal is stale, missing, or already reviewed. Stage a fresh proposal.")
  if(!identical(as.integer(p$reference_epoch),as.integer(s$reference$epoch))) stop("New reference evidence arrived; inspect it and stage a fresh proposal.")
  if(!plausibility %in% c("expected","plausible","unexpected","uncertain","not_expected")) stop("Answer the experimental-context question before committing.")
  if(!decision %in% c("approve","approve_exception","hold","reject","unassigned")) stop("Invalid human review decision.")
  if(!nzchar(trimws(user_note))||nchar(user_note)>1500) stop("Record the researcher's reasoning in the study context.")
  applying<-decision %in% c("approve","approve_exception")
  if(applying && !p$eligible) stop("No qualifying marker support for this identity. Leave unassigned or gather evidence.")
  if(applying && plausibility %in% c("uncertain","not_expected")) stop("Uncertain or implausible identity must be held, rejected, or left unassigned.")
  if(decision=="approve"&&(plausibility=="unexpected"||p$requires_exception)) stop("This weak/conflicting/unexpected hypothesis requires explicit exception review or an unassigned label.")
  if(decision=="approve_exception" && plausibility=="unexpected" && nchar(trimws(user_note))<15) stop("Explain why the unexpected identity could still be biological and how you will validate it.")
  applied<-applying||decision=="unassigned"
  final_label<-if(decision=="unassigned") "Unassigned" else if(applying) p$cell_type else NULL
  final_state<-if(decision=="unassigned"||!applying||p$candidate_id=="unassigned") "none" else p$state
  review<-list(proposal=p,decision=decision,plausibility=plausibility,user_note=trimws(user_note),
    applied=applied,final_label=final_label,final_state=final_state,
    time=format(Sys.time(),tz="UTC",usetz=TRUE),revision=s$revision+1L)
  s$cell_annotation$reviews[[length(s$cell_annotation$reviews)+1L]]<-review
  s$cell_annotation$proposals[[cluster]]$status<-decision
  if(applied) {
    s$cell_annotation$active[[cluster]]<-review
    s<-annotate_cluster(s,cluster,final_label)
    cl<-as.character(s$object$seurat_clusters)
    s$object$annotation_state<-vapply(cl,function(k) {
      r<-s$cell_annotation$active[[k]];if(is.null(r)||r$final_state=="none") "Unassigned" else r$final_state
    },character(1),USE.NAMES=FALSE)
    s$object$annotation_status<-vapply(cl,function(k) {
      r<-s$cell_annotation$active[[k]];if(is.null(r)) "Unreviewed" else if(ref_review_due(s,k)) "Human review due: new reference evidence" else if(r$final_label=="Unassigned") "Reviewed unassigned" else "Human-reviewed provisional"
    },character(1),USE.NAMES=FALSE)
  }
  s
}
ann_ledger <- function(s) {
  ids<-ann_cluster_ids(s);if(!length(ids)) return(data.frame())
  do.call(rbind,lapply(ids,function(k) {
    r<-s$cell_annotation$active[[k]];p<-s$cell_annotation$proposals[[k]]
    x<-if(!is.null(s$cell_annotation$ranking)) s$cell_annotation$ranking$clusters[[k]] else NULL
    candidate<-if(is.null(x)) "" else if(x$suggested_candidate=="unassigned") "Unassigned" else ann_panels[[x$suggested_candidate]]$label
    data.frame(cluster=k,n_cells=sum(as.character(s$object$seurat_clusters)==k),
      suggested=candidate,pending_proposal=if(is.null(p)) "" else p$cell_type,
      proposal_status=if(is.null(p)) "none" else p$status,
      applied_label=if(is.null(r)) "" else r$final_label,applied_state=if(is.null(r)||r$final_state=="none") "" else r$final_state,
      reference_review_due=ref_review_due(s,k),context_answer=if(is.null(r)) "" else r$plausibility,review_decision=if(is.null(r)) "" else r$decision,stringsAsFactors=FALSE)
  }))
}
ann_agent_summary <- function(s) {
  a<-s$cell_annotation
  out<-list(kb_version=ann_kb$version,context=ann_context(s),ranked=!is.null(a$ranking),
    human_confirmation_required=TRUE,identity_and_state_separate=TRUE,
    limitations=ann_kb$limitations)
  if(at_least(s,"clustered")) {
    led<-ann_ledger(s);out$cluster_count<-nrow(led);out$clusters<-head(led,25)
    out$n_human_reviewed<-sum(nzchar(led$applied_label))
    out$pending_questions<-lapply(head(Filter(function(p)p$status=="pending_context_review",a$proposals),10),
      function(p) list(cluster=p$cluster,cell_type=p$cell_type,state=p$state,question=p$question,proposal_id=p$proposal_id))
  }
  out
}
