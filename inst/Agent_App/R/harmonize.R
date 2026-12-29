# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Harmonized final annotation: one label per cluster that merges WHAT the cells are (identity, from the
# consensus of every annotation and reference-mapping method plus the declared sort) with WHAT THEY ARE DOING
# (state, from the functional program that is enriched in the cluster relative to the other clusters).
#
# Rules (rule-based step, run locally; the AI review below may refine the result, a human approves it):
#  Identity
#   1. Each method's call is mapped to a coarse lineage (ann_lineage_of); the consensus lineage is the one most
#      methods agree with (a generic T call agrees with CD8/CD4/γδ T).
#   2. A finer label (e.g. a SingleR fine type or the agent's marker reading) is kept only if it is in the consensus
#      lineage AND discriminates: a label the same method gives to more than half of the clusters cannot tell clusters
#      apart, so the identity falls back to the lineage name (e.g. "CD8 T cell").
#   3. A declared sort (e.g. CD8 T-cell sorted) refines a generic T consensus to the sorted lineage, and is used
#      (low confidence) when no method resolved the cluster. A consensus outside the sort is kept but flagged.
#   4. "Unassigned" only when methods disagree on lineage with no majority (or nothing resolved and no sort).
#  State
#   5. The cluster's prioritized functional program (z >= 0.5 across clusters; UCell) is the state; a second
#      program with z >= 0.5 is added. Myeloid clusters with a TAM subtype use it. Relative enrichment is what
#      separates clusters of one lineage, which absolute calls (e.g. one scFlowGate state for every cluster) cannot.
#  Confidence: high = >= 3 methods, or >= 2 and >= 2/3 of the methods that resolved it; medium = 2 methods, or 1 that
#  agrees with the sort; low = sort only or 1 method. One step lower with a REVIEW / mixed-lineage / outside-sort flag.

harm_lineage_name <- c("CD8 T"="CD8 T cell","CD4 T"="CD4 T cell","gd T"="\u03b3\u03b4 T cell","Unconventional T"="Unconventional T cell (MAIT/NKT)",
  "T"="T cell","NK/ILC"="NK / ILC","B/plasma"="B / plasma cell","Myeloid"="Myeloid cell","Progenitor"="Progenitor cell",
  "Endothelial"="Endothelial cell","Stromal"="Stromal cell","Epithelial/tumour"="Epithelial / tumour cell","Other"="Other")

harm_sort_lineage <- function(s) {
  e <- tryCatch(s$cell_annotation$context$enrichment,error=function(e) NULL) %||% "unknown"
  l <- ann_lineage_of(gsub("_"," ",e)); if(l %in% c("Other","Unresolved")) NA_character_ else l
}
harm_parse_calls <- function(x) {
  if(is.null(x) || is.na(x) || !nzchar(x)) return(setNames(character(),character()))
  p <- strsplit(x,"; ",fixed=TRUE)[[1]]; nm <- sub(": .*$","",p); v <- sub("^[^:]*: ","",p)
  v <- sub(" \\([0-9]+%\\)$","",sub(" \\(outside sort.*\\)$","",v)); setNames(v,nm)
}
harm_short_program <- function(p) sub("\\s*\\(.*\\)$","",p)

# strict=TRUE (used by fast mode at other resolutions): a finer label also needs >= 2 methods agreeing on the lineage and must
# cover no more than half of the cells, because with fewer methods one method's broad call would otherwise pass as a finer label.
harmonize_annotation <- function(s,strict=FALSE) {
  need(s,"clustered")
  cons <- annotation_consensus(s); ks <- cons$cluster; sl <- harm_sort_lineage(s)
  calls <- lapply(setNames(cons$calls,ks),harm_parse_calls)
  # How many clusters each method gives each exact label (for the "discriminates" test).
  share <- list(); for(k in ks) for(m in names(calls[[k]])) {key <- paste(m,calls[[k]][[m]],sep="\r"); share[[key]] <- (share[[key]] %||% 0)+1}
  ncell <- setNames(cons$n_cells,ks); cshare <- list(); for(k in ks) for(m in names(calls[[k]])) {key <- paste(m,calls[[k]][[m]],sep="\r"); cshare[[key]] <- (cshare[[key]] %||% 0)+ncell[[k]]/sum(ncell)}
  nk <- length(ks); pg <- s$programs$table; tm <- s$tam$table
  sfg <- NULL; for(r in s$reference$runs) if(identical(r$method,"scFlowGate")) sfg <- r$provenance$cluster_qc
  rows <- lapply(seq_along(ks),function(i) {
    k <- ks[i]; cl <- calls[[k]]; lin <- ann_lineage_of(cl); res <- lin!="Unresolved"; nres <- sum(res)
    cand <- unique(lin[res]); sup <- vapply(cand,function(a) sum(vapply(lin[res],function(b) ann_lineage_agree(a,b),TRUE)),0)
    flags <- if(nzchar(cons$flags[i])) cons$flags[i] else character()
    best <- if(length(cand)) cand[order(-sup,-(cand!="T"))][1] else NA_character_; nsup <- if(length(cand)) max(sup) else 0
    split <- length(cand)>1 && nsup<2 && any(!vapply(cand,function(a) ann_lineage_agree(a,best),TRUE))
    basis <- character(); conf <- "low"
    if(is.na(best) || split) {
      if(!is.na(sl) && !split) {lineage <- sl; basis <- "no method resolved this cluster; declared sort"; conf <- "low"}
      else {lineage <- NA_character_; basis <- if(split) paste0("methods disagree on lineage (",paste(paste0(names(cl)[res],": ",cl[res]),collapse="; "),")") else "no method resolved this cluster"}
    } else {
      lineage <- best
      if(!is.na(sl) && best=="T" && sl %in% c("CD8 T","CD4 T","gd T","Unconventional T")) {lineage <- sl; basis <- "declared sort refines the generic T call"}
      agree <- names(cl)[res][vapply(lin[res],function(b) ann_lineage_agree(lineage,b),TRUE)]
      basis <- c(paste0(nsup,"/",nres," resolved methods agree (",paste(agree,collapse=", "),")"),basis)
      conf <- if(nsup>=3 || (nsup>=2 && nsup/nres>=2/3)) "high" else if(nsup>=2 || (!is.na(sl) && ann_lineage_agree(sl,lineage))) "medium" else "low"
      if(!is.na(sl) && !ann_lineage_agree(sl,lineage)) flags <- c(flags,paste0("lineage outside the declared sort (",harm_lineage_name[[sl]],"): possible contamination"))
    }
    # Identity: a discriminating finer label in the consensus lineage, else the lineage name.
    identity <- if(is.na(lineage)) "Unassigned" else harm_lineage_name[[lineage]] %||% lineage
    if(!is.na(lineage)) {
      # Marker-panel ranking is left out here: it is a heuristic panel match, and the state comes from the programs instead.
      pri <- c(grep("^Agent marker",names(cl),value=TRUE),"scFlowGate",grep("^scGate",names(cl),value=TRUE),grep("^SingleR",names(cl),value=TRUE),grep("^Azimuth",names(cl),value=TRUE))
      for(m in intersect(pri,names(cl))) {lab <- cl[[m]]; l2 <- ann_lineage_of(lab)
        if(l2==lineage || (lineage %in% c("CD8 T","CD4 T") && l2==lineage)) {
          ok <- if(isTRUE(strict)) nsup>=2 && ((cshare[[paste(m,lab,sep="\r")]] %||% 1) <= 0.5 || nk<3) else (share[[paste(m,lab,sep="\r")]] %||% 1) <= max(1,floor(nk/2)) || nk<3
          if(ok) {identity <- lab; basis <- c(basis,paste0("finer label from ",m)); break}}}
      if(identity==harm_lineage_name[[lineage]] && any(vapply(names(cl),function(m) (share[[paste(m,cl[[m]],sep="\r")]] %||% 0)>max(1,floor(nk/2)) && ann_lineage_of(cl[[m]])==lineage,TRUE)))
        basis <- c(basis,"finer calls were shared by most clusters, so they cannot separate them")
    }
    # State: relatively enriched functional program(s); TAM subtype for myeloid clusters.
    state <- ""; sbasis <- "no functional programs scored"; zt <- NA_real_
    if(!is.null(pg) && k %in% pg$cluster) {r <- pg[pg$cluster==k,][1,]; zt <- r$z_top
      p1 <- if(r$prioritized_program!="No dominant program") harm_short_program(r$prioritized_program) else ""
      p2 <- if(r$second_program!="No dominant program") harm_short_program(r$second_program) else ""
      state <- paste(c(p1,p2)[nzchar(c(p1,p2))],collapse=" + ")
      sbasis <- if(nzchar(p1)) paste0(r$prioritized_program," (z=",r$z_top,")",if(nzchar(p2)) paste0("; then ",r$second_program," (z=",r$z_second,")") else "") else "no program enriched (all z < 0.5)"}
    if(!is.null(tm) && k %in% tm$cluster && identical(lineage,"Myeloid")) {d <- tm$dominant_subtype[tm$cluster==k][1]
      if(!is.na(d) && d!="Mixed / unpolarized") {state <- paste(c(tam_short(d),state)[nzchar(c(tam_short(d),state))],collapse=" + "); sbasis <- paste0("TAM subtype ",d,"; ",sbasis)}}
    if(!is.null(sfg) && k %in% sfg$cluster && isTRUE(as.integer(sfg$n_cells[sfg$cluster==k][1])==as.integer(cons$n_cells[i]))) {q <- sfg[sfg$cluster==k,][1,]
      if(!identical(q$qc_status,"PASS")) {flags <- c(flags,paste0("scFlowGate ",q$qc_status)); if(conf=="high") conf <- "medium" else if(conf=="medium") conf <- "low"}}
    sx <- if(exists("sex_cluster_flag",mode="function")) sex_cluster_flag(s,k) else ""  # sex mismatch or mixture: evidence, confidence unchanged
    if(nzchar(sx)) flags <- c(flags,sx)
    if(any(grepl("outside",flags)) && conf=="high") conf <- "medium"
    flags <- unique(flags[!(flags %in% paste0("scFlowGate ",c("REVIEW","NOTE")) & vapply(flags,function(f) sum(startsWith(flags,f))>1,TRUE))])
    label <- if(identity=="Unassigned") "Unassigned" else if(nzchar(state) && !grepl(state,identity,fixed=TRUE)) paste0(identity," \u00b7 ",state) else identity
    data.frame(cluster=k,n_cells=cons$n_cells[i],harmonized_label=label,identity=identity,state=if(nzchar(state)) state else "no distinct program",
      confidence=conf,identity_basis=paste(basis,collapse="; "),state_basis=sbasis,flags=paste(unique(flags),collapse="; "),
      method_calls=cons$calls[i],stringsAsFactors=FALSE)
  })
  tab <- do.call(rbind,rows)
  s$cell_annotation$harmonized <- list(rules=tab,final=NULL,source="rule-based",time=format(Sys.time(),tz="UTC",usetz=TRUE))
  harm_write(s)
}

# Current harmonized table: the AI-reviewed one if it exists, else the rule-based one.
harm_current <- function(s) {h <- s$cell_annotation$harmonized; if(is.null(h)) return(NULL); h$final %||% h$rules}
harm_write <- function(s) {
  h <- harm_current(s); if(is.null(h)) return(s); cl <- as.character(s$object$seurat_clusters); j <- match(cl,h$cluster)
  s$object$harmonized_label <- h$harmonized_label[j]; s$object$harmonized_identity <- h$identity[j]
  s$object$harmonized_state <- h$state[j]; s$object$harmonized_confidence <- h$confidence[j]
  prog_write_final(s)
}

# AI review: one model request sees the rule-based table, the context and each cluster's top markers (aggregates only),
# and may refine names or states with a reason. It may not leave a cluster unassigned if two methods agree on a lineage.
ann_ai_harmonize <- function(s,config=agent_config(),send=getOption("berlin.send",post_api)) {
  if(is.null(s$cell_annotation$harmonized)) s <- harmonize_annotation(s)
  h <- s$cell_annotation$harmonized$rules; tabs <- tryCatch(ann_marker_tables(s,12),error=function(e) list())
  packet <- lapply(seq_len(nrow(h)),function(i) {k <- h$cluster[i]; u <- tabs[[k]]$upregulated
    c(as.list(h[i,c("cluster","n_cells","harmonized_label","identity","state","confidence","identity_basis","state_basis","flags","method_calls")]),
      list(top_markers=if(is.null(u)) "" else paste0(u$gene," (",u$log2FC,"; ",u$pct_in,"%)",collapse=", ")))})
  sys <- paste("You harmonize single-cell cluster annotations. Each cluster has a rule-based label = identity (consensus of annotation and",
    "reference-mapping methods plus the declared sort) + state (functional program enriched relative to the other clusters). Keep the rule-based",
    "label unless the markers clearly support a more precise identity or state, or contradict it. Rules: never return 'Unassigned' when at least",
    "two methods or the declared sort agree on a lineage: use the lineage name instead; use 'Unassigned' only when methods disagree on lineage",
    "and the markers do not settle it. Names: '<identity> \u00b7 <state>' (e.g. 'CD8 T cell \u00b7 Stem-like (Tcf7+)'), at most 80 characters;",
    "different clusters should get different labels when their evidence differs. Cite the markers you used. JSON only.")
  usr <- paste0("STUDY CONTEXT\n",ann_context_text(s),"\n\nCLUSTERS\n",jsonlite::toJSON(packet,auto_unbox=TRUE),
    "\n\nReturn {\"clusters\":[{\"cluster\":\"0\",\"harmonized_label\":\"...\",\"identity\":\"...\",\"state\":\"...\",\"confidence\":\"high|medium|low\",",
    "\"changed\":\"yes|no\",\"key_markers\":[\"genes\"],\"reason\":\"at most 35 words\"}]} for EVERY cluster.")
  j <- llm_json(s,sys,usr,config,send,"harmonized annotation")
  ai <- ann_agent_rows(j$clusters,h$cluster,c("harmonized_label","identity","state","confidence","changed","key_markers","reason"))
  fin <- h; fin$ai_changed <- "no"; fin$ai_reason <- ""; fin$key_markers <- ""
  for(i in seq_len(nrow(fin))) {a <- ai[ai$cluster==fin$cluster[i],][1,]
    lab <- trimws(as.character(a$harmonized_label %||% "")); if(is.na(lab) || !nzchar(lab)) next
    rule_ok <- fin$identity[i]!="Unassigned"
    if(grepl("^unassigned",tolower(lab)) && rule_ok) {fin$identity_basis[i] <- paste0(fin$identity_basis[i],"; AI suggested Unassigned (",a$reason,") - kept the rule-based label"); next}
    fin$harmonized_label[i] <- substr(lab,1,100)
    for(f in c("identity","state","confidence")) {v <- as.character(a[[f]] %||% ""); if(!is.na(v) && nzchar(v)) fin[[f]][i] <- substr(v,1,100)}
    fin$ai_changed[i] <- tolower(as.character(a$changed %||% "no")); fin$ai_reason[i] <- as.character(a$reason %||% "")
    fin$key_markers[i] <- paste(unlist(a$key_markers %||% ""),collapse=",")}
  s$cell_annotation$harmonized$final <- fin; s$cell_annotation$harmonized$source <- paste("AI-reviewed",config$model %||% "")
  harm_write(s)
}

# Stage the harmonized labels as proposals for human review (custom labels with measured supporting markers).
ann_stage_harmonized <- function(s) {
  h <- harm_current(s); if(is.null(h)) stop("Run harmonize_annotation first.")
  staged <- 0L; failed <- character(); withdrawn <- character()
  for(i in seq_len(nrow(h))) {k <- h$cluster[i]; lab <- h$harmonized_label[i]
    km <- if("key_markers" %in% names(h)) h$key_markers[i] else ""; g <- ann_support_genes(s,k,strsplit(as.character(km),",")[[1]])
    why <- substr(paste0("Harmonized annotation (",s$cell_annotation$harmonized$source,", confidence ",h$confidence[i],"). Identity: ",h$identity_basis[i],
      ". State: ",h$state_basis[i],if(nzchar(h$flags[i])) paste0(". Flags: ",h$flags[i]) else "",
      if("ai_reason" %in% names(h) && nzchar(h$ai_reason[i])) paste0(". AI: ",h$ai_reason[i]) else ""),1,1500)
    z <- tryCatch(if(identical(lab,"Unassigned")) ann_propose(s,k,"unassigned",rationale=why) else
      ann_propose(s,k,"custom",label=substr(lab,1,100),support_genes=paste(head(g,8),collapse=","),rationale=why),
      error=function(e) {m <- conditionMessage(e); if(grepl("at least two measured positive DE",m)) m <- "fewer than two marker genes pass the positive-DE test, so it cannot be staged as a named label; review it in section 3"
        failed <<- c(failed,paste0(k,": ",m));NULL})
    if(!is.null(z)) {s <- z; staged <- staged+1L} else {
      # A pending proposal from an earlier step would otherwise be shown instead of the harmonized label; withdraw it (approved labels are kept).
      p <- s$cell_annotation$proposals[[k]]
      if(!is.null(p) && identical(p$status,"pending_context_review") && !identical(p$cell_type,lab)) {s$cell_annotation$proposals[[k]] <- NULL
        withdrawn <- c(withdrawn,paste0(k," (",p$cell_type,")"))}}}
  s$cell_annotation$harmonized$withdrawn <- withdrawn
  s$cell_annotation$harmonized$staged <- staged; s$cell_annotation$harmonized$stage_errors <- failed
  s
}
# Supporting genes a proposal can cite: preferred genes first, then the cluster's top markers, keeping only those that pass
# the annotation's positive-DE test (log2FC >= 0.25, adjusted p <= 0.05, detected in >= 10% and 5 points more than elsewhere).
ann_support_genes <- function(s,k,preferred=character(),n=6) {
  up <- tryCatch(ann_marker_tables(s,40)[[k]]$upregulated$gene,error=function(e) character()) %||% character()
  cand <- unique(c(trimws(preferred[nzchar(trimws(preferred))]),up)); if(!length(cand)) return(character())
  e <- tryCatch(ann_evidence(s,k,head(cand,60)),error=function(e) NULL); if(is.null(e) || !nrow(e)) return(character())
  head(e$gene[e$positive_DE],n)
}
harm_summary <- function(s) {h <- harm_current(s); if(is.null(h)) return(NULL)
  list(source=s$cell_annotation$harmonized$source,clusters=h[,intersect(c("cluster","n_cells","harmonized_label","identity","state","confidence","identity_basis","state_basis","flags","ai_reason"),names(h))],
    gene_evidence=if(!is.null(s$cell_annotation$harmonized$gene_evidence)) s$cell_annotation$harmonized$gene_evidence$summary else "not drawn",
    rules="Identity = consensus lineage across methods (+ declared sort); finer label only if it separates clusters; state = functional program enriched vs other clusters. Proposals until a human approves.")}

# ---- Genes that support each cluster's harmonized label ----
# Identity genes: the lineage gene set(s) of each cluster's identity (e.g. CD8 T cells + T cells (pan)); expected in
# every cluster of that lineage, and they agree when detected in >= 25% of the cluster's cells.
# State genes: for each program in a cluster's state, the n genes of that program's set that are most enriched in the
# clusters carrying it; they agree when z >= 0.5 across clusters (relative enrichment) and detected in >= 10%.
# Marker genes: up to 2 key markers per cluster from the AI review; agree under the same rule as state genes.
harm_identity_sets <- list("CD8 T"=c("CD8 T cells","T cells (pan)"),"CD4 T"=c("CD4 T cells","T cells (pan)"),"T"="T cells (pan)",
  "gd T"=c("Gamma-delta T cells","T cells (pan)"),"Unconventional T"="T cells (pan)","NK/ILC"=c("NK cells","ILCs"),"B/plasma"=c("B cells","Plasma cells"),
  "Myeloid"=c("Classical monocytes","Macrophages"),"Endothelial"="Endothelial","Stromal"="Fibroblasts","Epithelial/tumour"="Epithelial")

# Split view: the same genes per cluster x group (e.g. KO vs WT). z is computed across all cluster x group rows of a gene,
# and the same agreement rule is applied per row, so a label supported in one genotype but not the other shows up.
harm_split_compute <- function(s,genes,field,min_cells=10) {
  a <- expr_assay(s); x <- SeuratObject::LayerData(s$object,assay=a,layer="data"); c <- if(a=="RNA") get_counts(s) else SeuratObject::LayerData(s$object,assay=a,layer="counts")
  cl <- as.character(s$object$seurat_clusters); g <- as.character(s$object[[field]][,1]); out <- list()
  for(k in sort(unique(cl))) for(v in sort(unique(g[!is.na(g)]))) {j <- which(cl==k & g==v); if(!length(j)) next
    out[[length(out)+1]] <- data.frame(cluster=k,group=v,n_cells=length(j),gene=genes,
      mean_log=if(length(j)>=min_cells) as.numeric(Matrix::rowMeans(x[genes,j,drop=FALSE])) else NA_real_,
      detected_pct=if(length(j)>=min_cells) 100*as.numeric(Matrix::rowMeans(c[genes,j,drop=FALSE]>0)) else NA_real_,stringsAsFactors=FALSE)}
  d <- do.call(rbind,out)
  d$z <- ave(d$mean_log,d$gene,FUN=function(v) {ok<-is.finite(v); r<-rep(NA_real_,length(v)); if(sum(ok)>1 && sd(v[ok])>0) r[ok]<-(v[ok]-mean(v[ok]))/sd(v[ok]) else r[ok]<-0; r})
  d
}
harm_split_choices <- function(s) {
  f <- tryCatch(expr_group_fields(s),error=function(e) character()); f <- f[vapply(f,function(k) length(unique(s$object[[k]][,1]))<=6,TRUE)]
  d <- s$condition$design$condition_field; if(length(d) && !is.na(d) && d %in% names(s$object[[]])) f <- unique(c(d,f)); f
}

harm_gene_evidence <- function(s,n_per_program=3,split="none") {
  need(s,"clustered"); if(is.null(s$cell_annotation$harmonized)) s <- harmonize_annotation(s)
  h <- harm_current(s); ks <- h$cluster; sp <- lineage_species(s); u <- expr_genes(s)
  kb <- function(g) {r <- lineage_kb[lineage_kb$group==g,][1,]; if(is.na(r$group)) character() else gene_resolve(trimws(strsplit(r[[sp]],";",fixed=TRUE)[[1]]),u)}
  blocks <- list()                                                    # each: block, gene, expected clusters, kind
  add <- function(block,genes,exp,kind) for(g in genes) blocks[[length(blocks)+1]] <<- list(block=block,gene=g,expected=exp,kind=kind)
  lin <- ann_lineage_of(h$identity)
  for(l in unique(lin[lin %in% names(harm_identity_sets)])) {
    exp <- ks[vapply(lin,function(b) ann_lineage_agree(l,b),TRUE)]
    for(g in harm_identity_sets[[l]]) add(paste0("Identity: ",g),head(kb(g),5),exp,"identity")}
  # Per-cluster gene means to pick the most enriched program genes.
  pg <- s$programs; cand <- if(!is.null(pg)) unique(unlist(pg$genes)) else character()
  km <- if("key_markers" %in% names(h)) unique(unlist(lapply(h$key_markers,function(x) trimws(strsplit(as.character(x),",")[[1]])))) else character()
  km <- gene_resolve(km[nzchar(km)],u)
  base <- if(length(c(cand,km))) be_dot_compute(s,unique(c(cand,km))) else NULL
  zt <- function(d) {if(is.null(d)||!nrow(d)) return(d); d$z <- ave(d$mean_log,d$gene,FUN=function(v) if(sd(v)>0) (v-mean(v))/sd(v) else 0*v); d}
  base <- zt(base)
  if(!is.null(pg)) {
    short <- setNames(names(pg$labels),harm_short_program(unname(pg$labels)))   # short name -> column
    st <- lapply(setNames(h$state,ks),function(x) trimws(strsplit(x," + ",fixed=TRUE)[[1]]))
    for(p in unique(unlist(st))) {col <- short[p]; if(is.na(col)) next
      exp <- ks[vapply(st,function(x) p %in% x,TRUE)]; genes <- pg$genes[[col]] %||% character()
      d <- base[base$gene %in% genes & base$cluster %in% exp,,drop=FALSE]; if(!nrow(d)) next
      sc <- tapply(d$z+ifelse(d$detected_pct>=10,0,-5),d$gene,mean); add(p,head(names(sort(sc,decreasing=TRUE)),n_per_program),exp,"state")}}
  if(length(km)) for(i in seq_len(nrow(h))) {g <- gene_resolve(trimws(strsplit(as.character(h$key_markers[i]),",")[[1]]),u)
    g <- setdiff(head(g,2),vapply(blocks,function(b) b$gene,"")); if(length(g)) add("Key markers (AI)",g,h$cluster[i],"marker")}
  if(!length(blocks)) stop("No supporting genes found: score functional programs or harmonize the annotation first.")
  bl <- do.call(rbind,lapply(blocks,function(b) data.frame(block=b$block,gene=b$gene,kind=b$kind,expected=paste(b$expected,collapse=","),stringsAsFactors=FALSE)))
  bl <- bl[!duplicated(bl$gene),,drop=FALSE]; if(nrow(bl)>60) bl <- head(bl,60)
  d <- zt(be_dot_compute(s,bl$gene)); d <- merge(d,bl,by="gene")
  d$is_expected <- mapply(function(k,e) k %in% strsplit(e,",")[[1]],d$cluster,d$expected)
  d$agrees <- d$is_expected & ifelse(d$kind=="identity",d$detected_pct>=25,d$z>=0.5 & d$detected_pct>=10)
  d$evidence <- ifelse(!d$is_expected,"not expected",ifelse(d$agrees,"agrees with label","expected, not supported"))
  summ <- do.call(rbind,lapply(ks,function(k) {x <- d[d$cluster==k & d$is_expected,,drop=FALSE]
    f <- function(kind) {y <- x[x$kind==kind,,drop=FALSE]; if(!nrow(y)) "" else paste0(sum(y$agrees),"/",nrow(y))}
    data.frame(cluster=k,harmonized_label=h$harmonized_label[h$cluster==k],identity_genes=f("identity"),state_genes=f("state"),marker_genes=f("marker"),
      support=if(nrow(x)) round(mean(x$agrees),2) else NA_real_,agreeing=paste(x$gene[x$agrees],collapse=", "),
      not_supported=paste(x$gene[!x$agrees],collapse=", "),stringsAsFactors=FALSE)}))
  ev <- list(table=d,genes=bl,summary=summ,assay=expr_assay(s),n_per_program=n_per_program,split="none")
  if(!identical(split,"none")) {
    if(!split %in% names(s$object[[]])) stop(paste0("No such metadata column: ",split,"."))
    lv <- unique(as.character(s$object[[split]][,1])); lv <- lv[!is.na(lv)]
    if(length(lv)<2 || length(lv)>6) stop("Split needs a column with 2 to 6 groups (e.g. genotype or treatment).")
    ds <- merge(harm_split_compute(s,bl$gene,split),bl,by="gene")
    ds$is_expected <- mapply(function(k,e) k %in% strsplit(e,",")[[1]],ds$cluster,ds$expected)
    ds$agrees <- ds$is_expected & is.finite(ds$z) & ifelse(ds$kind=="identity",ds$detected_pct>=25,ds$z>=0.5 & ds$detected_pct>=10)
    ds$evidence <- ifelse(!is.finite(ds$mean_log),"too few cells",ifelse(!ds$is_expected,"not expected",ifelse(ds$agrees,"agrees with label","expected, not supported")))
    for(v in sort(lv)) summ[[paste0("support_",v)]] <- vapply(summ$cluster,function(k) {x <- ds[ds$cluster==k & ds$group==v & ds$is_expected & is.finite(ds$z),,drop=FALSE]
      if(!nrow(x)) NA_real_ else round(mean(x$agrees),2)},0)
    ev$summary <- summ; ev$split <- split; ev$split_table <- ds
    ev$groups <- if(!is.null(s$condition$design) && identical(s$condition$design$condition_field,split)) unique(c(s$condition$design$reference,s$condition$design$test,sort(lv))) else sort(lv)
  }
  s$cell_annotation$harmonized$gene_evidence <- ev
  s
}

# View options for the gene-evidence dot plots: genes as rows (flip) and a compact gene set. Defaults come from the last draw.
harm_dot_view <- function(s,flip=NULL,compact=NULL) {v <- s$cell_annotation$harmonized$gene_evidence$view %||% list()
  list(flip=if(is.null(flip)) v$flip %||% TRUE else isTRUE(flip),compact=if(is.null(compact)) v$compact %||% TRUE else isTRUE(compact))}
# Genes to show. Compact keeps the 2 most informative genes per identity panel (highest detection in the clusters it is expected for)
# and per program (highest z in its expected clusters), so each row tests a label.
harm_dot_genes <- function(z,compact=TRUE,k=2) {g <- z$genes; if(!compact) return(g)
  t <- z$table[z$table$is_expected,,drop=FALSE]
  score <- vapply(seq_len(nrow(g)),function(i) {x <- t[t$gene==g$gene[i] & t$block==g$block[i],,drop=FALSE]; if(!nrow(x)) return(-Inf)
    if(identical(g$kind[i],"identity")) mean(x$detected_pct) else max(x$z)},0)
  keep <- unlist(lapply(split(seq_len(nrow(g)),factor(g$block,levels=unique(g$block))),function(ix) ix[order(-score[ix])][seq_len(min(k,length(ix)))]))
  g[sort(keep),,drop=FALSE]}
# Short cluster labels: "3 · Proliferation + Effector-like"; the identity is named only where it differs from the most common one.
# Short program names for column headers (the full names label the row groups in the flipped plot).
harm_dot_abbrev <- c("Oxidative phosphorylation"="OxPhos","Tissue-resident memory"="TRM","Inflammatory signalling"="Inflammatory","Antigen presentation"="Antigen pres.",
  "Interferon response"="IFN response","Naive / central memory"="Naive / CM","Stemness / self-renewal"="Stemness","Hypoxia / glycolysis"="Hypoxia",
  "Early activation"="Early activation","Progenitor exhausted"="Progenitor exh.","Terminally exhausted"="Terminal exh.","Stress / heat shock"="Stress")
harm_dot_short <- function(x) {for(k in names(harm_dot_abbrev)) x <- gsub(k,harm_dot_abbrev[[k]],x,fixed=TRUE,ignore.case=FALSE); x}
harm_dot_labels <- function(h,ks,width=20,short=FALSE) {i <- h$identity[match(ks,h$cluster)]; st <- h$state[match(ks,h$cluster)]
  if(short) st <- gsub("\\s*\\([^)]*\\)","",harm_dot_short(st))
  modal <- names(sort(table(h$identity),decreasing=TRUE))[1]
  lab <- ifelse(is.na(i) | i==modal,paste0(ks," \u00b7 ",st),paste0(ks," \u00b7 ",i,": ",st))
  vapply(lab,function(x) paste(strwrap(x,width),collapse="\n"),"")}

harm_gene_dot_size <- function(s,split=FALSE,flip=NULL,compact=NULL) {z <- s$cell_annotation$harmonized$gene_evidence; if(is.null(z)) return(c(width=10,height=6))
  v <- harm_dot_view(s,flip,compact); g <- harm_dot_genes(z,v$compact); ngene <- nrow(g); nb <- length(unique(g$block))
  ng <- if(isTRUE(split) && !identical(z$split,"none")) length(z$groups) else 1; nc <- length(unique(z$table$cluster))
  if(v$flip) return(c(width=min(30,4.6+nc*(if(ng>1) .5*ng+.35 else 1.25)+2.2),height=min(40,1.9+.3*ngene+.06*nb)))
  c(width=min(30,4.5+0.26*ngene+0.15*nb+if(ng>1) 1.2 else 0),
    height=min(40,2.4+(0.36*ng+if(ng>1) 0.12 else 0)*nc))}

harm_dot_layers <- function(d,legend_title) list(
  ggplot2::geom_point(data=d[d$evidence=="not expected",],ggplot2::aes(size=detected_pct,fill=zc,colour=evidence),shape=21,stroke=.25),
  ggplot2::geom_point(data=d[d$evidence!="not expected",],ggplot2::aes(size=detected_pct,fill=zc,colour=evidence),shape=21,stroke=1.2),
  ggplot2::scale_fill_gradient2(low="#2166AC",mid="#F7F7F7",high="#B2182B",midpoint=0,limits=c(-2,2),name=legend_title),
  ggplot2::scale_colour_manual(values=c("agrees with label"="#111111","expected, not supported"="#E08A00","not expected"="#BFC5CA","too few cells"="#FFFFFF"),drop=TRUE,name="Gene vs. label"),
  ggplot2::scale_size_area(max_size=7.5,name="% detected",limits=c(0,100),breaks=c(25,50,75,100)),
  ggplot2::guides(colour=ggplot2::guide_legend(override.aes=list(size=4.5,stroke=1.3,fill="white"),order=1),size=ggplot2::guide_legend(order=2),fill=ggplot2::guide_colourbar(order=3)))
harm_dot_theme <- function(base=13) ggplot2::theme_minimal(base_size=base)+ggplot2::theme(
  panel.grid.major=ggplot2::element_line(colour="#EEF1F3"),panel.border=ggplot2::element_rect(colour="#D5DCE0",fill=NA),
  plot.title=ggplot2::element_text(face="bold"),plot.subtitle=ggplot2::element_text(size=base*.72,colour="#4B5563"),legend.position="right",
  strip.placement="outside",legend.title=ggplot2::element_text(size=base*.8),legend.text=ggplot2::element_text(size=base*.75))

harm_gene_dotplot_split <- function(s,flip=NULL,compact=NULL) {
  z <- s$cell_annotation$harmonized$gene_evidence; if(is.null(z) || identical(z$split,"none")) stop("Draw the gene evidence with a split first.")
  v <- harm_dot_view(s,flip,compact); g <- harm_dot_genes(z,v$compact)
  d <- z$split_table; d <- d[paste(d$gene,d$block) %in% paste(g$gene,g$block),,drop=FALSE]
  h <- harm_current(s); ks <- h$cluster[order(suppressWarnings(as.numeric(h$cluster)),h$cluster)]; lab <- harm_dot_labels(h,ks,if(v$flip) 12 else 34,short=v$flip)
  d$row <- factor(lab[match(d$cluster,ks)],levels=lab)
  d$block <- factor(d$block,levels=unique(g$block)); d$zc <- pmax(-2,pmin(2,d$z))
  d$evidence <- factor(d$evidence,levels=c("agrees with label","expected, not supported","not expected","too few cells"))
  d <- d[is.finite(d$mean_log),]
  sub <- paste0(expr_assay_label(z$assay),". One column (or row) per ",z$split," group; rings as in the pooled plot; groups with < 10 cells in a cluster are left out.",
    if(v$compact) " Showing the 2 most informative genes per identity and program." else "")
  ttl <- paste0("Genes supporting each cluster's label, split by ",z$split)
  if(v$flip) {
    d$group <- factor(d$group,levels=z$groups); d$gene <- factor(d$gene,levels=rev(unique(g$gene)))
    return(ggplot2::ggplot(d,ggplot2::aes(group,gene))+harm_dot_layers(d,"Mean expression\n(z across clusters\nand groups)")+
      ggplot2::facet_grid(block~row,scales="free",space="free",switch="y",labeller=ggplot2::labeller(block=ggplot2::label_wrap_gen(20)))+
      ggplot2::labs(x=NULL,y=NULL,title=ttl,subtitle=sub)+harm_dot_theme(13)+
      ggplot2::theme(axis.text.y=ggplot2::element_text(face="italic",size=11),axis.text.x=ggplot2::element_text(size=10,angle=90,vjust=.5,hjust=1),
        strip.text.x=ggplot2::element_text(face="bold",size=10,lineheight=.9,vjust=0),strip.text.y.left=ggplot2::element_text(angle=0,hjust=1,face="bold",size=10),
        panel.spacing.x=grid::unit(3,"pt"),panel.spacing.y=grid::unit(2,"pt")))
  }
  d$group <- factor(d$group,levels=rev(z$groups)); d$gene <- factor(d$gene,levels=unique(g$gene))
  ggplot2::ggplot(d,ggplot2::aes(gene,group))+harm_dot_layers(d,"Mean expression\n(z across clusters\nand groups)")+
    ggplot2::facet_grid(row~block,scales="free",space="free",switch="y",labeller=ggplot2::labeller(block=ggplot2::label_wrap_gen(11)))+
    ggplot2::labs(x=NULL,y=NULL,title=ttl,subtitle=sub)+harm_dot_theme(12)+
    ggplot2::theme(axis.text.x=ggplot2::element_text(angle=90,hjust=1,vjust=.5,face="italic"),strip.text.x=ggplot2::element_text(face="bold",size=8.5,lineheight=.9),
      strip.text.y.left=ggplot2::element_text(angle=0,hjust=1,size=9.5),panel.spacing.y=grid::unit(2,"pt"))
}

harm_gene_dotplot <- function(s,flip=NULL,compact=NULL) {
  z <- s$cell_annotation$harmonized$gene_evidence; if(is.null(z)) stop("Draw the gene evidence first.")
  v <- harm_dot_view(s,flip,compact); g <- harm_dot_genes(z,v$compact)
  d <- z$table; d <- d[paste(d$gene,d$block) %in% paste(g$gene,g$block),,drop=FALSE]
  h <- harm_current(s); ks <- h$cluster[order(suppressWarnings(as.numeric(h$cluster)),h$cluster)]; lab <- harm_dot_labels(h,ks,if(v$flip) 13 else 40,short=v$flip)
  d$block <- factor(d$block,levels=unique(g$block)); d$zc <- pmax(-2,pmin(2,d$z))
  d$evidence <- factor(d$evidence,levels=c("agrees with label","expected, not supported","not expected"))
  sub <- paste0(expr_assay_label(z$assay),". Black ring: expected for that cluster's label and supported; orange ring: expected but not supported.",
    if(v$compact) " Showing the 2 most informative genes per identity and program." else "")
  if(v$flip) {
    d$col <- factor(lab[match(d$cluster,ks)],levels=lab); d$gene <- factor(d$gene,levels=rev(unique(g$gene)))
    return(ggplot2::ggplot(d,ggplot2::aes(col,gene))+harm_dot_layers(d,"Mean expression\n(z across clusters)")+
      ggplot2::facet_grid(block~.,scales="free_y",space="free_y",switch="y",labeller=ggplot2::labeller(block=ggplot2::label_wrap_gen(20)))+
      ggplot2::scale_x_discrete(position="top")+
      ggplot2::labs(x=NULL,y=NULL,title="Genes supporting each cluster's harmonized label",subtitle=sub)+harm_dot_theme(13)+
      ggplot2::theme(axis.text.y=ggplot2::element_text(face="italic",size=11.5),axis.text.x.top=ggplot2::element_text(size=10,lineheight=.9,vjust=0,face="bold"),
        strip.text.y.left=ggplot2::element_text(angle=0,hjust=1,face="bold",size=10.5),panel.spacing.y=grid::unit(3,"pt")))
  }
  d$row <- factor(lab[match(d$cluster,ks)],levels=rev(lab)); d$gene <- factor(d$gene,levels=unique(g$gene))
  ggplot2::ggplot(d,ggplot2::aes(gene,row))+harm_dot_layers(d,"Mean expression\n(z across clusters)")+
    ggplot2::facet_grid(.~block,scales="free_x",space="free_x",labeller=ggplot2::label_wrap_gen(11))+
    ggplot2::labs(x=NULL,y=NULL,title="Genes supporting each cluster's harmonized label",subtitle=sub)+harm_dot_theme(12)+
    ggplot2::theme(axis.text.x=ggplot2::element_text(angle=90,hjust=1,vjust=.5,face="italic"),strip.text=ggplot2::element_text(face="bold",size=8.5,angle=0,lineheight=.9))
}
