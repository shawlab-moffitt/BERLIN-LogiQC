# Model-based annotation steps. Only aggregate evidence leaves the computer: per-cluster marker gene tables
# (gene, log2FC, % detected), method calls per cluster and the study context. Every request passes model_guard_check.
#
# 1. Agent marker reading: the model reads each cluster's upregulated gene table and names the most likely cell type
#    and state. Stored as an annotation method ("Agent marker reading"), so it joins the consensus with the others.
# 2. Final consolidation, one of:
#    - single agent: one tool-using agent reviews the consensus and proposes identities (app.R);
#    - three-agent debate: a marker biologist, a reference-mapping analyst and a skeptical reviewer each label every
#      cluster independently, then see each other's labels and revise; a chair writes the final table. A label needs
#      at least two panelists behind it, else the cluster is proposed as Unassigned.
#    Final labels are staged as proposals; approval stays with the researcher.

llm_text <- function(r,style) if(style=="responses") paste(unlist(lapply(Filter(function(o) identical(o$type,"message"),r$output),function(o)
  lapply(Filter(function(y) identical(y$type,"output_text"),o$content),function(y) y$text)),use.names=FALSE),collapse="\n") else r$choices[[1]]$message$content

# One JSON request/answer. `send` is post_api in the app; tests pass a mock.
llm_json <- function(s,system,user,config=agent_config(),send=getOption("berlin.send",post_api),label="model request") {
  body <- if(config$style=="responses") list(model=config$model,instructions=system,input=list(list(role="user",content=user)))
          else list(model=config$model,messages=list(list(role="system",content=system),list(role="user",content=user)))
  bad <- model_guard_check(body,s)
  if(length(bad)) stop("Withheld: the ",label," contained data that must not leave this computer (",paste(bad,collapse="; "),").")
  if(exists("live_log",mode="function")) live_log("llm_json",label=label,chars=nchar(user))
  ctx_parse_json(llm_text(send(config,body),config$style))
}

# Short study context for prompts (no identifiers).
ann_context_text <- function(s) {
  c <- s$playbook$context; a <- tryCatch(ann_context(s),error=function(e) list())
  d <- s$condition$design
  parts <- c(paste0("Species: ",tryCatch(ann_species(s),error=function(e) c$species)),if(nzchar(c$tissue %||% "")) paste0("Tissue: ",c$tissue),
    if(!is.null(a$specimen)) paste0("Specimen: ",a$specimen),if(!is.null(a$enrichment) && !a$enrichment %in% c("unknown","")) paste0("Sorted / enriched population before capture: ",a$enrichment),
    if(nzchar(c$expected_cell_types %||% "")) paste0("Expected cell types: ",c$expected_cell_types),if(nzchar(c$question %||% "")) paste0("Question: ",c$question),
    if(!is.null(d) && nzchar(d$descriptions)) paste0("Groups: ",d$descriptions))
  paste(parts,collapse="\n")
}

ann_marker_tables <- function(s,n_genes=20) {
  m <- s$markers; if(is.null(m) || !nrow(m)) stop("Run find_markers first: the agent reads each cluster's upregulated gene table.")
  fc <- intersect(c("avg_log2FC","avg_logFC"),names(m))[1]; m <- rank_markers(m,fc)
  ks <- ann_cluster_ids(s); n <- table(as.character(s$object$seurat_clusters))
  lapply(setNames(ks,ks),function(k) {z<-m[as.character(m$cluster)==k,,drop=FALSE]; z<-head(z,n_genes)
    list(cluster=k,cells=as.integer(n[[k]]),upregulated=data.frame(gene=as.character(z$gene),log2FC=round(z[[fc]],2),pct_in=round(100*z$pct.1),pct_out=round(100*z$pct.2)))})
}

ann_conf_score <- function(x) {v <- unname(c(high=3,medium=2,low=1)[tolower(x %||% "low")]); if(!length(v) || is.na(v)) 1 else v}

ann_agent_markers <- function(s,n_genes=20,config=agent_config(),send=getOption("berlin.send",post_api)) {
  need(s,"clustered"); tabs <- ann_marker_tables(s,n_genes)
  sys <- paste("You are an expert single-cell biologist. You annotate clusters from their upregulated marker genes and the study context.",
    "Name the most specific cell type the markers support, and a cell state when markers show one (e.g. progenitor exhausted, proliferating, interferon-responding).",
    "Respect the study context: in a sorted population, other lineages are likely contaminants or doublets and must be flagged. Say 'Unresolved' when markers are uninformative",
    "(e.g. mostly ribosomal, mitochondrial or stress genes). Answer with JSON only.")
  user <- paste0("STUDY CONTEXT\n",ann_context_text(s),"\n\nUPREGULATED GENES PER CLUSTER (cluster vs all other cells, adjusted p < 0.05, detected in >= 25% of the cluster, ranked by log2FC x detection difference; log2FC, % of cluster cells detecting, % of other cells)\n",
    jsonlite::toJSON(unname(tabs),auto_unbox=TRUE,dataframe="rows"),
    "\n\nReturn {\"clusters\":[{\"cluster\":\"0\",\"cell_type\":\"...\",\"state\":\"... or none\",\"lineage\":\"...\",\"confidence\":\"high|medium|low\",",
    "\"key_markers\":[\"up to 6 genes from its table\"],\"rationale\":\"at most 40 words\"}]} with one entry for EVERY cluster.")
  j <- llm_json(s,sys,user,config,send,"marker reading request")
  rows <- ann_agent_rows(j$clusters,names(tabs),c("cell_type","state","lineage","confidence","key_markers","rationale"))
  lab <- ifelse(tolower(rows$cell_type) %in% c("unresolved","unknown",""),"",ifelse(tolower(rows$state) %in% c("none","","na"),rows$cell_type,paste0(rows$cell_type," (",rows$state,")")))
  pred <- data.frame(unit=rows$cluster,cluster=rows$cluster,raw_label=rows$cell_type,label=lab,score=vapply(rows$confidence,ann_conf_score,0),auxiliary=NA_real_,scored=TRUE,stringsAsFactors=FALSE)
  s <- ref_store(s,"agent_markers","Agent marker reading","markers",pred,"cluster",
    list(score_type="Model confidence (3 high, 2 medium, 1 low)",context_fit="Model reading of marker genes with the study context",model=config$model,table=rows,genes_per_cluster=n_genes))
  s$cell_annotation$agent_markers <- list(table=rows,model=config$model,time=format(Sys.time(),tz="UTC",usetz=TRUE))
  s
}

# Rows for every expected cluster from a model's list (missing clusters become Unresolved).
ann_agent_rows <- function(lst,ks,fields) {
  ids <- vapply(lst %||% list(),function(x) as.character(x$cluster %||% ""),"")
  do.call(rbind,lapply(ks,function(k) {x <- lst[[match(k,ids)]] %||% list()
    v <- lapply(fields,function(f) {y<-x[[f]]; if(is.null(y)||!length(y)) "" else substr(paste(unlist(y),collapse=", "),1,400)})
    d <- data.frame(cluster=k,v,stringsAsFactors=FALSE); names(d) <- c("cluster",fields)
    if(is.null(x$cluster)) d[[fields[1]]] <- "Unresolved"; d}))
}

# ---- three-agent debate ----
ann_panelists <- list(
  marker=list(name="Marker biologist",brief=paste("You judge identities from the marker genes and known biology of this tissue and sorted population.",
    "Name precise states (e.g. progenitor vs terminally exhausted CD8 T, proliferating) when the markers support them.")),
  reference=list(name="Reference-mapping analyst",brief=paste("You judge identities from agreement among the annotation methods (scGate, SingleR, scFlowGate, Azimuth,",
    "marker-panel ranking, agent marker reading), weighing their percentages and flags. Prefer labels that several independent methods support.")),
  skeptic=list(name="Skeptical reviewer",brief=paste("You look for reasons a label could be wrong: mixed lineage markers (doublets), low-quality signatures (ribosomal,",
    "mitochondrial, stress genes), contamination or labels outside the sorted population, and clusters that differ from a neighbour only by degree.",
    "Propose 'Unassigned' when the evidence is weak, but accept a label the evidence clearly supports.")))

ann_debate_packet <- function(s,n_genes=12) {
  tabs <- ann_marker_tables(s,n_genes); cons <- tryCatch(annotation_consensus(s),error=function(e) NULL)
  lapply(names(tabs),function(k) {cr <- if(!is.null(cons)) cons[cons$cluster==k,][1,] else NULL
    list(cluster=k,cells=tabs[[k]]$cells,top_markers=paste0(tabs[[k]]$upregulated$gene," (",tabs[[k]]$upregulated$log2FC,"; ",tabs[[k]]$upregulated$pct_in,"%)",collapse=", "),
      method_calls=if(is.null(cr)) "" else cr$calls,consensus_lineage=if(is.null(cr)) "" else cr$consensus_lineage,
      method_agreement=if(is.null(cr)) "" else cr$agreement,flags=if(is.null(cr)) "" else cr$flags,
      harmonized_label=tryCatch({h<-harm_current(s); if(is.null(h)) "" else paste0(h$harmonized_label[h$cluster==k]," (",h$confidence[h$cluster==k],"; ",h$identity_basis[h$cluster==k],")")},error=function(e) ""),
      functional_program=if(!is.null(s$programs)) paste(s$programs$table[s$programs$table$cluster==k,c("prioritized_program","second_program")],collapse=", then ") else "")})
}

ann_debate_format <- paste0("Return {\"clusters\":[{\"cluster\":\"0\",\"label\":\"cell type (state)\",\"lineage\":\"...\",\"confidence\":\"high|medium|low\",",
  "\"argument\":\"at most 40 words: the evidence for your label and against the main alternative\"}]} with one entry for EVERY cluster. JSON only.")

ann_debate <- function(s,config=agent_config(),send=getOption("berlin.send",post_api),on_progress=function(msg) NULL) {
  need(s,"clustered"); packet <- ann_debate_packet(s); ks <- vapply(packet,function(x) x$cluster,"")
  base <- paste0("STUDY CONTEXT\n",ann_context_text(s),"\n\nEVIDENCE PER CLUSTER (top upregulated markers with log2FC and % detected; calls from each annotation method; consensus lineage; flags)\n",
    jsonlite::toJSON(packet,auto_unbox=TRUE))
  rules <- " You are one of three panelists annotating single-cell clusters; a chair will consolidate. Be concise and evidence-based."
  r1 <- list(); r2 <- list()
  for(p in names(ann_panelists)) {on_progress(paste("Debate round 1:",ann_panelists[[p]]$name))
    j <- llm_json(s,paste0(ann_panelists[[p]]$brief,rules),paste0(base,"\n\nGive your independent label for every cluster. ",ann_debate_format),config,send,paste("debate round 1,",p))
    r1[[p]] <- ann_agent_rows(j$clusters,ks,c("label","lineage","confidence","argument"))}
  view <- function(rs,skip) jsonlite::toJSON(lapply(setdiff(names(rs),skip),function(p) list(panelist=ann_panelists[[p]]$name,labels=rs[[p]])),auto_unbox=TRUE,dataframe="rows")
  for(p in names(ann_panelists)) {on_progress(paste("Debate round 2:",ann_panelists[[p]]$name))
    j <- llm_json(s,paste0(ann_panelists[[p]]$brief,rules),paste0(base,"\n\nYOUR ROUND 1 LABELS\n",jsonlite::toJSON(r1[[p]],dataframe="rows"),
      "\n\nTHE OTHER PANELISTS' ROUND 1 LABELS\n",view(r1,p),
      "\n\nReconsider every cluster where you disagree: keep your label if the evidence supports it, otherwise change it. In 'argument', answer the strongest opposing point. ",ann_debate_format),
      config,send,paste("debate round 2,",p))
    r2[[p]] <- ann_agent_rows(j$clusters,ks,c("label","lineage","confidence","argument"))}
  on_progress("Debate: chair consolidates")
  chair <- tryCatch({
    j <- llm_json(s,paste("You chair a panel of three single-cell annotators and write the final annotation. Identity: the lineage that at least two panelists",
      "support (wording may differ); if they agree on lineage but not on the finer type, give the lineage name (e.g. 'CD8 T cell'), not 'Unassigned'.",
      "'Unassigned' only when panelists disagree on lineage. Add the state (functional program) that at least two panelists support, as",
      "'<identity> \u00b7 <state>'; the harmonized_label in the evidence is a good default. JSON only."),
      paste0(base,"\n\nFINAL-ROUND LABELS\n",view(r2,character()),
        "\n\nReturn {\"clusters\":[{\"cluster\":\"0\",\"final_label\":\"...\",\"lineage\":\"...\",\"agreement\":\"3/3|2/3|split\",\"key_markers\":[\"genes\"],",
        "\"justification\":\"at most 40 words, including any dissent\"}]} for EVERY cluster."),config,send,"debate chair")
    ann_agent_rows(j$clusters,ks,c("final_label","lineage","agreement","key_markers","justification"))},error=function(e) NULL)
  final <- if(!is.null(chair)) chair else ann_debate_vote(r2,ks)
  final$panel_labels <- vapply(ks,function(k) paste(vapply(names(r2),function(p) paste0(ann_panelists[[p]]$name,": ",r2[[p]]$label[r2[[p]]$cluster==k]),""),collapse=" | "),"")
  final$changed_in_round_2 <- vapply(ks,function(k) sum(vapply(names(r2),function(p) !identical(r1[[p]]$label[r1[[p]]$cluster==k],r2[[p]]$label[r2[[p]]$cluster==k]),TRUE)),0L)
  s$cell_annotation$debate <- list(final=final,round1=r1,round2=r2,chair=!is.null(chair),model=config$model,time=format(Sys.time(),tz="UTC",usetz=TRUE))
  s
}

# Fallback when the chair fails: majority by coarse lineage, label from the first supporting panelist.
ann_debate_vote <- function(r2,ks) do.call(rbind,lapply(ks,function(k) {
  labs <- vapply(r2,function(x) x$label[x$cluster==k],""); lin <- ann_lineage_of(labs)
  sup <- vapply(lin,function(a) sum(vapply(lin,function(b) ann_lineage_agree(a,b),TRUE)),0)
  ok <- sup>=2 & lin!="Unresolved"
  data.frame(cluster=k,final_label=if(any(ok)) labs[which(ok)[1]] else "Unassigned",lineage=if(any(ok)) lin[which(ok)[1]] else "Unresolved",
    agreement=if(any(ok)) paste0(max(sup),"/3") else "split",key_markers="",justification="Majority vote (the chair did not answer).",stringsAsFactors=FALSE)}))

# Stage the debate's final labels as proposals for human review (custom labels with measured supporting markers).
ann_stage_debate <- function(s) {
  d <- s$cell_annotation$debate; if(is.null(d)) stop("Run the debate first.")
  tabs <- tryCatch(ann_marker_tables(s,30),error=function(e) list()); staged <- 0L; failed <- character()
  for(i in seq_len(nrow(d$final))) {k <- d$final$cluster[i]; lab <- d$final$final_label[i]
    g <- ann_support_genes(s,k,strsplit(as.character(d$final$key_markers[i]),",")[[1]])
    why <- substr(paste0("Three-agent debate (",d$final$agreement[i],"): ",d$final$justification[i]," Panel: ",d$final$panel_labels[i]),1,1500)
    unas <- tolower(lab) %in% c("unassigned","unresolved","") || identical(d$final$agreement[i],"split")
    z <- tryCatch(if(unas) ann_propose(s,k,"unassigned",rationale=why) else ann_propose(s,k,"custom",label=substr(lab,1,100),support_genes=paste(head(g,8),collapse=","),rationale=why),
      error=function(e) {failed <<- c(failed,paste0(k,": ",conditionMessage(e)));NULL})
    if(!is.null(z)) {s <- z; staged <- staged+1L}}
  s$cell_annotation$debate$staged <- staged; s$cell_annotation$debate$stage_errors <- failed
  s
}

ann_debate_summary <- function(s) {d<-s$cell_annotation$debate; if(is.null(d)) return(NULL)
  list(final=d$final[,c("cluster","final_label","lineage","agreement","justification","changed_in_round_2")],chair=d$chair,staged=d$staged %||% 0L)}
