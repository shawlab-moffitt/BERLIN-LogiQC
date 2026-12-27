# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Versioned knowledge base and deterministic audit orchestrator.
pb_kb <- jsonlite::fromJSON("knowledge/qc_playbook.json",simplifyVector=FALSE)
pb_records <- setNames(pb_kb$records,vapply(pb_kb$records,function(x)x$check_id,character(1)))
stopifnot(length(pb_records)==length(unique(names(pb_records))))
pb_default <- function() list(context=list(species="unknown",tissue="unknown",chemistry="unknown",
  modality="RNA only",question="",expected_cell_types="",donor_field="",condition_field="",batch_field=""),
  upstream=NULL,run=NULL,history=list(),decisions=list(),comparison=NULL,versions=list())
pb_configure <- function(s,context) {
  need(s,"loaded")
  fields<-c("donor_field","condition_field","batch_field")
  if(!identical(sort(names(context)),sort(names(pb_default()$context)))) stop("Invalid study context.")
  for(n in names(context)) if(!is.character(context[[n]])||length(context[[n]])!=1||is.na(context[[n]])||nchar(context[[n]])>500) stop("Invalid study context value.")
  for(n in fields) if(nzchar(context[[n]]) && !context[[n]] %in% names(s$raw[[]])) stop("Metadata field not found.")
  if(!identical(s$playbook$context,context)) s<-ann_invalidate(s,"Study context changed",reconfirm=TRUE)
  s$playbook$context<-context;s$playbook$comparison<-NULL
  s
}
pb_upstream_fields <- c("q30_barcode_pct","q30_umi_pct","q30_rna_pct","valid_barcode_pct","mapped_transcriptome_pct",
  "saturation_pct","reads_in_cells_pct","estimated_cells","expected_cells")
pb_import_upstream <- function(s,path) {
  need(s,"loaded")
  z<-read.csv(path,check.names=FALSE,stringsAsFactors=FALSE)
  if(!"capture" %in% names(z)||!nrow(z)||anyNA(z$capture)||any(!nzchar(z$capture))||anyDuplicated(z$capture)||nrow(z)>1000) stop("Upstream CSV requires one unique nonempty capture row (up to 1000).")
  recognized<-intersect(c(pb_upstream_fields,"reference","chemistry"),names(z))
  if(!length(recognized)) stop("No recognized metric columns. Use the template.")
  z<-z[,c("capture",recognized),drop=FALSE]
  for(n in intersect(pb_upstream_fields,names(z))) {
    raw<-z[[n]]; v<-suppressWarnings(as.numeric(raw))
    if(any(is.na(v)&!is.na(raw)&nzchar(trimws(as.character(raw))))) stop("Metrics must be numeric; use 0–100 for percentages.")
    if(any(!is.na(v)&(!is.finite(v)|v<0))) stop("Metrics must be finite nonnegative numbers.")
    if(grepl("_pct$",n)&&any(v>100,na.rm=TRUE)) stop("Percentage outside 0–100.")
    z[[n]]<-v
  }
  for(n in intersect(c("reference","chemistry"),names(z))) z[[n]]<-as.character(z[[n]])
  s$playbook$upstream<-z;s
}
pb_alias <- function(v,prefix) {
  v<-as.character(v); good<-!is.na(v)&nzchar(trimws(v))
  lev<-sort(unique(v[good]))
  code<-if(length(lev)) setNames(paste0(prefix,seq_along(lev)),lev) else character()
  out<-unname(code[v]);out[!good]<-NA_character_;out
}
pb_design <- function(s) {
  c<-s$playbook$context; m<-s$raw[[]]
  grab<-function(field) if(nzchar(field)&&field %in% names(m)) as.character(m[[field]]) else rep(NA_character_,nrow(m))
  d<-data.frame(donor=pb_alias(grab(c$donor_field),"D"),condition=pb_alias(grab(c$condition_field),"C"),
                batch=pb_alias(grab(c$batch_field),"B"))
  selected<-c(donor=nzchar(c$donor_field),condition=nzchar(c$condition_field),batch=nzchar(c$batch_field))
  miss<-colSums(is.na(d)); rep_counts<-NULL; conf<-NULL; counts<-NULL
  if(all(selected[c("donor","condition")])) {
    dc<-unique(d[complete.cases(d[,c("donor","condition")]),c("donor","condition")])
    if(nrow(dc)) {
      rep_counts<-aggregate(donor~condition,dc,length);names(rep_counts)[2]<-"independent_donor_ids"
      retained<-rownames(m) %in% colnames(s$object);z<-d[retained & !is.na(d$donor)&!is.na(d$condition),]
      if(nrow(z)) {
        n<-aggregate(rep(1,nrow(z)),z[,c("condition","donor")],sum);names(n)[3]<-"cells"
        counts<-do.call(rbind,lapply(split(n,n$condition),function(a) data.frame(condition=a$condition[1],donors=nrow(a),min_cells=min(a$cells),median_cells=median(a$cells),max_cells=max(a$cells))))
      }
    }
  }
  if(all(selected[c("condition","batch")])) {
    # Rank over unique condition × batch combinations avoids pseudoreplication by cell.
    cb<-unique(d[complete.cases(d[,c("condition","batch")]),c("condition","batch")])
    if(nrow(cb)&&length(unique(cb$condition))>=2) {
      cb$condition<-factor(cb$condition);cb$batch<-factor(cb$batch)
      nc<-nlevels(cb$condition);nb<-nlevels(cb$batch)
      tab<-table(cb$condition,cb$batch)
      if(nb==1) { df<-nc-1; design_rank<-nc; baseline_rank<-1L }
      else {
        a<-model.matrix(~batch,cb); b<-model.matrix(~batch+condition,cb)
        baseline_rank<-qr(a)$rank;design_rank<-qr(b)$rank;df<-design_rank-baseline_rank
      }
      conf<-list(n_conditions=nc,n_batches=nb,estimable_condition_df=df,required_condition_df=nc-1,
                 rank_deficiency=df<nc-1,baseline_rank=baseline_rank,design_rank=design_rank,
                 observed_combinations=as.data.frame(tab,stringsAsFactors=FALSE),
                 caveat="Presence of condition–batch combinations only; not independent donor observations or a complete inference design.")
    }
  }
  list(selected=as.list(selected),missing_cells=as.list(miss),capture_selected=nzchar(s$qc_config$group_field),
       donor_counts=rep_counts,retained_donor_cell_summary=counts,confounding=conf,
       metadata_complete=all(selected)&&all(miss==0))
}
pb_upstream <- function(s) {
  z<-s$playbook$upstream
  if(is.null(z)) return(NULL)
  g<-qc_group_info(s)$map
  match_group<-match(z$capture,g$local_group)
  code<-g$group[match_group]
  code[is.na(code)]<-pb_alias(z$capture[is.na(code)],"U")
  z$capture<-code
  for(n in intersect(c("reference","chemistry"),names(z))) z[[n]]<-pb_alias(z[[n]],if(n=="reference") "R" else "K")
  z
}
pb_flag_metric <- function(s,flags) {
  d<-s$qc_diagnostics
  if(is.null(d)) return(NULL)
  f<-d$flag_counts[d$flag %in% flags,,drop=FALSE]
  if(!nrow(f)||!any(f$evaluable_columns>0)) return(NULL)
  mask<-rowSums(d$flags[,intersect(flags,colnames(d$flags)),drop=FALSE])>0
  active<-d$cells$cell %in% colnames(s$object)
  list(original_flagged=sum(mask),original_columns=length(mask),original_pct=round(100*mean(mask),2),
       active_flagged=sum(mask&active),active_columns=sum(active),active_pct=if(any(active)) round(100*sum(mask&active)/sum(active),2) else NA_real_,
       flag_details=f,scope="Flags use original-capture diagnostic thresholds; active burden computed on retained columns against the same baseline.")
}
pb_hvg <- function(s) {
  if(!at_least(s,"normalized")) return(NULL)
  g<-toupper(Seurat::VariableFeatures(s$object)); n<-length(g)
  if(!n) return(list(n_hvg=0))
  cats<-list(mito=grepl("^MT-",g),ribo=grepl("^RP[SL][0-9]",g),
    immunoglobulin=grepl("^IG[HKL][VDJCMGAE]",g),tcr=grepl("^TR[ABDG][VJCD]",g),
    sex=g %in% c("XIST","DDX3Y","KDM5D","UTY","USP9Y","EIF2S3Y","UBA1Y","RPS4Y1","ZFY"),
    stress=g %in% c("FOS","FOSB","JUN","JUNB","JUND","ATF3","DUSP1","EGR1","HSPA1A","HSPA1B"),
    cycling=g %in% c("MKI67","TOP2A","PCNA","MCM2","MCM3","MCM5","CDK1","CCNB1","CCNB2","UBE2C"))
  list(n_hvg=n,category_counts=as.list(vapply(cats,sum,numeric(1))),category_percent=as.list(round(100*vapply(cats,mean,numeric(1)),2)),panel_scope="Small symbol-based category lists; selection is not proof of technical structure.")
}
pb_pc <- function(s) {
  if(!at_least(s,"embedded")||is.null(s$qc_diagnostics)) return(NULL)
  m<-s$qc_diagnostics$cells[colnames(s$object),,drop=FALSE]
  pc<-Seurat::Embeddings(s$object,"pca")[rownames(m),,drop=FALSE]
  cols<-c("umis","features","mt_pct","top20_pct","stress_pct","ribo_pct")
  z<-do.call(rbind,lapply(seq_len(min(10,ncol(pc))),function(i) do.call(rbind,lapply(cols,function(n) {
    x<-m[[n]];y<-pc[,i];ok<-is.finite(x)&is.finite(y)
    r<-if(sum(ok)>=10&&length(unique(x[ok]))>1&&length(unique(y[ok]))>1) suppressWarnings(cor(x[ok],y[ok],method="spearman")) else NA_real_
    data.frame(pc=colnames(pc)[i],metric=n,rho=round(r,3),n=sum(ok))
  }))))
  z
}
pb_obs <- function(status,observed=list(),note="") list(status=status,observed=observed,note=note)
pb_eval <- function(record,s,e) {
  a<-record$evidence_adapter;d<-s$qc_diagnostics;cfg<-s$qc_config
  unavailable<-function(note) pb_obs("unavailable",list(),note)
  pending<-function(note) pb_obs("not_yet",list(),note)
  review<-function(o,n) pb_obs("review",o,n)
  measured<-function(flag,o,n) pb_obs(if(isTRUE(flag)) "flagged" else "screen_clear",o,n)
  flagged<-function(o,n) pb_obs("flagged",o,n)
  ext<-function() unavailable("Requires additional input, independent assessment or a method not implemented in this RNA workbench. See KB diagnostics; no result inferred.")
  if(a=="external") return(ext())
  if(a=="multimodal") return(if(s$playbook$context$modality=="RNA only") pb_obs("not_applicable",list(modality="RNA only"),"User-declared RNA-only scope; no extra modality audited.") else ext())
  if(a=="integration_unavailable") return(unavailable("No integration method or validated integration metrics in this release; cannot infer under/over-correction."))
  if(a=="design_confounding") {
    x<-e$design$confounding
    if(is.null(x)) return(unavailable("Select condition and batch fields with two or more conditions."))
    if(e$design$missing_cells$condition>0 || e$design$missing_cells$batch>0) return(flagged(x,"Metadata incomplete; rank applies only to observed complete combinations."))
    return(measured(x$rank_deficiency,x,"Rank screening for condition after batch; not a complete donor-level model."))
  }
  if(a=="design_metadata") {
    o<-list(selected=e$design$selected,missing_cells=e$design$missing_cells,capture_selected=e$design$capture_selected)
    if(!is.null(d)) o$identity_panel<-d$identity
    return(if(!e$design$metadata_complete||!e$design$capture_selected) flagged(o,"Resolve missing study metadata; RNA markers cannot establish sample identity.") else review(o,"Required fields present; external labels, sample sheet and genotypes remain unverified."))
  }
  if(a=="design_replicates"||a=="de_replicates") {
    x<-e$design$donor_counts
    if(is.null(x)) return(unavailable("Select biological donor and condition; cells are not replicates."))
    o<-list(donor_counts=x,missing_cells=e$design$missing_cells,current_marker_scope="cluster-associated exploratory cell-level Wilcoxon; no condition-level DE")
    insufficient<-nrow(x)<2||any(x$independent_donor_ids<2)||e$design$missing_cells$donor>0||e$design$missing_cells$condition>0
    return(if(insufficient) flagged(o,"No inferential condition-level claim; missing or limited independent units.") else review(o,"Donor counts are a starting point, not power or valid paired/design proof."))
  }
  if(a=="de_cell_counts") {
    x<-e$design$retained_donor_cell_summary
    if(is.null(x)) return(unavailable("No valid donor-condition grouping."))
    return(review(list(retained_by_condition=x),"Assess donor × cell type coverage before pseudobulk; not a power calculation."))
  }
  if(grepl("^upstream_",a)) {
    z<-e$upstream
    if(a %in% c("upstream_chemistry","upstream_reference")) {
      field<-if(a=="upstream_chemistry") "chemistry" else "reference"
      if(is.null(z)||!field %in% names(z)||all(is.na(z[[field]]))) return(unavailable("Upload per-capture upstream metrics including reference and chemistry; annotation missingness alone is not reference provenance."))
      n<-length(unique(na.omit(z[[field]])))
      return(if(n>1) flagged(list(distinct_values=n,missing=sum(is.na(z[[field]]))),"Multiple declared versions/chemistries; verify against pipeline files.") else review(list(distinct_values=n,missing=sum(is.na(z[[field]]))),"One declared value among reported captures; external provenance not independently verified."))
    }
    spec<-switch(a,upstream_q30=list(fields=c("q30_barcode_pct","q30_umi_pct","q30_rna_pct"),cut=80),
     upstream_barcode=list(fields="valid_barcode_pct",cut=75),upstream_mapping=list(fields="mapped_transcriptome_pct",cut=50),
     upstream_saturation=list(fields="saturation_pct",cut=35),upstream_reads=list(fields="reads_in_cells_pct",cut=70),NULL)
    if(is.null(z)) return(unavailable("Upload standardized sequencing/alignment summary CSV; UMI matrix does not contain these metrics."))
    if(a=="upstream_yield") {
      if(!all(c("estimated_cells","expected_cells") %in% names(z))) return(unavailable("Estimated and expected cells are needed."))
      ok<-is.finite(z$estimated_cells)&is.finite(z$expected_cells)&z$expected_cells>0
      if(!any(ok)) return(unavailable("No valid nonzero expected-cell values."))
      ratio<-z$estimated_cells[ok]/z$expected_cells[ok]
      return(measured(any(ratio<.5|ratio>1.5),list(captures=sum(ok),min_ratio=min(ratio),max_ratio=max(ratio),outside_indicative_range=sum(ratio<.5|ratio>1.5)),"Illustrative 0.5–1.5 recovery ratio; review expected loading and platform."))
    }
    if(is.null(spec)) return(ext())
    fs<-intersect(spec$fields,names(z));if(!length(fs)) return(unavailable("Required CSV metric not supplied."))
    obs<-lapply(fs,function(f) {v<-z[[f]];ok<-is.finite(v);list(metric=f,n=sum(ok),minimum=if(any(ok)) min(v[ok]) else NA_real_,median=if(any(ok)) median(v[ok]) else NA_real_,below=sum(v[ok]<spec$cut),lowest_captures=head(z$capture[order(v,na.last=NA)],5))})
    if(sum(vapply(obs,function(x)x$n,numeric(1)))==0) return(unavailable("No valid supplied values."))
    o<-list(metrics=obs,illustrative_screen_pct=spec$cut,missing_fields=as.list(setdiff(spec$fields,fs)),
      uploaded_capture_rows=nrow(z),mapped_capture_rows=sum(grepl("^G[0-9]+$",z$capture)),expected_capture_groups=if(nzchar(cfg$group_field)) length(unique(qc_group_info(s)$group)) else NA_integer_)
    signal<-any(vapply(obs,function(x)x$below>0,logical(1)))
    partial<-length(fs)<length(spec$fields)||any(vapply(obs,function(x)x$n<nrow(z),logical(1)))||
      (nzchar(cfg$group_field)&&o$mapped_capture_rows<o$expected_capture_groups)
    note<-"Starting-point screening threshold, not a platform-specific exclusion criterion. Verify capture coverage and metric definitions."
    return(if(signal) flagged(o,note) else if(partial) review(o,paste(note,"Partial metric/capture coverage; remaining values are unmeasured.")) else measured(FALSE,o,note))
  }
  if(a=="cellcall") return(if(cfg$data_kind=="unfiltered_droplets") flagged(list(input=cfg$data_kind),"Run cell calling externally; called-cell filters are blocked.") else if(cfg$data_kind=="unknown") flagged(list(input=cfg$data_kind),"Confirm called-cell status; raw droplet knee not measured.") else review(list(input=cfg$data_kind),"Called-cell status user-confirmed; raw droplet curve and cell-calling model not available."))
  flag_map<-list(low_depth=c("low_umi","low_features"),high_mito="high_mito",high_ribo="high_ribo",high_hb="high_hb",low_complexity=c("high_top20","low_complexity"),high_depth=c("high_umi","high_features"),high_stress="high_stress")
  if(a %in% names(flag_map)) {
    x<-pb_flag_metric(s,flag_map[[a]])
    if(is.null(x)) return(unavailable("Diagnostic panel or adaptive cutoffs unavailable; inspect coverage and distributions."))
    if(a=="high_mito"&&cfg$preparation!="scRNA") return(if(x$original_flagged>0) flagged(x,"MT outlier signal in unknown/nuclei preparation; assess protocol, not automatic exclusion.") else review(x,"MT thresholds require preparation-aware context."))
    if(a=="high_ribo"&&x$original_flagged==0) return(review(x,"Upper-tail screen only; low ribosomal tail not formally evaluated."))
    return(measured(x$original_flagged>0,x,"Original and current burden against same adaptive baseline; flags are not proof or automatic exclusions."))
  }
  if(a=="ambient_proxy") {
    if(is.null(d)) return(unavailable("Run QC diagnostics; raw droplet soup is not available."))
    x<-pb_flag_metric(s,"high_hb")
    mix<-d$identity$groups[,intersect(c("group","T_B","T_myeloid","B_myeloid","epithelial_immune"),names(d$identity$groups)),drop=FALSE]
    val<-as.matrix(mix[setdiff(names(mix),"group")])
    return(if((!is.null(x)&&x$original_flagged>0)||any(val>=5,na.rm=TRUE)) flagged(list(hb=x,mixed_marker_pct=head(mix,20)),"Proxy enrichment only; estimate contamination using raw droplet evidence or a validated method.") else review(list(hb=x,mixed_marker_pct=head(mix,20)),"No ambient fraction estimated; proxy panel is incomplete."))
  }
  if(a=="nuclei") {
    if(cfg$preparation=="scRNA") return(pb_obs("not_applicable",list(preparation="scRNA"),"User-declared whole-cell library."))
    if(cfg$preparation=="unknown") return(unavailable("Specify whole cells versus nuclei."))
    return(review(list(preparation=cfg$preparation,mt=pb_flag_metric(s,"high_mito"),ribo=pb_flag_metric(s,"high_ribo")),"Intronic read fractions and MALAT1 context require upstream annotation/read metrics."))
  }
  if(a=="capture_failure") {
    if(is.null(d)||!nzchar(cfg$group_field)||nrow(d$groups)<2) return(unavailable("Select multiple technical capture groups and run diagnostics."))
    g<-d$groups;dep<-g$median_umi[g$median_umi>0];ratio<-if(length(dep)>1) max(dep)/min(dep) else NA_real_
    delta<-g$pooled_low_depth_pct-g$low_depth_pct
    return(measured((is.finite(ratio)&&ratio>=2)||any(delta>=20,na.rm=TRUE),list(depth_ratio=ratio,groups=head(g,20)),"Depth disparity and ≥20 percentage-point pooled-vs-adaptive flag difference are illustrative review signals."))
  }
  if(a=="overfilter") {
    p<-if(!is.null(s$qc_preview)) s$qc_preview$summary else if(!is.null(s$qc_applied)) s$qc_applied$summary else NULL
    if(is.null(p)) return(pending("Create a filtering preview to inspect losses."))
    loss<-100-p$retained_pct;minret<-min(p$groups$retained_pct)
    return(measured(loss>=30||minret<60,list(total_loss_pct=loss,min_capture_retained_pct=minret,groups=head(p$groups,20),is_preview=!is.null(s$qc_preview)),"30% global and 40% capture loss are review heuristics. Known population-specific loss needs independent evaluation."))
  }
  if(a=="doublet_capture") {
    x<-list(capture_selected=nzchar(cfg$group_field),confirmed_rate=cfg$doublet_rate,scored=!is.null(s$qc_doublets)||!is.null(s$berlin$df),input=cfg$data_kind)
    return(if(!x$capture_selected||x$confirmed_rate<=0||cfg$data_kind!="called_cells") flagged(x,"Confirm capture grouping, called cells and protocol-appropriate rate; no guessed rate.") else review(x,"Grouping and expected rate user-confirmed; check model eligibility and actual capture identity."))
  }
  if(a=="doublets"||a=="doublet_cluster") {
    if(is.null(s$qc_doublets)) {
      if(is.null(s$berlin$df)) return(review(list(high_depth=pb_flag_metric(s,"high_depth")),"No model scores; high-depth or mixed markers cannot establish multiplets."))
      x<-list(method="DoubletFinder",groups=head(s$berlin$df$table,20),pK=s$berlin$df$pK)
      if(a=="doublet_cluster") {
        if(!at_least(s,"clustered")) return(pending("Cluster cells before examining DoubletFinder calls by cluster."))
        p<-s$berlin$df$predictions;cl<-as.character(s$object$seurat_clusters);v<-p$classification[match(colnames(s$object),p$cell)]
        x$by_cluster<-do.call(rbind,lapply(sort(unique(cl)),function(k){w<-v[cl==k];data.frame(cluster=k,scored=sum(!is.na(w)),predicted=sum(w=="Doublet",na.rm=TRUE))}))
      }
      return(review(x,s$berlin$df$caveat))
    }
    x<-s$qc_doublets$summary;x$groups<-head(x$groups,20)
    if(!is.null(s$berlin$df)) x$DoubletFinder<-head(s$berlin$df$table,20)
    if(a=="doublet_cluster") {
      if(!at_least(s,"clustered")) return(pending("Cluster cells before examining model calls by cluster."))
      calls<-s$qc_doublets$calls;cl<-as.character(s$object$seurat_clusters);v<-calls$class[match(colnames(s$object),calls$cell)]
      x$by_cluster<-do.call(rbind,lapply(sort(unique(cl)),function(k) {w<-v[cl==k];data.frame(cluster=k,scored=sum(!is.na(w)),predicted=sum(w=="doublet",na.rm=TRUE))}))
    }
    return(review(x,"Model predictions and coverage are measured; biological alternatives require review."))
  }
  if(a=="gene_rare") {
    x<-e$gene_detection
    if(is.null(x)) return(unavailable("Gene detection audit failed."))
    return(review(x,"Rare-gene detection is descriptive; no raw genes removed."))
  }
  if(a %in% c("hvg_technical","hvg_sex","hvg_number")) {
    x<-e$hvg;if(is.null(x)) return(pending("Normalize and select HVGs."))
    if(a=="hvg_number") return(review(x,"Number measured; stability and biological preservation not yet tested."))
    if(a=="hvg_sex") return(measured(!is.null(x$category_counts$sex)&&x$category_counts$sex>0,x,"Sex-linked selected genes are review evidence, not an automatic exclusion."))
    return(review(x,"Panel representation measured; no universal percentage defines a technical HVG list. Inspect PCA loadings and biology."))
  }
  if(a=="norm_layers") {
    if(!at_least(s,"normalized")) return(pending("Run normalization; downstream layer audit not yet applicable."))
    if(is.null(e$layers)) return(unavailable("Layer audit failed."))
    return(review(e$layers,"Audited current RNA assay layers and known BERLIN method; imported historical normalization not inferred."))
  }
  if(a=="regression") return(if(at_least(s,"normalized")) review(list(berlin_regression="none adopted",method="LogNormalize + ScaleData on HVGs",cycle=s$berlin$cycle,preview=s$berlin$regression),"No covariate regression has been adopted; use the copy-only BERLIN regression preview and review biology if justified.") else pending("Normalization not run."))
  if(a %in% c("pc_depth","pc_qc")) {
    x<-e$pc;if(is.null(x)) return(pending("Run PCA and intensive QC."))
    if(a=="pc_depth") x<-x[x$metric %in% c("umis","features"),,drop=FALSE]
    strong<-x[is.finite(x$rho)&abs(x$rho)>=.5,,drop=FALSE]
    if(!any(is.finite(x$rho))) return(unavailable("No variable QC metrics with sufficient paired values."))
    return(measured(nrow(strong)>0,list(strong=strong,highest=head(x[order(-abs(x$rho)),],10)),"Illustrative |Spearman rho| ≥0.5; association alone is not causal and may reflect real biology."))
  }
  if(a=="pca_number") {
    if(!at_least(s,"embedded")) return(pending("Run PCA."))
    sd<-s$object[["pca"]]@stdev
    return(review(list(n_pcs=length(sd),first_10_stdev=head(sd,10)),"PC spectrum measured; optimal dimensions require sensitivity and cluster stability."))
  }
  if(a %in% c("cluster_sizes","cluster_qc","cluster_capture","umap","annotation")) {
    if(!at_least(s,"clustered")) return(pending("Run clustering/UMAP first."))
    cl<-cluster_table(s)
    if(a=="cluster_sizes") return(review(list(n_clusters=nrow(cl),smallest=min(cl$cells),largest=max(cl$cells),sizes=head(cl[,c("cluster","cells")],30)),"Sizes measured; resolution stability and silhouette not calculated."))
    if(a=="umap") return(review(list(embedding="umap",n_cells=ncol(s$object)),"Embedding exists; layout is a visualization, not a validated distance or lineage metric."))
    if(a=="annotation") {
      led<-ann_ledger(s)
      return(review(list(clusters=nrow(cl),ranked=!is.null(s$cell_annotation$ranking),pending=sum(led$proposal_status=="pending_context_review"),reference_mapping_methods=length(s$reference$runs),reference_review_due=sum(led$reference_review_due),human_reviewed=sum(nzchar(led$applied_label)),assigned=sum(nzchar(led$applied_label)&led$applied_label!="Unassigned")),"Context-reviewed provisional identities only; available reference method coverage is recorded. Compare concordance manually; malignant identity is not verified."))
    }
    x<-s$qc_post
    if(is.null(x)) return(unavailable("Run post-cluster QC review."))
    if(a=="cluster_capture") return(if(!nzchar(cfg$group_field)) unavailable("Choose capture grouping.") else measured(any(x$clusters$review_capture_dominance),list(clusters=head(x$clusters,30)),"Dominance relative to capture proportions is descriptive; sample-specific biology can be real."))
    return(review(list(clusters=head(x$clusters,30),caveat=x$caveat),"Inspect marker evidence and independent validation before calling a cluster an artifact."))
  }
  if(a=="marker_ambient") {
    if(is.null(s$markers)) return(pending("Run marker discovery first."))
    genes<-toupper(as.character(s$markers$gene));hit<-genes[genes %in% c("HBA1","HBA2","HBA-A1","HBA-A2","HBB","HBB-BS","HBB-BT","IGKC","IGHG1","IGHG2","ALB","INS")]
    return(review(list(marker_rows=length(genes),panel_hits=length(hit),matched_genes=head(unique(hit),20)),"Hits can represent real lineage expression; no ambient fraction measured."))
  }
  unavailable("No validated evidence adapter for this record.")
}
# Decision-support triage is a qualitative order, NOT efficacy scoring.
# Unavailable evidence prioritizes flag-only plus diagnostic data acquisition.
pb_prioritize <- function(rec,x,s) {
  ids<-vapply(rec$fixes,function(f)f$fix_id,character(1))
  preferred<-"flag_only"
  if(x$status=="flagged") {
    preferred<-switch(rec$check_id,
      design_confounding="report_nonestimable",integration_confound="report_nonestimable",
      design_replicates="descriptive_only",de_pseudorep="descriptive_only",comp_replicates="descriptive_only",
      cellqc_low_depth=if(s$qc_config$data_kind=="called_cells") "adaptive_preview" else "review_population",
      cellqc_high_mito=if(s$qc_config$preparation=="scRNA"&&s$qc_config$data_kind=="called_cells") "mito_preview" else "review_population",
      cellqc_overfilter="compare_previews",cellqc_sample="review_capture",doublet_capture="configure_capture",
      ambient_rna="validate_markers",cellcall_knee="call_cells",cellqc_high_umi="review_population",doublet_homotypic="review_population",
      cluster_sample="review_capture",design_metadata="verify_metadata",
      ids[1])
  }
  if(!preferred %in% ids) preferred<-"flag_only"
  order_ids<-c(preferred,setdiff(ids,preferred))
  lapply(seq_along(order_ids),function(i) {
    f<-rec$fixes[[match(order_ids[i],ids)]]
    list(fix_id=f$fix_id,label=f$label,execution=f$execution,risk=f$risk,triage_priority=i,
      ranking_basis=if(x$status %in% c("unavailable","not_yet","review","not_applicable","screen_clear")) "conservative default: retain and gather evidence; not measured efficacy" else "rule-based clinical-free scientific triage of current flag; not measured efficacy",
      score=NULL,assessment="not tested")
  })
}
# Orchestrator enumerates all records in step order. Failures are localized and explicit.
pb_audit <- function(s) {
  need(s,"loaded")
  if(is.null(s$qc_diagnostics)) s<-tryCatch(qc_diagnose(s,3),error=function(e) s)
  if(at_least(s,"clustered")&&is.null(s$qc_post)) s<-tryCatch(qc_cluster_review(s),error=function(e) s)
  local_errors<-list()
  safe<-function(name,expr) tryCatch(expr,error=function(err) {
    local_errors[[name]] <<- conditionMessage(err);NULL
  })
  gene_detection<-safe("gene_detection",{
    mat<-get_counts(s);det<-as.numeric(Matrix::rowSums(mat>0))
    list(genes=length(det),detected_in_0=sum(det==0),detected_in_1_or_2=sum(det>0&det<3),active_cells=ncol(mat))
  })
  e<-list(design=safe("design",pb_design(s)),upstream=safe("upstream",pb_upstream(s)),hvg=safe("hvg",pb_hvg(s)),pc=safe("pc",pb_pc(s)),
    gene_detection=gene_detection,
    layers=safe("layers",list(active_assay=SeuratObject::DefaultAssay(s$object),rna_layers=SeuratObject::Layers(s$object[["RNA"]]),method="BERLIN LogNormalize from raw RNA counts; exploratory cluster marker test")))

  records<-lapply(pb_records,function(rec) {
    x<-tryCatch(pb_eval(rec,s,e),error=function(err) {local_errors[[rec$check_id]] <<- conditionMessage(err);pb_obs("unavailable",list(),"Evidence adapter failed locally; do not infer a measurement.")})
    list(step=rec$step,check_id=rec$check_id,title=rec$title,status=x$status,observed=x$observed,note=x$note,
      hypotheses=lapply(rec$causes,function(cause) c(cause,list(assessment="unresolved"))),
      candidates=pb_prioritize(rec,x,s),
      needs_human=x$status!="screen_clear"&&x$status!="not_applicable",decision=NULL)
  })
  prev<-s$playbook$run
  regression<-list()
  if(!is.null(prev)) {
    for(n in names(records)) if(!is.null(prev$records[[n]])&&prev$records[[n]]$status=="screen_clear"&&records[[n]]$status %in% c("flagged","unavailable"))
      regression[[length(regression)+1L]]<-list(check_id=n,before="screen_clear",after=records[[n]]$status,note="New review signal or measurement no longer available; verify scope and state changes.")
    s$playbook$history[[length(s$playbook$history)+1L]]<-prev
  }
  counts<-table(vapply(records,function(x)x$status,character(1)))
  s$playbook$run<-list(kb_version=pb_kb$version,revision=s$revision+1L,stage=s$stage,
    count_before=ncol(s$raw),active_cells=ncol(s$object),active_genes=nrow(s$object),time=format(Sys.time(),tz="UTC",usetz=TRUE),
    audit_id=length(s$playbook$history)+1L,status_counts=as.list(counts),records=records,regressions=regression,design=e$design,local_errors=local_errors)
  s
}
pb_is_current <- function(s) !is.null(s$playbook$run)&&identical(as.integer(s$playbook$run$revision),as.integer(s$revision))
pb_get_check <- function(s,check_id) {
  if(!check_id %in% names(pb_records)) stop("Unknown check ID.")
  r<-s$playbook$run
  list(kb=pb_records[[check_id]],current=pb_is_current(s),evidence=if(!is.null(r)) r$records[[check_id]] else NULL)
}
pb_next <- function(s) {
  if(!pb_is_current(s)) return(list(message="Run or refresh the ordered playbook audit."))
  rs<-s$playbook$run$records
  eligible<-Filter(function(r) r$status %in% c("flagged","review","unavailable")&&is.null(r$decision),rs)
  if(!length(eligible)) return(list(message="No unreviewed flagged, review or unavailable records. Pending stages still require later audit."))
  pb_get_check(s,eligible[[1]]$check_id)
}
pb_record_decision <- function(s,check_id,decision_json) {
  if(!pb_is_current(s)) stop("Refresh the evidence audit first.")
  rec<-pb_records[[check_id]];r<-s$playbook$run$records[[check_id]]
  if(is.null(rec)||is.null(r)) stop("Unknown check ID.")
  if(!r$status %in% c("flagged","review","unavailable")) stop("This check is not awaiting a scientific review.")
  n<-sum(vapply(s$playbook$decisions,function(x) identical(x$check_id,check_id)&&identical(x$audit_id,s$playbook$run$audit_id),logical(1)))
  if(n>=3) stop("Maximum three structured reviews for this check in this audit.")
  a<-jsonlite::fromJSON(decision_json,simplifyVector=FALSE)
  req<-c("hypotheses","recommendation_id","confidence","rationale")
  if(!is.list(a)||!setequal(names(a),req)||anyDuplicated(names(a))) stop("Decision keys must match schema.")
  if(!is.character(a$recommendation_id)||length(a$recommendation_id)!=1||!a$recommendation_id %in% vapply(rec$fixes,function(x)x$fix_id,character(1))) stop("Unknown candidate fix.")
  if(!is.character(a$confidence)||length(a$confidence)!=1||!a$confidence %in% c("low","medium","high")) stop("Invalid confidence.")
  if(!is.character(a$rationale)||length(a$rationale)!=1||nchar(a$rationale)>1000||!nzchar(a$rationale)) stop("Rationale required.")
  hs<-a$hypotheses;ids<-vapply(rec$causes,function(c)c$cause_id,character(1))
  if(!is.list(hs)||length(hs)!=length(ids)) stop("Enumerate every KB hypothesis.")
  submitted<-vapply(hs,function(h) {if(!is.list(h)||!setequal(names(h),c("cause_id","assessment","evidence_refs"))) stop("Invalid hypothesis.")
     if(!is.character(h$cause_id)||length(h$cause_id)!=1) stop("Invalid cause ID.")
     if(!is.character(h$assessment)||length(h$assessment)!=1||!h$assessment %in% c("supports","contradicts","neutral","unmeasured")) stop("Invalid assessment.")
     if(!is.list(h$evidence_refs)) stop("evidence_refs must be a JSON array.")
     refs<-unlist(h$evidence_refs,use.names=FALSE)
     if(anyDuplicated(refs)) stop("Duplicate evidence references.")
     if(length(refs)&&(!is.character(refs)||any(!refs %in% names(r$observed)))) stop("Evidence reference must name an observed metric in this record.")
     if(h$assessment %in% c("supports","contradicts")&&(!length(refs)||r$status=="unavailable")) stop("Measured evidence required for support or contradiction.")
     h$cause_id
  },character(1))
  if(!setequal(submitted,ids)||anyDuplicated(submitted)) stop("Each KB cause must be reviewed once.")
  confidence<-if(r$status=="unavailable") "low" else if(a$confidence=="high") "medium" else a$confidence
  decision<-list(check_id=check_id,step=r$step,observed=r$observed,status=r$status,hypotheses=hs,candidates=r$candidates,
    recommendation=a$recommendation_id,confidence=confidence,needs_human=TRUE,rationale=a$rationale,
    action_applied=FALSE,version_out=NULL,audit_id=s$playbook$run$audit_id,audit_time=s$playbook$run$time,revision=s$revision+1L,
    rubric_note="Model hypothesis assessments and rationale are advisory; candidate efficacy is unmeasured unless separately simulated. Human review always required.")
  cp<-s$playbook$comparison
  relevant<-check_id %in% c("cellqc_low_depth","cellqc_high_mito","cellqc_overfilter","empty_droplets","cellqc_sample","cellqc_complexity")
  if(relevant&&!is.null(cp)&&cp$revision==s$revision) {
    decision$simulated_candidates<-cp$ranking
    decision$simulation_target<-cp$target
    decision$simulation_caveat<-cp$caveat
  }
  s$playbook$decisions[[length(s$playbook$decisions)+1L]]<-decision
  s$playbook$run$records[[check_id]]$decision<-decision
  s$playbook$run$revision<-s$revision+1L
  if(!is.null(s$playbook$comparison)&&s$playbook$comparison$revision==s$revision) s$playbook$comparison$revision<-s$revision+1L
  s
}
pb_ledger <- function(s) {
  if(is.null(s$playbook$run)) return(data.frame())
  do.call(rbind,lapply(s$playbook$run$records,function(r) data.frame(step=r$step,check_id=r$check_id,title=r$title,status=r$status,
    evidence_summary=r$note,first_review_action=r$candidates[[1]]$fix_id,review=if(is.null(r$decision)) "not recorded" else "recommendation only",stringsAsFactors=FALSE)))
}
pb_agent_summary <- function(s) {
  r<-s$playbook$run;c<-s$playbook$context
  out<-list(kb_version=pb_kb$version,checks=length(pb_records),steps=length(pb_kb$steps),
     context=c[setdiff(names(c),c("donor_field","condition_field","batch_field"))],current=pb_is_current(s),
     instruction="Use get_playbook_check for metrics and hypotheses; never infer unavailable checks. All interventions require review.")
  if(!is.null(r)) {
    rs<-r$records
    out$status_counts<-r$status_counts;out$stage<-r$stage;out$design<-r$design
    out$flagged<-lapply(head(Filter(function(x)x$status=="flagged",rs),15),function(x) list(check_id=x$check_id,title=x$title,decision=if(is.null(x$decision)) NULL else x$decision$recommendation))
    out$reviewed<-sum(vapply(rs,function(x)!is.null(x$decision),logical(1)))
  }
  if(!is.null(s$playbook$comparison)) out$filter_comparison<-list(current=s$playbook$comparison$revision==s$revision,ranking=s$playbook$comparison$ranking,caveat=s$playbook$comparison$caveat)
  out
}
# Counterfactual QC comparison: evaluate masks only; raw and active Seurat objects untouched.
pb_compare_filters <- function(s,target="low_depth",use_mt=0,remove_doublets=0) {
  need(s,"loaded")
  if(is.null(s$qc_diagnostics)) stop("Run intensive QC diagnostics first.")
  if(!target %in% c("low_depth","high_mito","combined")) stop("Unknown target.")
  if(s$qc_config$data_kind=="unfiltered_droplets") stop("Cell calling required.")
  d<-s$qc_diagnostics;m<-d$cells
  target_flags<-switch(target,low_depth=c("low_umi","low_features"),high_mito="high_mito",combined=c("low_umi","low_features","high_mito"))
  if(!any(d$flag_counts$evaluable_columns[d$flag_counts$flag %in% target_flags]>0)) stop("Target flags unavailable.")
  bad<-rowSums(d$flags[,target_flags,drop=FALSE])>0|m$umis<=0
  baseline<-mean(bad)
  known<-if(at_least(s,"clustered")) setNames(as.character(s$object$seurat_clusters),colnames(s$object)) else NULL
  baseline_keep<-m$cell %in% colnames(s$object)
  plans<-list(flag_only=list(summary=list(mode="flag_only",before=nrow(m),retained=sum(baseline_keep),removed=sum(!baseline_keep),
    retained_pct=round(100*mean(baseline_keep),2),use_mt=FALSE,remove_predicted_doublets=FALSE,warnings=list(),groups=do.call(rbind,lapply(sort(unique(m$group)),function(g) {
      i<-m$group==g;n<-sum(i); kept<-sum(baseline_keep&i);data.frame(group=g,before=n,retained=kept,removed=n-kept,retained_pct=round(100*kept/n,2))
    })),reasons=data.frame(),overlap_multiple=0),keep=setNames(baseline_keep,m$cell),cutoffs=data.frame()))
  for(k in c(2.5,3,4)) for(bg in c(0,1)) {
    id<-paste0(if(bg==1) "capture" else "pooled","_mad_",gsub("\\.","_",as.character(k)))
    x<-qc_preview(s,mode="adaptive",mad_k=k,by_group=bg,use_mt=use_mt,remove_doublets=remove_doublets)
    plans[[id]]<-x$qc_preview
  }
  rows<-lapply(names(plans),function(id) {
    p<-plans[[id]];keep<-unname(p$keep[m$cell]);n<-sum(keep);ret<-mean(keep)
    after<-if(n>0) sum(bad&keep)/n else NA_real_
    gain<-if(baseline>0&&is.finite(after)) max(0,min(1,(baseline-after)/baseline)) else 0
    min_capture<-min(p$summary$groups$retained_pct)/100
    group_loss<-1-min_capture
    known_coverage<-if(is.null(known)) 0 else length(known)/nrow(m)
    worst_cluster_loss<-NA_real_
    if(!is.null(known)) {
      ids<-intersect(names(known),m$cell);cl<-known[ids];kc<-p$keep[ids]
      losses<-vapply(split(seq_along(cl),cl),function(ii) mean(!kc[ii]),numeric(1))
      worst_cluster_loss<-max(losses)
    }
    # Transparent heuristic, not calibrated probabilities. No-change is an explicit candidate.
    penalty<-if(is.finite(worst_cluster_loss)) .15*worst_cluster_loss else 0
    score<-max(0,min(1,.50*gain+.30*ret+.20*min_capture-penalty))
    hard_review<-n<30||min_capture==0||ret<.7||min_capture<.6||(is.finite(worst_cluster_loss)&&worst_cluster_loss>.5)
    data.frame(candidate=id,retained=n,removed=nrow(m)-n,retained_pct=round(100*ret,2),
      min_capture_retained_pct=round(100*min_capture,2),target_before_pct=round(100*baseline,2),
      target_after_pct=round(100*after,2),relative_target_reduction=round(gain,4),
      known_cluster_coverage_pct=round(100*known_coverage,2),max_known_cluster_loss_pct=round(100*worst_cluster_loss,2),
      downstream_preservation_tested=FALSE,reversible=TRUE,review_high_loss=hard_review,score=round(score,4))
  })
  ranking<-do.call(rbind,rows)
  ranking<-ranking[order(ranking$review_high_loss,-ranking$score,ranking$removed),,drop=FALSE]
  ranking$rank<-seq_len(nrow(ranking));ranking<-ranking[,c("rank",setdiff(names(ranking),"rank"))]
  margin<-if(nrow(ranking)>1) ranking$score[1]-ranking$score[2] else NA_real_
  s$playbook$comparison<-list(revision=s$revision+1L,target=target,use_mt=use_mt,remove_doublets=remove_doublets,
    ranking=ranking,plans=plans,top_score_margin=margin,needs_human=TRUE,
    caveat="Flag-only keeps the current active subset unchanged; other plans simulate original-count masks. Heuristic only: 0.50 target-burden reduction + 0.30 overall retention + 0.20 minimum capture retention − 0.15 maximum known cluster loss (if measured). Target flags frozen before simulated filtering; removing flags is not proof of improved biology. Cluster coverage is only the already-clustered subset; downstream marker and integration effects untested. High-loss candidates ranked after others; no automatic selection. A margin ≤0.1 requires review.")
  if(pb_is_current(s)) s$playbook$run$revision<-s$revision+1L
  s
}
pb_select_candidate <- function(s,candidate) {
  cp<-s$playbook$comparison
  if(is.null(cp)||cp$revision!=s$revision) stop("Simulate candidates again; comparison is stale.")
  if(!candidate %in% names(cp$plans)||candidate=="flag_only") stop("Choose an actual filter preview; flag-only retains current data unchanged.")
  p<-cp$plans[[candidate]];p$id<-s$revision+1L
  p$summary$warnings<-c(p$summary$warnings,list("Ranked comparison is exploratory. Explicitly review populations and exact cutoffs before manual approval."))
  s$qc_preview<-p
  s$playbook$comparison$revision<-s$revision+1L
  s
}
pb_save_qc_version <- function(s,applied) {
  id<-paste0("v",length(s$playbook$versions)+1L)
  s$playbook$versions[[id]]<-list(version=id,revision=s$revision+1L,time=format(Sys.time(),tz="UTC",usetz=TRUE),
    before=applied$summary$before,retained=applied$summary$retained,mode=applied$summary$mode,
    config=applied$config,applied=applied)
  s
}
pb_versions_table <- function(s) {
  if(!length(s$playbook$versions)) return(data.frame())
  do.call(rbind,lapply(s$playbook$versions,function(v) data.frame(version=v$version,revision=v$revision,time=v$time,before=v$before,retained=v$retained,mode=v$mode)))
}
pb_restore_preview <- function(s,version) {
  v<-s$playbook$versions[[version]]
  if(is.null(v)) stop("Unknown saved QC version.")
  if(is.null(s$qc_diagnostics)) stop("Run diagnostics using the matching QC settings first.")
  if(!identical(v$config,s$qc_config)) stop("Restore the same capture and QC configuration before previewing this version.")
  p<-v$applied
  if(!identical(names(p$keep),colnames(s$raw))) stop("Version does not match original matrix.")
  s$qc_preview<-list(id=s$revision+1L,summary=p$summary,keep=p$keep,cutoffs=p$cutoffs,reasons=NULL)
  s$qc_preview$summary$warnings<-c(p$summary$warnings,list(paste("Restored",version,"as a preview only. Approve to rebuild filtered object; downstream analyses must be rerun.")))
  s
}
# Synthetic design/matrix challenge with known injected artefacts. Not a biological benchmark.
pb_demo_data <- function() {
  d<-qc_demo_data();set.seed(seed+11L)
  n<-ncol(d$counts)
  # Deliberately aliased condition and technical batch; two donors per arm.
  d$meta$condition<-ifelse(d$meta$sample_id=="demo_A","A","B")
  d$meta$batch<-ifelse(d$meta$sample_id=="demo_A","batch_1","batch_2")
  d$meta$donor_id<-paste0("synthetic_donor_",ifelse(d$meta$sample_id=="demo_A",1,3)+(seq_len(n)>n/2))
  ix<-grep("^GENE",rownames(d$counts))[1:12]
  j<-which(d$meta$sample_id=="demo_B"&d$meta$qc_truth=="baseline")
  d$counts[ix,j]<-d$counts[ix,j]+matrix(rpois(length(ix)*length(j),1.5),nrow=length(ix))
  # Add dilute pooled expression to known baseline subset as an artificial ambient-like challenge.
  j<-head(which(d$meta$qc_truth=="baseline"),20)
  prob<-rowSums(d$counts)+1
  prob<-prob/sum(prob)
  for(i in j) d$counts[,i]<-d$counts[,i]+as.vector(rmultinom(1,max(1,round(sum(d$counts[,i])*.08)),prob))
  d$meta$playbook_truth<-"baseline";d$meta$playbook_truth[j]<-"ambient-like spike-in"
  d
}
