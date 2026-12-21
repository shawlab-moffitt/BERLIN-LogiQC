# Draft the study and annotation context from a paper's methods text.
# The result is only a draft: it fills the form fields, and the researcher reviews and saves them.
# Nothing here confirms context, and the agent cannot save it.

ctx_specimens <- c("unknown","blood","marrow","lymphoid","tumor","tissue","kidney","lung","liver","brain","nervous","spleen","culture","heart","pancreas","adipose","tonsil")
ctx_enrichments <- c("unknown","unselected","immune","t_cell","cd8_t","cd4_t","b_cell","epithelial","myeloid","culture","other")
ctx_modalities <- c("RNA only","RNA + ADT","RNA + hashing","RNA + VDJ","RNA + ATAC","Other / unknown")
ctx_lineage_ids <- function() sort(unique(c(names(ann_panels),vapply(ann_panels,function(p)p$lineage,character(1)))))
ctx_fields <- c("species","tissue","chemistry","modality","question","expected_cell_types","donor_field","condition_field","batch_field",
                "organism","specimen","enrichment","model","expected","unexpected","notes")
ctx_max_text <- 40000L

# Metadata column names only (no values), excluding columns the app computes.
ctx_meta_columns <- function(s) {
  o<-if(!is.null(s$raw)) s$raw else s$object
  if(is.null(o)) return(character())
  n<-names(o[[]]);n[!grepl("^(nCount_|nFeature_|percent|pct_|seurat_clusters|RNA_snn|SCT_snn|integrated_|qc_|is\\.pure|scGate|UCell)",n)]
}

# Keep only valid values; anything else is dropped (left for the researcher), never guessed.
ctx_validate <- function(draft,s=NULL) {
  if(!is.list(draft)) stop("Context draft must be an object.")
  out<-list();ev<-list()
  txt<-function(x,max=500) {x<-if(is.null(x)) "" else trimws(paste(unlist(x),collapse=" "));if(nchar(x)>max) x<-substr(x,1,max);x}
  for(f in c("species","tissue","chemistry","question","expected_cell_types","model","notes")) {v<-txt(draft[[f]],if(f %in% c("model","notes")) 800 else 500);if(nzchar(v)&&!tolower(v) %in% c("unknown","not stated","na","n/a","none")) out[[f]]<-v}
  pick<-function(f,allowed) {v<-txt(draft[[f]]);if(nzchar(v)) {m<-allowed[tolower(allowed)==tolower(v)];if(length(m)) out[[f]]<<-m[1]}}
  pick("modality",ctx_modalities);pick("specimen",ctx_specimens);pick("enrichment",ctx_enrichments)
  pick("organism",c("human","mouse","mixed","other"))
  if(!is.null(out$species)&&is.null(out$organism)) {
    sp<-tolower(out$species)
    if(grepl("mouse|murine|mus musculus|mice",sp)&&!grepl("human|xeno",sp)) out$organism<-"mouse"
    else if(grepl("human|homo sapiens|patient",sp)&&!grepl("mouse|murine|xeno",sp)) out$organism<-"human"
  }
  ids<-ctx_lineage_ids()
  for(f in c("expected","unexpected")) {
    v<-unique(trimws(unlist(strsplit(txt(draft[[f]],2000),"[,;]"))));v<-ids[tolower(ids) %in% tolower(v)]
    if(length(v)) out[[f]]<-v
  }
  if(length(out$expected)&&length(out$unexpected)) out$unexpected<-setdiff(out$unexpected,out$expected)
  cols<-if(is.null(s)) character() else ctx_meta_columns(s)
  for(f in c("donor_field","condition_field","batch_field")) {v<-txt(draft[[f]]);if(nzchar(v)&&v %in% cols) out[[f]]<-v}
  e<-draft$evidence
  if(is.list(e)) for(f in intersect(names(e),names(out))) {q<-txt(e[[f]],240);if(nzchar(q)) ev[[f]]<-q}
  list(fields=out,evidence=ev)
}

# Offline keyword draft: used when the model is not available, and as a check on the model's draft.
ctx_extract_local <- function(text,s=NULL) {
  t<-gsub("\\s+"," ",text);lt<-tolower(t);d<-list();ev<-list()
  hit<-function(rx) {m<-regexpr(rx,t,ignore.case=TRUE,perl=TRUE);if(m>0) {a<-max(1,m-60);substr(t,a,min(nchar(t),m+attr(m,"match.length")+60))} else ""}
  mouse<-grepl("\\b(mice|mouse|murine|mus musculus|c57bl|balb)",lt,perl=TRUE);human<-grepl("\\b(patients?|human|homo sapiens|donors?)\\b",lt,perl=TRUE)
  xeno<-grepl("xenograft|pdx|humanized mice",lt)
  if(xeno) {d$species<-"mixed (xenograft)";d$organism<-"mixed";ev$species<-hit("xenograft|pdx|humanized mice")}
  else if(mouse&&!human) {d$species<-"mouse";ev$species<-hit("\\b(mice|mouse|murine|mus musculus|c57bl)")}
  else if(human&&!mouse) {d$species<-"human";ev$species<-hit("\\b(patients?|human|homo sapiens)\\b")}
  chem<-regmatches(t,regexpr("((10x Genomics|Chromium)[^;,]{0,70}?(?=\\s+(kit|and|was|were|according|following)\\b|[;,]|\\.\\s|\\.$|$)|Smart-seq ?[0-9]?|Drop-seq|inDrop|BD Rhapsody|Parse[^.;,]{0,30}|SPLiT-seq|Seq-Well)",t,ignore.case=TRUE,perl=TRUE))
  if(length(chem)) {d$chemistry<-trimws(chem);ev$chemistry<-hit(gsub("([][().+*?^$|\\\\])","\\\\\\1",chem))}
  mod<-c("RNA + ATAC"="multiome|scatac|atac","RNA + ADT"="cite-seq|adt|totalseq|antibody-derived tag","RNA + hashing"="hashtag|cell hashing|multi-seq|cmo","RNA + VDJ"="v\\(d\\)j|vdj|tcr sequencing|bcr sequencing|5' immune profiling")
  for(m in names(mod)) if(grepl(mod[[m]],lt,perl=TRUE)) {d$modality<-m;ev$modality<-hit(mod[[m]]);break}
  if(is.null(d$modality)) d$modality<-"RNA only"
  spec<-c(tumor="tumou?r|carcinoma|melanoma|cancer|til\\b|tils\\b|tumou?r-infiltrating",tonsil="tonsil",marrow="bone marrow",blood="pbmc|peripheral blood|whole blood",
          spleen="spleen|splenocyte",lymphoid="lymph node",lung="\\blungs?\\b|bal\\b|bronchoalveolar",liver="liver|hepat",kidney="kidney|renal",
          brain="brain|cortex|hippocamp|cerebell",pancreas="pancrea|islet",heart="heart|cardiac|myocard",adipose="adipose",culture="organoid|cell line|in vitro|cultured")
  for(k in names(spec)) if(grepl(spec[[k]],lt,perl=TRUE)) {d$specimen<-k;ev$specimen<-hit(spec[[k]]);d$tissue<-paste0(toupper(substr(k,1,1)),substring(k,2));break}
  enr<-c(cd8_t="cd8a?\\+|cd8 t[- ]cells? were (sorted|isolated|enriched|purified)|cd8 t[- ]cell (enrich|isolat|sort|purif)",cd4_t="cd4\\+(?!.{0,40}cd8)|cd4 t[- ]cell (enrich|isolat|sort|purif)",t_cell="cd3\\+|t[- ]cell (enrich|isolat|sort)|sorted t cells",b_cell="cd19\\+|b[- ]cell (enrich|isolat|sort)",myeloid="cd11b\\+|cd14\\+|myeloid (enrich|sort)",
         immune="cd45\\+|ptprc\\+|immune cells? (were )?(sorted|enriched|isolated)",epithelial="epcam\\+|epithelial (enrich|sort)")
  for(k in names(enr)) if(grepl(enr[[k]],lt,perl=TRUE)&&grepl("sort|facs|enrich|isolat|purif|magnetic|macs|gat",lt)) {d$enrichment<-k;ev$enrichment<-hit(enr[[k]]);break}
  if(is.null(d$enrichment)&&grepl("unsorted|without (sorting|enrichment)|whole[- ]tissue|total cells",lt)) {d$enrichment<-"unselected";ev$enrichment<-hit("unsorted|without (sorting|enrichment)|whole[- ]tissue|total cells")}
  if(identical(d$enrichment,"t_cell")) d$expected<-"T"
  if(identical(d$enrichment,"cd8_t")) d$expected<-paste(intersect(ctx_lineage_ids(),c("cd8_t","naive_cd8_t","cytotoxic_cd8_t")),collapse=",")
  if(identical(d$enrichment,"cd4_t")) d$expected<-paste(intersect(ctx_lineage_ids(),c("cd4_t","naive_cd4_t","treg","tfh")),collapse=",")
  ko<-regmatches(t,regexpr("[A-Za-z0-9-]+ ?(knock-?out|KO|deficient|-/-|fl/fl)[^.;]{0,80}",t,perl=TRUE))
  trt<-regmatches(t,regexpr("(treated with|received|administered|vehicle)[^.;]{0,100}",t,ignore.case=TRUE,perl=TRUE))
  mdl<-unique(trimws(c(ko,trt)));if(length(mdl)) {d$model<-paste(mdl,collapse="; ");ev$model<-mdl[1]}
  # Condition column: only when the text describes groups and a metadata column has a matching name.
  cols<-if(is.null(s)) character() else ctx_meta_columns(s)
  if(grepl("knock-?out|\\bko\\b|wild[- ]type|\\bwt\\b|genotype|treated|vehicle|versus|\\bvs\\.?\\b|control",lt,perl=TRUE)) {
    cc<-cols[tolower(cols) %in% c("genotype","condition","group","treatment","arm")]
    if(length(cc)) {d$condition_field<-cc[1];ev$condition_field<-hit("knock-?out|\\bKO\\b|wild[- ]type|genotype|treated|vehicle|versus|control")}
  }
  d$evidence<-ev
  ctx_validate(d,s)
}

ctx_prompt <- function(text,s=NULL) {
  paste0("Extract single-cell RNA-seq study context from the METHODS TEXT. Return ONLY one JSON object, no prose, with these keys ",
    "(omit a key or use \"\" when the text does not state it; never guess):\n",
    "species (free text, e.g. 'mouse (C57BL/6)'), tissue (free text), chemistry (platform and kit, e.g. '10x Chromium 3\\' v3'), ",
    "modality (one of: ",paste(ctx_modalities,collapse=" | "),"), question (the biological question in one sentence, no identifiers), ",
    "expected_cell_types (free text), organism (human | mouse | mixed | other), specimen (one of: ",paste(ctx_specimens,collapse=" | "),"), ",
    "enrichment (sorting before capture; one of: ",paste(ctx_enrichments,collapse=" | "),"), model (genotype, disease model, treatment, sorting gates), ",
    "expected (comma-separated IDs from: ",paste(ctx_lineage_ids(),collapse=", "),"), unexpected (same IDs; only if the text excludes them), ",
    "donor_field, condition_field, batch_field (exact names from METADATA COLUMNS, only if clearly implied), notes (caveats), ",
    "evidence (object mapping each filled key to a short verbatim phrase from the text that supports it).\n\n",
    "METADATA COLUMNS (names only): ",paste(if(is.null(s)) character() else ctx_meta_columns(s),collapse=", "),"\n\nMETHODS TEXT:\n",text)
}

ctx_parse_json <- function(x) {
  x<-paste(x,collapse="\n");a<-regexpr("\\{",x);b<-tail(gregexpr("\\}",x)[[1]],1)
  if(a<0||b<a) stop("The model did not return a JSON object.")
  jsonlite::fromJSON(substr(x,a,b),simplifyVector=FALSE)
}

# Model-assisted draft. Sends the methods text and metadata column names only (never data).
ctx_extract_model <- function(text,s=NULL,config=agent_config(),send=post_api) {
  sys<-"You extract study design facts from scientific methods text. Report only what the text states."
  user<-ctx_prompt(text,s)
  body<-if(config$style=="responses") list(model=config$model,instructions=sys,input=list(list(role="user",content=user)))
        else list(model=config$model,messages=list(list(role="system",content=sys),list(role="user",content=user)))
  bad<-model_guard_check(body,s)
  if(length(bad)) stop("Withheld: the request contained data that must not leave this computer (",paste(bad,collapse="; "),").")
  r<-send(config,body)
  out<-if(config$style=="responses") unlist(lapply(Filter(function(o) identical(o$type,"message"),r$output),function(o)
          lapply(Filter(function(y) identical(y$type,"output_text"),o$content),function(y) y$text)),use.names=FALSE)
       else r$choices[[1]]$message$content
  ctx_validate(ctx_parse_json(out),s)
}

# Draft = model draft when available (falling back to the offline keyword draft), stored for review.
ctx_draft_from_methods <- function(s,text,use_model=FALSE,config=agent_config(),send=post_api) {
  need(s,"loaded")
  if(!is.character(text)||length(text)!=1||!nzchar(trimws(text))) stop("Paste the methods text first.")
  if(nchar(text)>ctx_max_text) stop("Methods text is longer than ",ctx_max_text," characters; paste the relevant section only.")
  local<-ctx_extract_local(text,s);source<-"Offline keyword extraction"
  z<-local
  if(isTRUE(use_model)) {
    m<-tryCatch(ctx_extract_model(text,s,config,send),error=function(e) e)
    if(inherits(m,"error")) source<-paste0("Offline keyword extraction (model unavailable: ",conditionMessage(m),")")
    else {z<-m;for(f in setdiff(names(local$fields),names(z$fields))) {z$fields[[f]]<-local$fields[[f]];if(!is.null(local$evidence[[f]])) z$evidence[[f]]<-local$evidence[[f]]}
      source<-paste("Model",config$model,"(keyword extraction filled gaps)")}
  }
  ctx_store_draft(s,z,source)
}
ctx_store_draft <- function(s,z,source) {
  if(!length(z$fields)) stop("No study context could be identified in the text.")
  s$context_draft<-list(id=paste0("ctx",as.integer(Sys.time()),sample.int(999,1)),fields=z$fields,evidence=z$evidence,source=source,time=format(Sys.time(),"%Y-%m-%d %H:%M"))
  s
}
# Agent path: the model already read the methods text in the chat and proposes fields as JSON.
ctx_propose <- function(s,context_json) {
  need(s,"loaded")
  d<-tryCatch(jsonlite::fromJSON(context_json,simplifyVector=FALSE),error=function(e) stop("context_json must be a JSON object."))
  ctx_store_draft(s,ctx_validate(d,s),"Proposed by the agent from text in the chat")
}
ctx_draft_table <- function(d) {
  if(is.null(d)) return(data.frame(field=character(),value=character(),evidence=character()))
  lab<-c(species="Species",tissue="Tissue / system",chemistry="Chemistry",modality="Modality",question="Biological question",expected_cell_types="Expected cell types",
    donor_field="Donor column",condition_field="Condition column",batch_field="Batch column",organism="Species for marker panels",specimen="Specimen",
    enrichment="Sorting / enrichment",model="Experimental model / treatment",expected="Expected lineages",unexpected="Unexpected lineages",notes="Notes")
  f<-intersect(names(lab),names(d$fields))
  data.frame(field=unname(lab[f]),value=vapply(d$fields[f],function(v) paste(v,collapse=", "),""),
    evidence=vapply(f,function(k) if(is.null(d$evidence[[k]])) "" else d$evidence[[k]],""),stringsAsFactors=FALSE,row.names=NULL)
}
