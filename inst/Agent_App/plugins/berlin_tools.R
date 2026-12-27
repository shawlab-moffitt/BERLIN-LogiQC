# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
register_tool("list_berlin_resources","List BERLIN tissue-specific ScType resources, species-aware panels, custom sets/gates, original pathway library availability and optional installed packages.","loaded",list(),function(s,a)be_resource_catalog(s),FALSE)
register_tool("list_berlin_gene_sets","Find gene-set names and sizes using a literal query. For berlin_pathways, a query is required. No raw counts are returned.","loaded",
 list(source=str_param("Catalog tissue or panels/custom/berlin_pathways",40),query=ann_str_default("Literal case-insensitive search or all",120,"all")),
 function(s,a){z<-be_sets(s,a$source,a$query);list(n=length(z),sets=head(data.frame(set=names(z),genes=lengths(z)),100))},FALSE)
register_tool("run_berlin_sctype","Calculate BERLIN ScType-style cell and cluster labels on a copy of human-oriented tissue signatures. Context must be confirmed, markers measured. Review alongside SingleR, scGate and DE; no label assignment.","clustered",
 list(tissue=str_param("Exact tissue resource from list_berlin_resources",40),min_markers=num("Minimum observed variable positive markers",2,2,20,TRUE),
 min_cluster_score=num("Exploratory minimum mean cluster score, not probability",.25,0,5)),
 function(s,a)do.call(be_sctype,c(list(s),a)))
register_tool("run_berlin_marker_overlap","Compute intersection, coverage and Jaccard of qualifying positive cluster DE genes against BERLIN tissue, pathway, local panel or researcher gene sets. Descriptive, not an enrichment test.","clustered",
 list(source=str_param("Exact resource source",40),query=ann_str_default("Literal gene-set name search or all",120,"all"),min_fc=num("Minimum positive logFC",.25,0,5),min_pct=num("Minimum fraction detected",.1,0,1),max_p=num("Max adjusted marker p",.05,0,1)),
 function(s,a)do.call(be_overlap,c(list(s),a)))
register_tool("inspect_berlin_marker_overlap","Read up to 40 rows of measured marker overlap for one graph cluster or all.","clustered",
 list(cluster=ann_str_default("Cluster ID or all",40,"all")),function(s,a){x<-s$berlin$overlap;if(is.null(x))stop("Run overlap");z<-x$table;if(a$cluster!="all")z<-z[z$cluster==a$cluster,,drop=FALSE];list(table=be_bounded_overlap(z,40),total=nrow(z),caveat=x$caveat)},FALSE)
register_tool("run_berlin_dotplot","Measure mean normalized log expression and raw-count detection by graph cluster for 1–80 gene symbols, optionally grouped (one group per line, 'Group: A, B'). Missing genes are listed, not zero.","clustered",
 list(genes=str_param("Comma-separated gene symbols, or one group per line as 'Group: A, B'",3000)),function(s,a)be_dotplot(s,a$genes))
register_tool("score_berlin_cell_cycle","Run Seurat S/G2M scoring and phase assignment without regressing or deleting cells. Requires confirmed organism and marker coverage.","normalized",
 list(),function(s,a)be_cycle(s))
register_tool("run_berlin_tsne","Run tSNE from PCA as an additional visualization; do not use its geometry to optimize cluster labels.","embedded",
 list(dims=num("PCA dimensions",20,2,100,TRUE),perplexity=num("Perplexity, below (N-1)/3",30,2,100)),function(s,a)do.call(be_tsne,c(list(s),a)))
register_tool("compare_berlin_resolutions","Test 2–8 clustering resolutions on the current SNN graph, with cluster count and adjusted Rand index versus current. Does not adopt new labels or remove cells.","clustered",
 list(resolutions=ann_str_default("Comma-separated values 0.05–3",80,"0.2,0.5,0.8,1.0")),function(s,a)be_resolution(s,a$resolutions))
register_tool("run_berlin_custom_scgate","Run a human-registered, species-matched original BERLIN-format hierarchical scGate model ID. Never label or filter cells automatically.","clustered",
 list(id=str_param("Registered ID from list_berlin_resources",40),pos_thr=num("Positive gate threshold",.2,.01,1),neg_thr=num("Negative gate threshold",.2,.01,1)),function(s,a)do.call(be_run_gate,c(list(s),a)))
register_tool("inspect_berlin_export","Inspect export availability and dimensions only. Actual local export requires manual download.","loaded",
 list(),function(s,a)list(cells=ncol(s$object),genes=nrow(s$object),formats=c("Seurat RDS","metadata CSV","HTML report","cluster subset RDS"),h5seurat=ref_version("SeuratDisk"),reference_runs=length(s$reference$runs),resolution_sweep=!is.null(s$berlin$resolutions)),FALSE)
register_tool("score_berlin_doubletfinder","Optional DoubletFinder on a temporary object, separately by confirmed capture, with researcher-confirmed expected rate and explicit exploratory pK. Current adapter limits 100–6,000 eligible cells per capture. No cell deletion; compare with scDblFinder.","loaded",
 list(expected_rate=num("Expected rate exactly matching saved QC configuration",.05,.001,.3),pK=num("Exploratory neighborhood fraction; requires sensitivity review",.01,.005,.1),pcs=num("PCs",20,3,50,TRUE)),
 function(s,a)do.call(be_doubletfinder,c(list(s),a)))
register_tool("list_berlin_gate_signatures","List original BERLIN scGate marker-signature IDs and gene counts. Human-oriented without validated mouse orthology; negative signatures belong in hierarchical models.","loaded",list(),
 function(s,a){x<-be_original_signatures();list(table=head(data.frame(signature_id=names(x),marker_count=lengths(x)),100),total=length(x))},FALSE)
register_tool("run_berlin_signature_gate","Use one original BERLIN positive-only scGate signature as a gate on confirmed human data, no automatic labeling; negative signatures are blocked.","clustered",
 list(signature_id=str_param("Exact original signature ID",100),pos_thr=num("Positive threshold",.2,.01,1),neg_thr=num("Negative threshold",.2,.01,1)),function(s,a)do.call(be_legacy_gate,c(list(s),a)))
register_tool("preview_berlin_regression","Compare baseline and temporary-copy PCA covariate association after one measured covariate is regressed. Never adopt the regression, never optimize UMAP, and no biological preservation claims.","embedded",
 list(covariate=str_param("nCount_RNA, nFeature_RNA, percent.mt, S.Score, G2M.Score or cycle_difference",40),dims=num("PCs",20,3,50,TRUE)),function(s,a)do.call(be_regression_preview,c(list(s),a)))
register_tool("run_marker_dotplot","Draw a dot heatmap of the top upregulated markers of every cluster (adjusted p < 0.05, ranked by log2 fold change; dot size = % detected, colour = z-scored expression), with clusters labelled by identity. Needs find_markers.","clustered",
 list(top_n=num("Markers per cluster",3,1,10,TRUE)),function(s,a) be_marker_dotplot(s,a$top_n))
