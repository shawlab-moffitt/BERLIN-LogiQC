# BERLIN — Agent-assisted single-cell analysis workbench

[![License: BSD-3-Clause](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)](LICENSE)

Agent-assisted exploratory single-cell RNA sequencing analysis in R Shiny with a dedicated QC diagnostic and approval workflow.

BERLIN is a local-first prototype. Its distinguishing design is that the same typed tool registry is used by manual controls and an LLM agent. The model selects functions, R executes them, and the model receives a bounded summary of the actual result. It cannot execute arbitrary R or shell commands, access uploaded files directly, or invent tools.

## New: versioned 17-stage QC playbook

Start with **PLAYBOOK_IMPLEMENTATION.md** for the harmonized Claude × BERLIN workflow, coverage, structured decision protocol, version snapshots, ranking rubric and local tests. The core QC Workbench below remains available. The workbench is located in inst/Agent_App (or the extracted update bundle). See also **ANNOTATION_IMPLEMENTATION.md** for the context-aware cell identity workflow and safeguards.

## New: multi-method reference mapping

The new **Reference mapping** tab integrates actual optional SingleR (celldex and custom labeled references), scGate (local marker models and official model DB), Seurat anchor transfer to a trusted local tissue atlas, and Azimuth mapping to documented organ references. Agents can list compatible resources, run a supported method, compare prediction evidence and stage proposed identities. No tool can auto-approve a cell identity. See **REFERENCE_MAPPING.md** for installation, catalog, method distinctions, permissions and tests.

Install the optional SingleR/scGate dependencies separately: `Rscript install_reference_optional.R singler scgate`. Azimuth requires a compatible installation and is intentionally optional: `Rscript install_reference_optional.R azimuth`. No atlas download is bundled.

## Evidence-based cell identity annotation

The **Annotation** tab now also holds the reference-mapping methods, in three sections: **1 · Context & reference mapping** (context, scFlowGate, ranking, SingleR, scGate, Azimuth, Seurat transfer, functional programs, TAM subtypes, evidence comparison), **2 · Harmonized annotation** (harmonized labels and the gene evidence dot heatmap) and **3 · Cluster checks & approval**. Section 3 is not used to compute the harmonized labels (those come from the methods and functional programs in sections 1–2); the harmonized labels arrive there as proposals, and what you approve, change or reject there is what `final_cell_type` uses. Its header shows the section-2 label next to the current one and warns if they differ. When harmonized labels are staged, an older pending proposal (e.g. an earlier "Unassigned") is replaced, or withdrawn when the cluster has too few qualifying marker genes to stage a named label, so section 3 always shows the section-2 label until you review it; approved labels are never changed. Wherever this README says "Reference mapping → …", look in section 1.

- **Order of work:** run reference mapping first (step 2 of the Annotation tab: **Run scFlowGate**, then SingleR/scGate/Azimuth if wanted), then **Rank all clusters**. Survey and Autopilot follow the same order. Until a cluster has been reviewed or has a staged proposal, its label everywhere in the app (dot heatmap, tables, condition comparison) is the scFlowGate cluster call, marked "scFlowGate (not reviewed)"; the marker-ranking top label is used only when scFlowGate has not run or no gate passed. A run restricted to the sorted population is preferred over an unrestricted one.
- **Cluster under review:** a header that stays at the top of the Annotation tab shows the selected cluster (picker with ← / → to step through), a UMAP with that cluster highlighted, its cell count, current label and scFlowGate call. Candidates, evidence (3), staging (4) and decisions (5) are sub-tabs under it, so you always know which cluster you are judging.
- 52 curated identity panels and 8 independent functional state panels, with human and mouse marker variants and explicit limitations.
- Rank cell identities from positive cluster-versus-rest differential markers, core/supporting genes, same-cluster lineage-marker detection, incompatible-lineage co-enrichment, gene panel availability and a small experimental-context adjustment.
- The user confirms species, tissue, preparation, sorting/enrichment, model, expected/unexpected populations and study question. Context alone cannot create marker evidence.
- Each proposed hypothesis contains an explicit question about whether the cell type would occur in the experimental design. The scientist answers and records a decision and rationale in the Annotation tab. The API has no permission to apply labels.
- Export the current annotation ledger and full evidence/review history, including rejected and invalidated proposals. The final HTML report includes candidate evidence, state programs, questions and human decisions.

## Quick start

Use R 4.3+ with Seurat 5 (tested on R 4.4 with Seurat 5.1–5.5) and a normal R package installation environment.

```r
setwd("/path/to/BERLIN-LogiQC/inst/Agent_App")
source("install.R")
shiny::runApp(".", launch.browser = TRUE)
```

Alternatively, on a terminal from `inst/Agent_App`:

```bash
Rscript install.R
Rscript -e 'shiny::runApp(".", launch.browser=TRUE)'
```

1. Click **Load simulated demo**. It generates 400 simulated cells with a mixture of T-, NK-, B- and monocyte-like expression programs. These are artificial data, not patient data.
2. Open QC. Choose the capture metadata (the demo selects its simulated sample ID), preparation, and called-cell input. Run intensive diagnostics, preview a global or adaptive plan, review per-capture losses, and approve the exact plan. Then run normalization, PCA, clustering and markers.
3. Explore UMAP, cluster sizes and exact genes such as CD3D, NKG7, MS4A1 and LYZ. Open **Annotation**. Confirm experimental context, rank identities, use **Reference mapping** to compare available matched references, inspect cluster evidence, stage a proposal and answer whether the identity could occur in this experiment. Record a manual review before any label is applied.
4. Open Connectivity and run CellChat between the annotated cell types (see "Cell–cell communication (CellChat)").
5. Open Report and download HTML, Seurat RDS, marker CSV, link CSV and/or audit log.

The basic workflow and local mapping adapters do not need an LLM API key. Manual analysis uses the same validated functions as agent-directed execution, except applying a QC preview and reviewing a proposed cell identity are human-only. The QC challenge demo adds known artificial zero-depth, low-depth, high-mitochondrial, multiplet-like, stress and hemoglobin-enriched profiles.

## Configure the agent

The app supports two function-calling API protocols. Put **your own** values in your personal R environment file, outside the repository: run `usethis::edit_r_environ()` (or edit `~/.Renviron`), add the variables below, and restart R. `.Renviron.example` lists them and contains no secrets. (R reads a `.Renviron` in this folder only if R is started here, and a key file inside the repository risks being committed; `.gitignore` excludes it.)

### OpenAI Responses API (default)

```dotenv
BERLIN_API_STYLE=responses
BERLIN_API_BASE=https://api.openai.com/v1
BERLIN_MODEL=gpt-6-luna
BERLIN_API_KEY=your_api_key_here
```

The latest models may have different tool support; set BERLIN_MODEL to a model available in your API account that supports function calling. API billing is separate from a ChatGPT subscription. The Responses adapter requests `store=false` and carries function outputs and encrypted reasoning output in the next request for stateless continuation. This does not guarantee a provider's data retention or eligibility for regulated datasets.

### OpenAI-compatible chat endpoint (e.g. an internal vLLM deployment)

```dotenv
BERLIN_API_STYLE=chat
BERLIN_API_BASE=http://localhost:8000/v1
BERLIN_MODEL=your_served_model_name
BERLIN_API_KEY=your_api_key_here
```

Set `BERLIN_ALLOW_NO_KEY=true` only for an explicitly trusted local unauthenticated endpoint. The chat adapter posts to `/chat/completions`; the Responses adapter posts to `/responses`. The endpoint must implement native function calling (for vLLM, configure its model/tool-call parser and any required server flags). A server that merely supports plain chat text is insufficient. No arbitrary generated-code fallback is implemented.

Server-side settings intentionally cannot be changed from the browser to prevent arbitrary requests to a server's internal network. For hosted use, configure secrets via the hosting platform rather than a deployed .Renviron file.

In the app, expand **API & data-sharing settings**, read the disclosure, check the consent box, then type a request and Send. Examples:

- "Inspect current quality and suggest thresholds; do not filter."
- "Investigate quality problems and compare pooled versus capture-adaptive filtering; preview a conservative plan and stop for my review."
- "After I approve the QC preview, run the basic pipeline and then review cluster-specific QC."
- "Cluster again at resolution 0.8 using 15 PCs and find markers."
- "Inspect NKG7 and explain which clusters express it."
- "Screen connectivity with 15% detection in sender and receiver, then summarize the top candidates."
- "Rank marker-supported identities and propose a candidate for cluster 0. Ask if the identity could occur given my experimental design. Do not apply labels."

### Experimental context from a paper's methods

In **Playbook → Study context & design**, open **Fill from a paper's methods text**, paste the methods section and click **Draft context from methods**. It fills both the study context form (species, tissue, chemistry, modality, question, expected cell types, and which metadata columns are donor, condition and batch) and the Annotation context form (species for marker panels, specimen, sorting/enrichment, model/treatment, expected lineages). A table shows each drafted value next to the sentence that supports it. Nothing is saved: check the fields, then click **Save study context** and, in Annotation, **Confirm annotation context**. With API sharing on, the pasted text and the metadata column *names* (no values) go to the model; otherwise an offline keyword extraction is used. Values outside the allowed choices are left blank rather than guessed. You can also paste the methods into the agent chat and ask it to fill in the context (tool `propose_study_context`, which only drafts).

### Sorted populations: flagging potentially false identities

Set **Sorting / enrichment** in the Annotation context to the population that was sorted: **T-cell sorted**, **CD8 T-cell sorted**, **CD4 T-cell sorted**, B-cell, myeloid or epithelial. Any identity outside that population is then marked **potentially false** everywhere it appears:
- in the marker ranking, where it is down-weighted and its top label reads "(outside sort, potentially false)";
- in SingleR, scGate and reference comparisons, in a `sort_check` column;
- in proposals, where the review question explains why and one-click approval is turned off;
- in the agent's instructions.

Examples are NK, myeloid or CD4 labels in a CD8 T-cell sort. Nothing is excluded automatically: contamination, doublets, ambient RNA and marker overlap are listed as the likely explanations. For example, activated or exhausted CD8 T cells express NK-like genes such as *Nkg7*, *Klrd1* and *Gzmb*.

### Clustering and the differential-gene Excel export

Clusters are found, not set: a shared-nearest-neighbour graph is built from the top principal components (`FindNeighbors`, default k = 20 neighbours on 20 PCs) and partitioned with Louvain community detection (`FindClusters`, default resolution 0.5, fixed seed). Higher resolution gives more, smaller clusters. **compare_berlin_resolutions** reports the cluster count and agreement (ARI) across resolutions.

**Markers → All genes per cluster (Excel)** tests every gene in every cluster against all other cells (Wilcoxon, `FindAllMarkers`) with no detection, fold-change, p-value or cell-count filter, including down-regulated genes. The first sheet has all clusters with `cluster` as the first column; each cluster then has its own sheet, followed by an About sheet. Each row carries the cluster's cell type and whether it is human-reviewed, proposed or only top-ranked, and `cell_type_marker` flags genes from that cell type's marker panel: key markers that are upregulated (green), supporting markers (light green) and panel markers that are not upregulated (red, conflicting evidence). Requires the `openxlsx` package. This is separate from the filtered, upregulated-only marker table used for annotation.

### scGate: official human and mouse models

In **Reference → scGate**, click **Load official scGate models**. The official [scGate model collection](https://github.com/carmonalab/scGate_models) has separate human and mouse models that use positive and negative markers. It is downloaded once (after you authorize public reference downloads) and then reused from a local cache. **Run whole collection** runs every model of a collection together and gives one label per cell; cells passing none are *Unassigned*, and cells passing more than one are *Multi*. Use **HiTME** for mouse (T, NK, B, myeloid, stromal and other tumour-microenvironment types). For human, HiTME, PBMC, TME_HiRes, CD8_TIL (CD8 states such as TEX, TPEX, TRM) or CD4_TIL are mutually exclusive. The `generic` collections nest models (T cell, then CD8 T), so most cells come out as Multi when run together. The BERLIN marker-panel gates are positive-only fallbacks: on CD8 TILs they wrongly pass most cells as NK. scGate's own background cell-ontology download is turned off.

### Pre-downloading references (one time)

Run this once in R to fetch every public model and reference the app can use:

```r
setwd("~/Documents/GitHub/BERLIN-LogiQC/inst/Agent_App")
source("predownload_references.R")
```

Everything goes into the repository's `references/` folder (not committed to git; set `BERLIN_REF_DIR` to use another folder). The official scGate models are already there. It downloads:
- the official scGate models, human and mouse, if missing;
- the celldex SingleR references: HPCA, Monaco, Blueprint, DICE and Novershtern (human), ImmGen and Mouse RNA-seq (mouse);
- the ten Azimuth references, installed as SeuratData packages.

SingleR references are fetched through ExperimentHub and, if that fails, through `celldex::fetchReference()` (a different server). Edit `SPECIES`, `GET_CELLDEX` or `GET_AZIMUTH` at the top to fetch less; the Azimuth references are 0.3–3 GB each. The script skips anything already present, so re-running it retries only what failed.

After this, the app uses the downloaded references **without the download checkbox**, and **Survey all methods** also runs SingleR with the matching reference: Monaco for human blood or marrow, HPCA for other human tissue, ImmGen for mouse. Nothing about your data is uploaded; these are downloads only.

### scFlowGate: flow-cytometry-style gating (Shaw Lab)

**Reference → 4b · scFlowGate** gates each cell the way a cytometrist would: a CD45 split first, then lineage gates, then cell-type gates. The cell-type gates come from the lab's curated marker table, where each marker is backed by a key paper. Each marker is read as a kNN-smoothed pseudo-intensity and called negative (−), positive (+) or bright (++). Each cluster is also gated from its percent-positive profile and given a lineage QC status:
- **REVIEW**: mixed lineage, possible doublets, or markers that contradict the call;
- **NOTE**: a milder concern;
- **PASS**: no concerns.

The gate table follows the confirmed species:
- **Human:** 89 types.
- **Mouse:** 84 types in mouse gene symbols, with curated mouse markers. Examples are Ly6G for neutrophils, Siglec-F for eosinophils, Siglec-H for pDC, NK1.1/NKp46 for NK cells, I-A genes for MHC-II (C57BL/6 lack I-E), and Ly6C for monocytes.

The mouse table leaves out human-only populations (CD56 NK subsets, TEMRA, and others). It adds mouse-defined immature and mature NK cells, KLRG1hi terminal effector CD8 T cells and CX3CR1+ TIM-3+ effector-like exhausted CD8 T cells, each with its key paper.

**Candidate cell types** picks the context: blood, bone marrow, tissue/tumour, or all. With a sorted population declared, you can also test only the cell types inside the sort. Run once without this to check for contamination, and once with it for finer states.

Results go into the reference comparison table, including the `sort_check` column. The agent can run scFlowGate (`run_scflowgate`) and read the per-cluster QC (`get_scflowgate_summary`, aggregate only). The app uses an installed scFlowGate ≥ 0.4.0 if present, otherwise the copy bundled in the `scFlowGate` folder. `scFlowGate/extdata/mouse_gates_dropped.md` lists what the mouse table leaves out. Sparse markers such as *Tcf7* are under-read in 3′ data, so states that depend on them (e.g. TPEX) may be under-called.

### Normalization and batch integration (whole analysis)

Step 3 in the sidebar, **Normalization & integration**, chooses how the whole analysis is built:

- **SCTransform (v2)** (default) or **LogNormalize**.
- With SCTransform, **Integrate across batch** picks a metadata column (for example `sample`). SCTransform is fitted per batch, and PCA is integrated with **CCA** or **RPCA** (Seurat `IntegrateLayers`) or **Harmony** (needs the `harmony` package). The suggestion is the batch column from the study context, else the QC capture column, else a column named like `sample`, `capture`, `batch` or `orig.ident`. Choose **None** to skip integration.

**Harmony is the default integration method** (when the `harmony` package is installed). Integrating over the sample column gives clusters that are shared lineage and differentiation states across conditions (e.g. KO and WT), which is what makes a cluster-by-cluster comparison possible. Integration only shapes PCA, clustering and UMAP; per-cluster DE and composition in Condition comparison use the uncorrected RNA data, so KO/WT differences remain testable. Integration can hide a state that exists in only one condition: compare with the unintegrated UMAP in Embedding → Batch integration check.

**Expression values for markers and plots** (sidebar step 6): cluster markers, dot heatmaps, violins, per-cluster FindMarkers and markers per clustering level use the **RNA assay (log-normalized)** by default, or the **SCT assay (VST-corrected)** when chosen. When SCTransform ran per batch, the app runs `PrepSCTFindMarkers` so corrected values are comparable across samples. Pseudobulk DE always sums raw RNA counts. Each result records which values it used (dot heatmap subtitle, DE note, marker table). Agent tool: `set_expression_values`.

Two optional settings in step 3 handle other sources of variation:

- **Regress out**: covariates removed from the SCTransform residuals (or scaled data for LogNormalize) before PCA. Choose from cell-cycle scores (computed during normalization), QC metrics (`percent.mt`, `nCount_RNA`, `nFeature_RNA`) or any metadata column without missing values. For proliferation, **CC.Difference** (S − G2M) removes phase differences among cycling cells but keeps cycling and non-cycling cells apart; regressing S and G2M separately removes the proliferating population's distinct signal too.
- **Harmony: also correct for**: with Harmony, extra categorical factors (e.g. sex) are corrected together with the batch column. CCA and RPCA integrate over one column only.

The app warns when a choice would remove the biology you are testing: regressing or integrating over the comparison's condition (e.g. genotype), regressing S and G2M separately, or regressing a categorical factor (use Harmony for sample-like factors). On the CD8 TIL data, cell cycle and % mitochondrial correlate with the top 5 PCs at |r| = 0.46 and 0.60 without regression, and ~0 with it. The agent sets these with the `normalize` tool (`regress`, `harmony_vars`).

PCA, clustering and UMAP then use the SCTransform or integrated space for every later step (markers, annotation, consensus, reports, Autopilot and the survey). Markers, annotation scores, dot heatmaps and violins always use log-normalized RNA, which is also computed, as Seurat recommends for differential expression.

**Embedding → Batch integration check** compares the active, integrated clustering with an unintegrated clustering of the same SCTransform PCA. It shows UMAPs side by side (coloured by batch or cluster), cluster counts, cluster agreement (ARI), batch mixing (0 = each cluster from one batch, 1 = evenly mixed), the share of single-batch clusters, and a cross-table of unintegrated by integrated clusters. **Integration check (Excel)** downloads it. If the batch column is nested in (or identical to) a condition such as genotype, it warns that integration may remove real differences between those groups.

The agent sets this with the `normalize` tool (`method`, `batch_field`, `integration`) and reads the check with `compare_integration`. `glmGamPoi` makes SCTransform faster.

### Clustering at several resolutions

Step 5 clusters at every resolution in **Resolutions to keep** (default 0.2, 0.5, 1.0, 2.0) and keeps them all; **Active resolution** (default 0.5) is the level that markers, annotation, expression plots and the condition comparison use. **Embedding → Clustering levels** shows for each level the number of clusters, the smallest cluster, the mean silhouette width (separation in the clustering space, on up to 2,000 cells), how cleanly its clusters split from the level below, and agreement (ARI) with the level below. It draws a cluster tree (how clusters split from level to level) or the UMAP at each level, and **Top markers at this level** lists each cluster's top upregulated genes, so you can tell a real split (distinct markers) from over-splitting (the parent's markers again). **Make this level active** switches levels without reclustering; markers, proposals and comparison results are cleared as after reclustering. Every level is also a grouping in the Condition comparison tab, e.g. composition at 0.2 and per-cluster DE at 1.0.

**Autopilot and the survey use these settings too:** when you press **Survey all methods**, the values in the sidebar's steps 4–5 (PCA components, PCs for clustering, resolutions to keep, active resolution, neighbors) are taken with the run, the same way the normalization settings in step 3 are. Set them before you start. If the active resolution is not in the list it is added. After the run you can make another level active in **Embedding → Clustering levels**, without reclustering; markers, annotation proposals and comparison results are then cleared and need to be run again for the new level.

Marker lists used for this and for the agent marker reading are ranked by log2FC × (% in cluster − % elsewhere), keep genes detected in at least 25% of the cluster, and leave out unnamed predicted genes (Gm…, …Rik, ENSMUSG…, LOC…). The survey computes markers at all levels, and its evaluation pass recommends a level (`compare_cluster_levels`); changing it stays with you. Agent tools: `compare_cluster_levels`, `run_cluster_level_markers`, `set_active_cluster_level`.

### Agent reading of the marker genes

**Reference mapping → 7 · Ask the agent to annotate each cluster from its upregulated genes** sends each cluster's top 20 upregulated genes (log2FC, % detected in the cluster and elsewhere) and the study context to the model, which names the most specific cell type and state the markers support, with confidence, key markers and a short rationale, and flags lineages outside a sorted population. The result is stored as the annotation method **Agent marker reading** and joins the consensus table with the other methods. Only gene names and summary numbers are sent. Agent tool: `run_agent_marker_annotation`.

### Functional programs in the final Seurat object

**Reference mapping → Functional programs** scores every cell for a library of programs: the T-cell states (stemness / self-renewal, naive / central memory, cytotoxic effector, effector-like CX3CR1+, progenitor exhausted, terminally exhausted, tissue-resident memory, proliferation, interferon response) and general programs (early activation NR4A/AP-1, inflammatory NF-kB/TNF, stress / heat shock, hypoxia / glycolysis, MHC-II antigen presentation, oxidative phosphorylation). Add your own as `Name: GENE1, GENE2, GENE3`. Scores are UCell (rank-based) when installed, else Seurat module scores, on the chosen expression values. Gene sets are in `knowledge/lineage_gene_sets.csv`.

Each cluster's **prioritized program** is the one most raised relative to the other clusters (z of cluster mean scores, at least 0.5), with a second program; each cell also gets its own top program (at least 1 SD above average). Columns written to the object: `functional_program`, `functional_program_2nd`, `functional_program_cell`, `final_cell_type` (your approved label, else the pending proposal, else the top-ranked identity), `final_cell_type_status`, `final_identity_program` (e.g. "CD8 T cell · Stemness / self-renewal (TCF1+)") and one `prog_<program>` score per program. The final-cell-type columns refresh at export, so approving identities later is reflected in the downloaded RDS. The survey and Autopilot score the default programs, and the three-agent debate sees each cluster's prioritized programs. Agent tools: `score_functional_programs`, `get_functional_programs`.

### Macrophage functional subtypes

**Reference mapping → Macrophage functional subtypes** applies the TAM nomenclature of Ma, Black & Qian ([Trends Immunol 2022;43:546-563](https://doi.org/10.1016/j.it.2022.04.008)) to macrophage-like clusters. It scores the seven subsets from the paper's Table 1:

| Subset | Function (from the paper) |
|---|---|
| IFN-TAMs (interferon-primed) | Immunosuppressive despite an M1-like profile: Treg recruitment, T-cell exhaustion, tryptophan degradation |
| Reg-TAMs (immune regulatory) | T, NK and CD8 suppression; antigen presentation and checkpoint pathways |
| Inflam-TAMs (inflammatory cytokine-enriched) | Chemokines that recruit and regulate immune cells (e.g. neutrophils) |
| LA-TAMs (lipid-associated) | Phagocytosis, complement, lipid metabolism, ECM remodelling, immunosuppression |
| Angio-TAMs (pro-angiogenic) | Angiogenesis, hypoxia / HIF signalling, metastasis |
| RTM-TAMs (resident-tissue macrophage-like) | Kupffer-, alveolar-, microglia- and interstitial-like resident programs |
| Prolif-TAMs (proliferating) | Cell cycle |

The gene lists keep the table's genes, with its slash shorthand expanded (CCL2/3/4 → CCL2, CCL3, CCL4) and evident typos corrected (AOPE → APOE, FLOR2 → FOLR2, MACRO → MARCO, IL-10 → IL10, IL8 → CXCL8). RTM-TAMs combine the Kupffer-, alveolar-, microglia- and interstitial-like lists; the metallothionein-like variant is left out because its interferon genes overlap IFN-TAMs. The paper's mouse lists are short (Angio-TAMs has 5 genes), so mouse sets are its mouse genes plus its human genes in mouse case, leaving out human-only genes (HLA, CCL3L1, CXCL8, S100A12…). All lists are in `knowledge/lineage_gene_sets.csv` under "TAM subtypes (Ma 2022)".

**Auto** uses clusters annotated as macrophage, monocyte or myeloid, else clusters with a high macrophage core score (CD68, CSF1R, C1QA/B/C, MRC1, CD163, APOE, ADGRE1…); you can choose clusters instead. Within those cells each signature is scored with UCell; a cell's subtype is the signature most raised relative to the other macrophage-like cells (z ≥ 0.5), else **Mixed / unpolarized**; a cluster's subtype is its most common cell subtype (at least 25% of cells). Columns written: `tam_subtype` (cluster), `tam_subtype_cell`, and one score per subset (`tam_IFN`, `tam_Reg`, `tam_Inflam`, `tam_LA`, `tam_Angio`, `tam_RTM`, `tam_Prolif`); other cells stay empty. Compare subtype shares between conditions with `tam_subtype_cell` in the Metadata tab or Condition comparison. The survey and Autopilot run it when macrophage-like clusters exist. Agent tools: `score_tam_subtypes`, `get_tam_subtypes`.

### Final consolidation: one agent or a three-agent debate

Choose **Final annotation consolidation** in the agent panel:

- **1 agent reviews all evidence**: one tool-using agent reads the consensus, inspects disagreements and proposes an identity for every cluster.
- **3 agents debate**: a *marker biologist* (marker genes and known biology), a *reference-mapping analyst* (agreement among the methods) and a *skeptical reviewer* (doublets, low quality, contamination, labels outside the sort, over-splitting) each label every cluster independently from the same evidence; each then sees the other two and revises, answering the strongest opposing point; a chair writes the final table. A label is final only when at least two panelists support it; otherwise the cluster is proposed as Unassigned. If the chair fails, a majority vote by lineage decides. That is 7 model requests per run.

Both run the agent marker reading first if it has not run. **Consolidate a final identity for every cluster** (Reference mapping → 7) starts it, and survey or Autopilot evaluation runs it at the end. The debate's final table (with each panelist's label and how many changed their mind) is shown under the button and in the chat, and its identities are staged as proposals: you approve them on the approval card or in Annotation. Agent tool for reading the result: `get_annotation_debate`.

### Harmonized final annotation (methods + functional programs)

One label per cluster, built as **identity · state**, e.g. `CD8 T cell · Stemness / self-renewal + Naive / central memory`. It is the default way to finish annotation ("Final annotation consolidation" → Harmonized) and runs in the survey and Autopilot.

- **Identity: what the cells are.** Every method's call (scFlowGate, scGate, SingleR, Azimuth, agent marker reading, marker-panel ranking) is mapped to a coarse lineage. The identity is the lineage most methods agree with; a generic T call agrees with CD8, CD4 and γδ T.
  - A finer label (e.g. a SingleR fine type) is kept only when it separates clusters. A label that the same method gives to more than half of the clusters cannot tell them apart, so the lineage name is used instead (on the CD8 TIL data, scFlowGate's "effector-like exhausted" call for nearly every cluster is dropped this way).
  - A declared sort (e.g. CD8 T-cell sorted) turns a generic T call into the sorted lineage, and fills clusters no method resolved, at low confidence. A consensus outside the sort is kept and flagged as possible contamination.
  - **Unassigned** only when methods disagree on lineage with no majority.
- **State: what the cells are doing.** The functional program most enriched in the cluster relative to the other clusters (z ≥ 0.5), plus the second one if it also passes; TAM subtype for myeloid clusters. Relative enrichment is what separates clusters of one lineage.
- **Confidence:** high = 3 or more methods, or 2 that are at least 2/3 of the methods that resolved the cluster; medium = 2 methods, or 1 that matches the sort; low otherwise. One step lower with a scFlowGate REVIEW (mixed lineage / possible doublets) or outside-sort flag. Each row lists the evidence used for identity and state.
- **AI review:** one model request sees the rule-based table, the context and each cluster's top markers (aggregates only) and may sharpen a name or state, with the markers it used and a reason. It cannot turn a cluster that two methods or the sort resolved into Unassigned.
- The labels are then **staged as proposals** (approval card / Annotation tab), citing marker genes that pass the positive-DE test. A cluster with fewer than two such genes is shown but not staged; review it in the Annotation tab. Nothing is approved for you.
- Written to the object: `harmonized_label`, `harmonized_identity`, `harmonized_state`, `harmonized_confidence`; `final_cell_type` uses your approved label, else the pending proposal, else the harmonized label.
- Annotation tab → **2 · Harmonized annotation**: *Harmonize (rules only, no model)* or *Harmonize + AI review, stage for approval*; table and CSV. Agent tools: `harmonize_annotation` (stage=yes|no), `get_harmonized_annotation`. The three-agent debate also sees the harmonized label, and its chair now gives the lineage name rather than Unassigned when panelists agree on lineage but not on the finer type.

### Annotation per clustering resolution

Every cluster-level annotation column is written twice: once without suffix, always describing the **active** resolution (`harmonized_label`, `final_cell_type`, `functional_program`, ...), and once named after the resolution it describes, e.g. `harmonized_label_res_0.5`, `final_cell_type_res_0.5`, `functional_program_res_0.5` (resolutions as 0.2, 0.5, 1.0, 2.0). Switching the active level keeps the `_res_` columns of every level; reclustering removes them, because the clusters change.

**Harmonized annotation at every resolution** (Annotation → 2 · Harmonized annotation → *Annotate all resolutions*; optional) annotates each kept resolution on its own clusters with the same rules: markers, marker-panel ranking, cell-level reference calls (re-summarized for that level's clusters), program enrichment and the harmonization rules are recomputed per level. Tick *AI review at each level* to add the model review per level. Results go into `harmonized_label_res_<r>`, `harmonized_identity_res_<r>`, `harmonized_state_res_<r>`, `harmonized_confidence_res_<r>`, `functional_program_res_<r>` and `final_cell_type_res_<r>`, with a UMAP per resolution and a table (CSV). The active resolution keeps the annotation you reviewed; the other levels are unreviewed proposals for comparison (nothing is staged or approved). Cluster-level runs (agent marker reading, SingleR in cluster mode) belong to the active level and are not carried over. Two modes: **Full** (default; markers and marker-panel ranking recomputed per level, about 30 s per level for 3,000 cells) and **Fast** (no markers or ranking; identity from the cell-level reference calls re-summarized per cluster, state from program enrichment; about 1 s per level). Fast mode uses a stricter finer-label rule (at least two methods agreeing on the lineage, and the label covering no more than half of the cells); the active level's rules are unchanged. On the mouse CD8 data, fast mode matched full mode on 38 of 42 clusters at resolutions 0.2, 1.0 and 2.0; the 4 that differed rest on a single method and are low confidence. **Survey and Autopilot annotate the other kept resolutions automatically** (full mode, rules only) right after the harmonized annotation of the active level. Each level's clusters are also stored as `cluster_res_0.2`, `cluster_res_0.5`, `cluster_res_1.0`, `cluster_res_2.0`, matching the annotation columns (Seurat's own `RNA_snn_res.*` columns are kept). Agent tools: `harmonize_all_levels`, `get_harmonized_levels`. On the mouse CD8 data, resolution 2.0 splits off a 177-cell cluster called *Myeloid cell · Antigen presentation* and an 18-cell *CD4 T cell* cluster (both flagged outside the CD8 sort, single-method support): small contaminating populations that the coarser levels absorb.

### Genes supporting each label (dot heatmap)

Annotation → **2 · Harmonized annotation** → *Draw gene evidence dot heatmap*. For every cluster it lists the genes that should support its harmonized label and tests each one:
- **Identity genes:** the lineage gene set(s) of the cluster's identity (e.g. CD8 T cells + T cells (pan); mouse or human symbols by the data). They agree when detected in at least 25% of the cluster's cells.
- **State genes:** for each program in the cluster's state, the genes of that program's set that are most raised in the clusters carrying it (default 3 per program). They agree when z ≥ 0.5 across clusters (relative enrichment) and detected in at least 10% of cells.
- **Key markers:** up to 2 per cluster from the AI review, tested like state genes.

The dot heatmap shows clusters (with their harmonized labels) against genes grouped by block; colour = mean expression z-scored across clusters, size = % detected. A **black ring** marks a gene that is expected for that cluster's label and supported; an **orange ring** marks one that is expected but not supported. The table gives, per cluster, identity and state genes supported (e.g. 7/8, 3/4), a support score (fraction of expected genes supported) and the genes behind it. **Split by genotype or treatment:** choose a column in *Also split by* (it defaults to the condition of the confirmed comparison design, e.g. KO vs WT) and the same genes are drawn per cluster × group: each cluster gets one row per group, z-scored across all cluster × group rows, with the same rings applied per row. The support table gains one score per group (e.g. `support_KO`, `support_WT`), so a label supported in one genotype but not the other stands out. Groups with fewer than 10 cells in a cluster are left out; the CSV has the pooled and per-group rows. Agent tool: `run_annotation_gene_evidence` (n_per_program, split).

### Final annotation: consensus across methods

**Reference mapping → 7 · Evidence comparison** shows a **Consensus across methods** table. For each cluster it gives every method's call (marker ranking, scFlowGate cluster call and QC status, scGate, SingleR, Azimuth), the consensus lineage, how many methods agree, a suggested label and flags (REVIEW, outside sort). Different label names are compared by coarse lineage, and a generic T call agrees with CD8 or CD4 T. Ties go first to a lineage inside a declared sort, then to calls from reference methods over marker ranking alone.

**Ask agent to propose a final identity for every cluster** has the agent read this table, inspect only the clusters where methods disagree, and propose one identity per cluster. Clusters where fewer than two methods agree, or with an unexplained flag, are proposed as "unassigned". It ends with a final annotation table. The evaluation pass after a survey or Autopilot ends with the same step. The labels stay proposals until you approve them on the approval card ("Approve all") or in the Annotation tab. The agent tool is `get_annotation_consensus`.

### Expression plots: dot heatmap and violins

**My gene list (grouped):** up to 80 genes, either comma separated or one group per line as `Group: Gene1, Gene2`; an R list such as `markers <- list(B_Cells = c("Cd19","Ms4a1"), ...)` can be pasted as is (curly quotes are fine). Groups become column headings. The default is a 14-group mouse immune panel (Pan immune, B, T, CD4 T, CD8 T, NK, myeloid, monocytes, macrophages, DC, cDC1, cDC2, pDC, neutrophil); symbols are converted for human data. SCpubr leaves out genes detected in very few cells, so when it would drop any measured gene the basic style is drawn instead (with the same group headings) and the subtitle says so; genes not measured at all are listed under the plot.

**Rows of the dot heatmap:** *Rows: group by* chooses any metadata column (cluster with identity by default, or e.g. `harmonized_label`, `cluster_res_1.0`, sample). *Then split by* gives each group one row per genotype/treatment (e.g. `3 · CD8 T cell | KO`, `3 · CD8 T cell | WT`); it defaults to the condition of the confirmed comparison design. Colour is z-scored across all rows shown; rows with fewer than 10 cells are left out. The table and CSV follow the rows shown, with a cell count per row. (The gene evidence dot heatmap in Annotation → 2 · Harmonized annotation has the same split, with support rings.)

The **Expression plots** tab draws:

- **Dot heatmap** of one of three gene choices:
  - **Lineage gene sets** (the default): 35 preset lineage and cell-state sets (T, CD4, CD8, Treg, γδ, NK, ILC; naive, cytotoxic, effector-like, progenitor and terminally exhausted, tissue-resident, proliferation, interferon; B and plasma cells; monocytes, macrophages, DC subsets, neutrophils, mast cells; erythroid, platelets; endothelial, fibroblasts, pericytes, epithelial, melanocytic, ovarian; mitochondrial/stress). Mouse or human symbols are used to match the dataset. The sets are in `knowledge/lineage_gene_sets.csv`, which you can edit.
  - **Top markers per cluster**: each cluster's top upregulated markers (adjusted p < 0.05, detected in at least 25% of the cluster, ranked by log2FC × detection difference, unnamed predicted genes left out, each gene once). The survey and Autopilot draw this one automatically.
  - **My gene list**: up to 30 genes.
  
  Genes are grouped under their set or cluster. Dot size is the % of cells in the cluster with the gene detected; colour is expression, z-scored per gene across clusters by default (or mean log expression). Clusters are labelled with their reviewed, proposed or top-ranked identity, marked **[outside sort]** when a sorted population is declared.
- **Violin plots** of up to 12 genes (filled from the latest dot heatmap), grouped by cluster or any metadata column and optionally **split by** a condition such as KO vs WT.
- **Genes on UMAP**: up to 9 genes, one square panel each with expressing cells drawn on top, optionally split by a condition (e.g. KO vs WT, same colour scale within a gene), with a table of mean expression and % detected per cluster for every gene.

With **SCpubr** installed (`install.packages(c("SCpubr","viridis","forcats"))`), plots use SCpubr's `do_DotPlot` and `do_ViolinPlot`. **Style → Basic** gives the plain version, which is also used if SCpubr can't draw. Plots download through **Download figure** (see below), and the dot heatmap table as CSV. Agent tools: `run_lineage_dotplot`, `list_lineage_gene_sets`, `run_marker_dotplot`, `run_berlin_dotplot`.

### Downloading figures (PNG, PDF, SVG, TIFF)

Every figure has a **Download figure** button under it. It opens one dialog: format (PNG, PDF, SVG or TIFF with LZW compression), width and height in inches, cm or mm, and resolution in dpi for PNG/TIFF (72–1200; 300 is the default, 600 for line art). Size starts at the figure as shown on screen, or at a figure-specific size for the dot heatmap, violins, genes on UMAP, composition and volcano plots. The file is redrawn by the same code as the on-screen figure, so it matches what you see. PDF and SVG are vector files; install `svglite` (`install.packages("svglite")`) for SVGs whose text stays editable in Illustrator or Inkscape (without it, R's built-in SVG device is used, which turns text into outlines). UMAPs with tens of thousands of cells give large SVGs; PNG/TIFF at 300–600 dpi or PDF are smaller.

### Condition comparison: treatment or genotype

The **Condition comparison** tab compares two groups, such as KO vs WT or treated vs vehicle:

1. **Experimental design.** Choose the condition column, the reference and test groups, and the biological replicate column (mouse, donor or sample), and describe each group. **Save to experimental design** writes the condition and replicate columns into the study context (Playbook) too, so the design audit, the report and the agent all use the same design. The tab suggests a design from the study context and column names, with a control-like group (WT, control, vehicle, untreated…) as reference. It shows cells and replicates per group, and warns when there are fewer than 2 replicates per group.
2. **Cell groupings (optional).** Merge clusters, identities or metadata levels into named groups, one per line (`Tpex: 0, 1`). Unlisted levels go to a group you name ("Other"). Groupings built on clusters are cleared when you recluster.
3. **Composition.** Stacked bars of the share of each cluster, identity, grouping or metadata level, one bar per replicate (faceted by condition) or per condition. A second layout shows each condition's share within each group, normalized to each condition's total cells (50% = no enrichment). With 2+ replicates per group it tests each group's proportion across replicates (t-test on arcsine-square-root proportions per replicate, as in propeller; BH-adjusted).
4. **Differential genes within each group.** For each cluster (or identity, grouping or metadata level), test vs reference:
   - **Pseudobulk across replicates (edgeR)**, recommended: counts are summed per replicate, then edgeR quasi-likelihood. Needs 2+ replicates per group, each replicate in one group.
   - **Cell-level Wilcoxon**, exploratory: p-values are inflated because cells from one animal are not independent.
   
   The summary gives significant genes up and down per group; pick a group for its volcano plot and full table. **All results (Excel)** has the design, the summary, every group's full unfiltered table and the composition.

The survey and Autopilot run composition and DE by cluster once a design is saved. Agent tools: `get_condition_design`, `define_cell_grouping`, `run_composition`, `run_condition_de`, `get_condition_de_genes`. The agent cannot set the design, and it sees counts, statistics and gene names only, not replicate names. The HTML report has a Condition comparison section.

### Metadata explorer

The **Metadata** tab works on the per-cell table (every metadata column plus cluster and identity):

1. **Browse and search.** Choose the columns to show, type in the search box, or filter under each column header (drop-down lists for categories, sliders for numbers). It shows how many cells match. **Save subset** stores the filtered cells under a name, with a record of the filters used. Download the filtered rows as CSV or those cells as a Seurat RDS. Choose **Cells → Subset** to restrict the table, summaries and tests to a saved subset. Each subset is also a grouping (subset vs other) in the Condition comparison tab.
2. **Summarize a column.** Counts and percentages for a category, or mean, median and quartiles for a number, optionally split by another column, with a stacked bar or violin plot.
3. **Test for enrichment.**
   - **Category vs groups** (e.g. clusters across conditions): observed vs expected cells, a one-vs-rest Fisher's exact test (odds ratio, BH) for every group and category, and a chi-square test; drawn as a heatmap of log2 observed/expected.
   - **Number vs groups** (e.g. % mitochondrial by cluster): each group vs the rest (Wilcoxon, BH) and Kruskal-Wallis.
   - Cell-level tests treat cells as independent, which overstates significance. With a **Replicate** column (mouse, donor, sample), the tab also tests per-replicate proportions (t-test or ANOVA on arcsine-square-root proportions); report this one when replicates exist. On the CD8 TIL data, cluster 0 is enriched in KO at cell level (p = 9e-6) but not across mice (p = 0.39, 2 vs 2).

Barcodes stay on this computer; the agent can list columns and run summaries and tests (`list_metadata_columns`, `summarize_metadata`, `test_metadata_enrichment`), which return counts and statistics only.

### Where the BERLIN extensions are

The BERLIN tools sit in the workflow tabs they belong to:

| Tool | Tab |
|---|---|
| Several 10x captures | Sidebar step 1, **Load several 10x captures** |
| DoubletFinder; cell cycle and regression sensitivity | QC |
| Resolution comparison; tSNE; batch integration check | Embedding |
| Marker overlap with gene sets (Jaccard) | Markers |
| ScType; custom hierarchical scGate models | Reference mapping |
| Seurat RDS (all results), metadata CSV, H5Seurat, cluster subset | Report |

### When a tool fails

The agent is told why a tool failed when the reason is one of the app's own fixed messages, such as a missing stage ("needs the 'loaded' stage; the current stage is 'empty'"), invalid arguments, or a missing prerequisite. Anything else (file paths, package internals, data) stays on your computer, and the model gets a generic message. The agent:
- is offered only tools usable at the current stage, with the list updated as the stage advances;
- never re-runs a call that already failed with the same arguments;
- stops after three failures in a row, telling you the reason (for example, that no dataset is loaded).

### Autopilot: run everything without stopping

**Autopilot** is the default mode in the survey box: press **Survey all methods** to run it, or pick another mode first if you want to approve QC yourself. Choosing Autopilot is your approval for its default decisions, and the run goes from the loaded data to annotation without stopping:
- **QC:** it previews and applies the adaptive QC plan.
- **Annotation context:** it confirms the context, using a methods-text draft if you made one. Otherwise it infers the species from the gene-symbol case and leaves specimen and sorting as unknown.

It then runs every method, and the model evaluates once at the end if data sharing is on. Afterwards the chat lists each decision (⚠ marks ones to check, e.g. an inferred species or a QC plan removing over half the cells), how to undo it, and anything not run with the reason. Identity labels are still only proposed. Each decision is recorded in History with origin "autopilot".

A **Next** line under the connection status always shows where the analysis is and the one thing to do next. Pressing a step's button too early now explains what is needed first instead of "Required workflow stage".

### Step limits

Each agent request stops with **[PAUSED]** (press Continue to carry on) when it reaches a limit. To raise a limit, add the line to `~/.Renviron` (`usethis::edit_r_environ()`), then restart R:

| Variable | What it limits | Default | Maximum |
|---|---|---|---|
| `BERLIN_MAX_ROUNDS` | model rounds per chat request | 30 | 100 |
| `BERLIN_MAX_CALLS` | tool calls per chat request | 60 | 200 |
| `BERLIN_EVAL_ROUNDS` | rounds in the evaluation pass after a survey or Autopilot | 15 | 100 |
| `BERLIN_STEP_EVAL_ROUNDS` | rounds in each per-phase check (Evaluate each step) | 5 | 50 |

Evaluation passes may ask for several read-only inspections in one round.

### Session log (for troubleshooting)

**⬇ Download session log** (agent panel, or the History tab) saves a readable Markdown file covering:
- where the analysis is and the next step;
- the last survey or Autopilot run, with every step done, skipped or failed and the reason, the stop reason, and Autopilot's decisions;
- the full executed-analysis log, with origin (you, agent, survey or autopilot), status and error messages;
- the agent's steps;
- the chat;
- settings (mode chosen, model, data sharing, limits);
- app commit and package versions.

It contains no expression values, cell barcodes or API key. Send it when something gets stuck.

The app also writes a **real-time event log** as things happen, so a run that stops or hangs still leaves a record. It has one line per event:
- button presses, with the mode, data-sharing and busy state;
- every tool run, with its origin, status and the exact error;
- every prompt sent to the model, the tools offered and the tool calls made;
- every Autopilot attempt and decision;
- survey skips.

The file is kept on your computer in the repository's `log/` folder (`BERLIN-LogiQC/log/session_*.log`, the 30 most recent are kept; the folder is not committed to git; set `BERLIN_LOG_DIR` to use another folder), and its last 400 lines are included in the session log.

### Survey all methods: evaluate after, or evaluate each step

**Survey all methods** in the agent panel runs every applicable method locally, in stage order, through the same tool dispatcher and audit log the agent uses. The survey itself makes no model calls. Pick one of three modes:
- **Evaluate after (fast, fewest tokens):** the survey runs everything, then one model pass reads all the results together. In this pass the model can only inspect results and propose identities, so it cannot re-run methods. Proposals still need your approval.
- **Evaluate each step (for low-quality data):** after each phase (QC, then clustering, then annotation), the model gets a short read-only check of that phase. Its first line must be **[CONTINUE]** or **[STOP]**. On [STOP], the survey halts and says what to fix before later steps build on a problem, such as a failed capture, mostly low-quality cells, or clusters driven by depth.
- **No model evaluation:** survey only. Without data sharing turned on, both evaluation modes fall back to this.

**What runs at each stage:**
- **Before QC is applied:** playbook audit, QC diagnostics, QC candidate comparison and an adaptive preview. The survey then **stops for your QC approval**.
- **After approval:** normalization, PCA, clustering/UMAP, the multi-resolution comparison, markers, cluster QC, identity ranking, scFlowGate, the official scGate collection (if already downloaded or downloads are authorized) and the method comparison.

**Never run by the survey:**
- Steps that need your decision: applying QC, approving identities, and doublet scoring, which needs your expected doublet rate.
- Integration, which needs a choice of batch column.

The live feed shows every step, with the time it took or the reason it was skipped. The survey record is part of the context the model sees (tool names and status only).

### Approving from the agent panel

Applying a QC plan and approving a cell identity stay human-only: the agent cannot call those tools. When the agent stops at one, an approval card appears in the agent panel: **Approve QC plan** shows the cells kept and removed, and **Cell identities for your review** lists each proposed identity with **Expected: apply label** or **Leave unassigned** (plus **Approve all** when several are eligible). Proposals with weak, conflicting or exception-level evidence are not offered one-click approval and must be reviewed in the Annotation tab. With **Let the agent continue automatically after I approve** ticked (the default), the agent then carries on to the next stage, so "Run through the entire analysis" needs only your approvals. One-click identity approval records the answer "expected in this design"; use the Annotation tab when a more specific answer or note is needed. The simulated demo is loaded with its annotation context already confirmed (simulated PBMC-like data with human gene symbols, expecting T, NK, B and myeloid cells, so SingleR and scGate references for human can be tried on it), so it does not ask about the experimental design.

### Live activity feed

While the agent works, a **"What the agent is doing"** feed in the agent panel updates step by step: the model's reasoning summaries (when provided), each tool it runs with its key settings and the resulting cell/cluster counts, refused or blocked steps in red, and small plots after QC, PCA, clustering, gene inspection and ligand-receptor steps (click to enlarge). The main view switches to the matching tab as each step finishes; untick **Switch tabs to follow the agent** under the Send button to stay put. The feed is local display only and sends nothing to the model provider. Full plots and tables refresh when the request finishes.

### Session memory and decision trace

Within a session the agent keeps the full record of its work. Every request's tool calls (with validated arguments), tool results, reasoning summaries and answers are stored in the analysis state (`s$agent`) and replayed to the model on each later request, so it can build on earlier steps and stay consistent with earlier decisions. The current aggregate context is still sent fresh each time and takes precedence over older results.

- **History → Agent decision trace** shows every step; download it as CSV or JSON. The HTML report includes it.
- Reasoning: with the Responses API and reasoning models (gpt-5*, o-series) the app requests readable reasoning summaries (`BERLIN_REASONING_SUMMARY=auto`; set it empty to disable) and carries the encrypted reasoning between requests. For compatible chat servers, `reasoning_content` is recorded if the server returns it but is not sent back.
- `BERLIN_HISTORY_CHARS` (default 600000) caps how much earlier history is sent to the model. If exceeded, the oldest tool outputs are shown to the model as omitted, then old reasoning, then the oldest requests. The local trace is never trimmed.
- Loading a new dataset keeps the trace but starts fresh model memory. "Start a new dataset" clears both; download the trace first.
- Failed requests are recorded with their partial steps.

### Connection check and agent limits

When the app starts it checks the API connection with your key (it lists the provider's models; no analysis data is sent). The status line at the top of the agent panel then shows **Connected** in green, or a red message naming the problem: no key, key rejected, model not available to this key (for example a retired model, with suggested alternatives), quota/billing, or provider unreachable. The data-sharing box is ticked automatically only when the check passes; use **Re-check** after fixing settings. Servers without a model list (some vLLM setups) are treated as reachable but unverified.

Each request may use up to 30 model rounds and 60 tool calls by default (set `BERLIN_MAX_ROUNDS` / `BERLIN_MAX_CALLS`; capped at 100 / 200) as a cost and runaway guard. If the agent reaches a limit it pauses rather than stopping: its work is kept and a **Continue** card appears in the agent panel. Calls beyond the limit are recorded as not executed. Requests are synchronous; some analyses will take time, and Shiny progress indications are provided. The analysis state survives failed API requests within the active session. The agent may make mistakes; check the audit log and figures.

## Cell cycle: estimated at QC, optional correction at normalization

**QC (every run of QC diagnostics):** counts are log-normalized (`NormalizeData`) and scored with Seurat `CellCycleScoring` using `cc.genes.updated.2019` (mouse symbols matched automatically). Each cell gets `S.Score`, `G2M.Score`, `Phase`, `Proliferation.Score = (S.Score + G2M.Score) / 2` and `CC.Difference = S.Score - G2M.Score`, written into the metadata. The QC tab's **Cell cycle** panel shows the phase per capture and the S/G2M scores per cell, with a table; the QC findings flag many cycling cells (≥ 30%) or a cycling fraction that differs by ≥ 20 points between captures.

**Normalization (sidebar step 3, Cell-cycle correction):**
- *None* (default).
- *Regress CC.Difference (S - G2M)*: removes differences between S and G2M phases but keeps cycling and resting cells apart, which suits immune cells whose proliferation is biology.
- *Regress S and G2M scores*: removes all cell-cycle signal.

The scores are recomputed on the filtered cells before normalization; with SCTransform they are passed as `vars.to.regress` with `vst.flavor = "v2"`, equivalent to:

```r
obj <- NormalizeData(obj)
obj <- CellCycleScoring(obj, s.features = cc.genes.updated.2019$s.genes, g2m.features = cc.genes.updated.2019$g2m.genes, set.ident = FALSE)
obj$Proliferation.Score <- (obj$S.Score + obj$G2M.Score) / 2
obj$CC.Difference <- obj$S.Score - obj$G2M.Score
obj <- SCTransform(obj, assay = "RNA", vst.flavor = "v2", vars.to.regress = "CC.Difference")
```

Other covariates (e.g. percent.mt) can be added in *Regress out*. Survey and Autopilot use the same setting. The QC report and Methods describe both steps.

## Reports and Methods for a manuscript

The **Report** tab gives three downloads:
1. **QC report (HTML):** summary, dataset, depth / complexity / mitochondrial plots, captures, thresholds and findings, filtering sensitivity, the applied plan, doublet scores and post-clustering QC.
2. **Analysis report (HTML):** summary, UMAPs (cluster, harmonized label, split by condition), cluster tree and per-resolution UMAPs, integration before/after, top-marker dot heatmap, harmonized annotation with the gene-evidence dot heatmaps (pooled and split), functional programs, macrophage subtypes, composition, and volcano plots for the most changed groups, followed by the Methods.
3. **Methods (Markdown, or HTML that opens in Word):** a Methods section for a manuscript, written from the parameters used in this session (audit log and settings), with references cited in the text as (Author, year; PMID) and a reference list with PMIDs and DOIs. Only steps that ran are described.

4. **Quarto document + source code (ZIP):** an executable record of the session. The ZIP holds `BERLIN_analysis.qmd`, the exact BERLIN-LogiQC code used (`berlin/`: R/, plugins/, knowledge/), `recorded_decisions.rds` and a README with the package versions. Rendering it (`quarto render BERLIN_analysis.qmd -P input:/path/to/your_data.rds`) loads your data file, re-runs every analysis step in the order of the audit log with its recorded arguments (one code chunk per step), re-applies the settings you entered (QC configuration, annotation context, comparison design, expression values, saved subsets), redraws the figures and tables, prints the Methods, and ends with a **reproducibility check**: adjusted Rand index of replayed vs. recorded clusters and a label-by-label comparison. Model steps (agent marker reading, the three-agent debate, the AI review of the harmonized annotation, report summaries) are not re-run, because a model does not give the same answer twice: their recorded outputs are restored and marked as such, and the deterministic steps around them are re-run. Your data file is not in the ZIP. Tested on the mouse CD8 dataset: the replay reproduced all clusters (adjusted Rand index 1) and every harmonized label.

Each figure is drawn by the same code as the app at its own size (the older report drew every plot at 1000 × 620 px, which squeezed wide figures). Each report opens with **Key numbers** computed from the results. **Write summary paragraphs with AI** adds 2–3 paragraphs per report written by the model from aggregate statistics only (no matrix, barcodes or sample names); they are labelled as AI-written and should be checked against the figures. The Methods text and references are never written by the model: they come from `knowledge/methods_references.csv`, whose PMIDs and DOIs were checked against PubMed. scFlowGate is described as Shaw Lab software without a citation until it is published; add your own citations for the data and any custom references.

## Data protection: what the model provider can see

Raw count matrices, Seurat or other R objects, per-cell values and cell barcodes are never sent to OpenAI or a vLLM server. This is enforced in code by an outbound guard (`model_guard_check` in `R/agent.R`), not only by convention:

1. **Every tool result** returned to the agent is checked (`dispatch`). A result containing an R object (Seurat, sparse/dense matrix, environment, function, raw bytes), a vector or table with one entry per cell, a matrix with more than 2,500 values, a vector over 1,000 values, a table over 2,000 rows, any cell barcode, or an encoded binary blob is **withheld**. The step still runs locally; the model only learns it was withheld, and the audit log records `WITHHELD` with the reason.
2. **Every request body** (system prompt, context, history, your message) is checked immediately before sending. If it fails, nothing is sent; the chat says so and the decision trace records a `blocked` step. This also catches barcodes or count tables pasted into the chat.
3. The guard fails closed (an internal error blocks the send) and has no setting to disable it. `post_api()` is the only network call in the code base; a unit test enforces that.

What is sent: aggregate summaries (QC distributions, cluster sizes, top marker tables, playbook status, annotation evidence), your messages, and the agent's own earlier steps. The `PRIV` tests in the unit suite plant each kind of leak and confirm it is stopped.

## Unit test suite

254 offline, deterministic unit tests (testthat) cover 30 modules, including macrophage subtypes on simulated macrophages with planted subtypes (TAM), functional programs (PROG), covariates at normalization (COV), the metadata explorer (META), clustering levels (LVL), agent marker reading and the three-agent debate with a scripted model (AGA), normalization and batch integration (INT), the Expression plots tab (EXP), the condition comparison (CMP), the Excel export (DE), context from methods text (CTX), sorted-population checks (SORT), scFlowGate (SFG), the survey modes (SURV), the dot heatmap (DOT) and failure handling (FAIL), including data protection (PRIV), input contracts, tool registry and validation, QC and human approval, the analysis pipeline (accuracy checked against the simulated truth), the 17-stage playbook, cell-identity review, original BERLIN resources, reference adapters, the agent tool loop (scripted mock models for both API styles), session memory, report/export, and the Shiny app. Each test has a stable ID (for example `QC-04`).

```bash
Rscript tests/run_unit_tests.R            # writes tests/results/
Rscript tests/run_unit_tests.R my_folder  # or choose the output folder
```

Outputs: `BERLIN_unit_test_report.html` (summary, results by module, failures, every test), `BERLIN_unit_test_results.csv` and `BERLIN_unit_test_junit.xml` for CI. The script exits with status 1 if any test fails. Tests needing optional packages (SingleR/celldex, scGate, Azimuth) are skipped when those are not installed. The older `tests/*_smoke.R` scripts remain.

## Input contracts

| Input | Expected format |
|---|---|
| Seurat RDS | Trusted Seurat v5 object with raw RNA counts in one joined counts layer; the app rebuilds a fresh workflow, retaining noncomputed metadata. Run JoinLayers externally if necessary. |
| Matrix RDS | Trusted numeric matrix or Matrix sparse matrix, genes as row names and cell barcodes as column names |
| CSV/TSV/TXT (optional gzip) | Raw integer counts, genes in the first column, unique cell identifiers in the header; dense text is best for small datasets |
| 10x H5 | Raw or filtered gene expression HDF5, requires optional hdf5r package |
| Metadata CSV | One row per original cell, unique column named cell matching count barcodes, plus categorical fields such as sample_id and condition |

At least 20 genes and 30 cells are required. Do not upload normalized values. The app expects gene symbols for mitochondrial QC (MT-/mt-) and ligand–receptor matching; Ensembl IDs require mapping outside this app. The upload limit is 300 MB and realized memory use can be substantially higher. Use only trustworthy local RDS files. This prototype is not a hardened public RDS ingestion service.


## QC workbench — research workflow

1. **Confirm input and grouping.** Use a called-cell matrix. Unfiltered droplet matrices require cell calling outside this prototype (e.g., EmptyDrops or the platform workflow). Choose actual capture/library metadata rather than cell type or condition; a patient can have multiple captures. An unknown input status allows diagnostics and preview but not approval. Choose whole cells versus nuclei; missing protocol information is a review flag.
2. **Run intensive QC.** The app computes sparse raw counts, features, gene-set fractions, features/UMI, top-20 transcript dominance, global sparsity, zero counts, panel coverage and abundant genes. Gene-symbol panels for mitochondrial, ribosomal, hemoglobin and immediate-early/stress RNA are descriptive; missing panels are unavailable (NA). The identity panel summarizes XIST/Y-linked and multi-lineage marker detection by capture without labeling sex, identity, cell type, or doublets. Gene sets are small and symbol-based, not comprehensive QC signatures.
3. **Inspect potential problems and choose follow-up.** Findings flag zero counts, low depth, high mitochondrial RNA, potential multiplets, low complexity, imbalance, missing metadata, sample-specific depth, stress, ribosomal and hemoglobin enrichment, mixed-lineage expression, and upstream metrics that cannot be recovered from the count matrix. Risks are hypotheses. Group codes G1/G2/etc. hide original capture labels from the API; the local mapping is shown in the interface. Group-specific thresholds can normalize a poor capture to itself; compare pooled versus capture-relative low-depth rate.
4. **Sensitivity analysis.** Lower UMI/feature bounds on log1p scale and upper mitochondrial bounds (optional when appropriate) are median ± k scaled MAD, with k = 2.5, 3, and 4 compared. A capture must have at least 30 positive, finite observations and positive MAD per metric; otherwise pooled bounds are tried. If pooled bounds are degenerate, no adaptive filter is applied for that metric. High depth/features, low features/UMI, top-20 share, ribosomal, hemoglobin and stress are only diagnostic flags. No fixed cutoff is universally appropriate; a high MT percentage may represent true tissue/state biology, and low RNA may represent a real small/rare population. Displayed flag percentages use all original columns as denominator and include an evaluable-column count.
5. **Optional multiplet scoring.** Run `Rscript install_qc_optional.R` for the Bioconductor dependencies. In QC settings enter the expected doublet fraction explicitly (0 = unknown) confirmed from your capture technology and experiment. Click Run intensive QC diagnostics to save the setting. Create a permissive preview first if necessary, and click Run scDblFinder; it uses currently eligible positive-UMI columns (prior preview, otherwise applied plan if present, otherwise all positive-count columns). It requires at least 100 eligible cells per capture group. A score is a prediction rather than truth; unscored cells are not assumed singlets. No cells are removed by scoring. After scoring create a new preview and enable predicted-doublet exclusion only if warranted. If the new plan expands eligibility beyond the scored subset, additional cells may be unscored; inspect this warning.
6. **Preview and approve.** Global thresholds can include min/max features, min/max UMIs and optional mitochondrial percentage; the adaptive strategy filters only low depth/features, and optionally high mitochondrial outliers. Existing scDblFinder predictions can additionally be excluded. The preview displays exact thresholds, counts by exclusion reason (overlap included), total and capture-level retention, and severe-loss warnings. Review and explicitly approve the exact plan; agent calls cannot approve or bypass it. Rerunning a preview is non-destructive; approval invalidates downstream analysis. Applied results and current preview are labeled separately in reports.
7. **After clustering.** Review median QC metrics and capture composition per cluster; use the UMAP metric overlay and Spearman QC–PC association plot. High correlations or capture dominance are prompts to investigate, not evidence that a cluster is erroneous. Actual biological condition or sample identity can confound these patterns.
8. **Export.** Download QC HTML report (deterministic findings, optional saved agent evaluation, plots, thresholds, and retention), cell-level QC metrics CSV (local cell identifiers included; handle appropriately), or full analysis report. Generating a dedicated AI QC evaluation is read-only and uses aggregate context. Mutating analysis steps invalidate saved narrative to avoid stale conclusions.

### Recommended follow-up outside the prototype

- **Ambient RNA:** inspect raw and called droplet matrices, cell-calling reports, known mutually exclusive markers and chemistry; use per-capture SoupX or other validated method where appropriate. Gene enrichment alone is not an ambient contamination fraction.
- **Library and mapping:** sequencing read QC, fraction reads in cells, duplication/saturation, barcode quality, mapping and intronic/exonic read fraction require upstream FASTQ/alignment/Cell Ranger or equivalent metrics. UMI count matrices cannot establish them.
- **Identity and batch:** compare sex-linked expression to independently verified study design when relevant; tumor chromosome alterations and dropout make RNA unreliable for deterministic identity checks. Confirm demultiplexing and genotype-based identity independently. Check design confounding and replicate counts.
- **Tissue-specific quality:** a mitochondria-rich cell type, quiescent lymphocyte, large tumor cell or nucleus may need different criteria. Inspect capture and cluster distributions and biological marker sets before removing atypical cells.

### Additional references

- OSCA quality control and adaptive thresholds: https://bioconductor.org/books/release/OSCA.basic/quality-control.html
- scDblFinder: https://bioconductor.org/packages/release/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html
- SoupX: https://github.com/constantAmateur/SoupX

## Architecture

```text
Shiny controls ───────┐
                     ├── validated dispatcher ── Seurat analysis state
LLM function calls ──┘               │              │
                       audit parameters/errors     │
                                      │              ├── plots and tables
                      bounded aggregate summary <──┤
                                      │              └── HTML report/RDS/CSV
                               model interpretation
```

- **app.R** — dashboard, agent panel, reactive per-session state, downloads.
- **R/engine.R** — input, normalization, PCA, UMAP/clustering, markers, and provisional labels.
- **R/qc.R**, **R/qc_views.R**, **plugins/qc_tools.R** — diagnostics, per-capture adaptive thresholds and correlation review, visualizations, optional doublet scoring and preview/approval.
- **R/registry.R** — registered JSON schemas, parameter bounds, stage guard, execution and audit.
- **R/agent.R** — OpenAI Responses and compatible Chat Completions transport, bounded tool-calling loop.
- **R/views.R** — QC, PCA, UMAP, group composition, expression and ligand–receptor plots.
- **R/report.R** — standalone HTML report including plots, methods, quantitative results, audit and environment.
- **plugins/ligand_receptor.R** — working extension demonstrating registration.
- **R/ui_helpers.R** — shared Shiny UI helpers (sourced first).
- **tests/run_unit_tests.R**, **tests/testthat/** — the 130-test unit suite and its HTML/CSV/JUnit report.
- **tests/*_smoke.R** — earlier end-to-end smoke scripts (synthetic workflow, QC, playbook, annotation, reference, BERLIN extensions, agent memory).

States: empty → loaded → filtered → normalized → embedded → clustered. A repeat upstream step clears downstream evidence and any stored model interpretation; human-reviewed annotation retains graph cluster identity. QC diagnostics and previews always evaluate the original input; only an explicitly approved cached plan changes the active dataset. Reconfiguring QC clears diagnostics/preview/doublet/post-cluster review while retaining provenance of the previously applied filter.

## Add a tool

Create a trusted local R file in plugins/ and restart the app. The registry is loaded at startup. For example, a read-only cluster inventory tool:

```r
register_tool(
  name = "cluster_inventory",
  description = "Return cell counts by graph cluster.",
  stage = "clustered",
  params = list(detail = num("Summary level", 1, 1, 1, TRUE)),
  run = function(s, a) as.list(table(s$object$seurat_clusters)),
  mutates = FALSE
)
```

The schema generated from params is exposed automatically to both API adapters. The same dispatcher enforces validation, stage and auditing. A mutating tool must return the updated full state, not just a dataframe. A read-only tool returns a **bounded, aggregate-only** summary. Never evaluate user or model text. For a new analysis, add UI controls and visualizations if needed; the agent can already access the registered tool. Extend aggregate_context(), report.R and clear_downstream() to include and invalidate any new result slots. Restart and extend the tests.

### Download file names and activity timestamps

Every download is named `BERLIN_LogiQC_<content>_<dataset>_<YYYYMMDD_HHMM>.<ext>`, e.g. `BERLIN_LogiQC_CellChat_significant_links_all_cells_CD8_Ovarian_TILS_20261222_1405.csv` or `BERLIN_LogiQC_figure_GSEA_dot_CD8_Ovarian_TILS_20261222_1405.pdf`: content keywords (including the comparison, cell type or figure), the uploaded dataset's name, and the date and time, using only letters, digits and underscores (Greek letters are spelled out, e.g. γδ → gd; `+` → pos).

*What the agent is doing* shows the date and time (YYYY-MM-DD HH:MM) on every entry, and when the request started and finished; hover a time for seconds and time zone.

### Slide deck (PowerPoint)

**6 · Slide deck (PowerPoint)** in the Report tab builds a 16:9 `.pptx` from the session (about 20 s):

1. **Title** (dataset, species, specimen, comparison, date and time generated).
2. **Introduction**: dataset size and captures, species / tissue / specimen / sort, design (test vs reference, replicates), question, analyses performed.
   When a comparison design is set, a **Key biological findings** slide follows (see *Biological findings between conditions* below).
3. **Analytical pipeline**: the steps as a compact diagram with programs and versions, then a slide of the **user inputs and decisions**.
4. **Methods**: one slide per Methods section (same text and parameters as the Methods download, with PMIDs), then **References**.
5. **Results**: the biological-theme evidence grid and the lead-gene dot plot first, then an overview (rule-based summary, or the AI summary if you wrote it first, labelled), then one slide per analysis that was run (QC, cell cycle, cell types on UMAP, marker evidence, functional programs, composition, DE volcano, GSEA, CellChat and its condition comparison), each with its figure and *Key points* computed from the results.
6. **Suggested validation experiments** (one per strong or moderate theme), **Key findings** and caveats.
7. **Appendix**: the full analysis flowchart and the software versions.

Slides contain text and pictures that can be edited in PowerPoint. Needs the `officer` package (in `install.R`); the 16:9 layout comes from `knowledge/berlin_slides_16x9.pptx`.

### Use the existing analysis in a Seurat object (sidebar, step 1)

For an already-processed Seurat `.rds`, upload it, then open **Use the existing analysis in a Seurat object → Load existing embeddings & annotations**. The dialog lists what the object holds and lets you choose:

- the **cluster column** (default `seurat_clusters`);
- the **2-D embedding** to show as the UMAP (e.g. `umap`, `umap.harmony`, `tsne`);
- the **space** for neighbours and trajectories (Harmony / integrated if present, else PCA);
- the **annotation columns** to keep (cell types, condition × cell type, ...); the first is used for the quick QC;
- optionally, clusters at resolutions 0.2, 0.5, 1.0 and 2.0 on that space for comparison. The imported clusters stay active.

**Load and run quick QC** builds a session at the *clustered* stage:

- all embeddings are copied;
- the object's log-normalized values (and SCT assay) are reused;
- columns whose names the app uses for its own results get an `imported_` prefix, e.g. `imported_harmonized_label`.

QC, normalization and clustering are skipped, and markers, annotation, expression plots, condition comparison, GSEA, CellChat, trajectory and the reports work directly. The methods text and flowchart record that the analysis was imported.

**Quick QC by existing annotation** sits at the top of the QC tab. Per cluster or cell type, it reports:

- cells, median UMI, genes, % mitochondrial and % ribosomal;
- % of cells outside dataset-wide bounds (3 MAD by default);
- % high-UMI cells and doublet scores if the object has them (scDblFinder / DoubletFinder columns);
- the dominant sample.

Groups are flagged for review when their median is a robust outlier (z > 3) among all groups: high mitochondrial, low quality, low complexity, possible doublets, high ribosomal, sample-specific (> 90% from one sample) or very small. Outputs:

- violin plots with the flagged groups highlighted;
- a UMAP of flagged groups and outlier cells;
- a table, downloadable as CSV.

Flags are prompts, not removal rules. Use **Subset cells** to remove a group and rerun. Agent tool: `quick_qc_by_group` (aggregate table only). Uploads up to 100 GB are accepted (set `BERLIN_MAX_UPLOAD_GB` in `~/.Renviron` to change).

**Reanalysing a subset of a processed object.** Step 1 > *Fresh analysis* (ticked by default) removes metadata left by the
earlier analysis before loading: clusters (`seurat_clusters`, `*_snn_res.*`, `*_cluster`), embedding coordinates
(`UMAP_1`, `tSNE_1`, `PC_1`, `harmony_1`), integration/Harmony columns, cell-type annotations and reference labels
(`*Annotation`, `celltype`, `predicted.*`, `ImmGen.main`), module/program scores (`*_UCell`, `prog_*`), doublet calls
(`pANN_*`, `DF.classifications*`) and cell-cycle scores. Sample, condition, treatment, genotype, donor and other design
columns are kept. The removed columns are listed in step 1 and mentioned in the methods text. Untick the box to keep them;
*Use the existing analysis in a Seurat object* is unaffected (it needs them).

**Large files: open them in place.** Step 1 > **Open a file on this computer** takes the full path of an .rds, .h5 or
count table and reads it where it is. A browser upload first copies the whole file into R's temporary folder, which is
slow for multi-GB objects and needs that much free disk space again; opening in place skips the copy. Either way the
object must fit in memory: a compressed .rds is often 3-5 times larger once loaded, so a 3.5 GB file may need 12-20 GB
of RAM. **Use the existing analysis in a Seurat object** works with an opened file too.

### Subset cells before the analysis (sidebar, step 1)

**Subset cells (optional) → Open subset builder** keeps or removes cells before (re)running the analysis:

- **Gene rules** (up to 2): genes, e.g. `CD3E, CD3D`; combine them as *any gene*, *all genes* or *sum of genes*; an operator (`> >= < <= == !=`) and value, on raw UMI counts or log-normalized values. `CD3E, CD3D`, *any gene*, `> 0` keeps cells expressing either gene.
- **Metadata rules** (up to 2): a categorical column with *is one of* / *is not one of* values (with cell counts), or a numeric column with an operator and value.
- **Action and combination:** keep or remove the matching cells, and combine rules with AND or OR.

**Preview** shows how many cells each rule matches and how many would remain per sample. **Apply subset** makes the kept cells a new dataset from their raw counts at the *loaded* stage, so QC, normalization, clustering and everything after are rerun on the subset. Applying after a full analysis (e.g. one cluster or cell type) also works:

- cluster and annotation labels from the earlier run are kept as `prev_seurat_clusters`, `prev_harmonized_label`, and so on;
- the study context, QC settings and comparison design carry over;
- subsets can be stacked;
- **Restore all cells** returns to the full dataset.

The subset rules and cell numbers appear in the methods text, the analysis flowchart and the session log. The agent can preview subsets (`preview_subset`, counts only), but applying or undoing one is left to the researcher.

### Connect a model in the app (OpenAI, Claude or a private vLLM server)

If no API key is set on the server (or it fails), the agent panel shows **Connect a model**. The same button is under **API & data-sharing settings**. Choose:

- **OpenAI**: paste a key (`sk-...`); keep the default address; type the model or press **List models**.
- **Anthropic Claude**: paste a key (`sk-ant-...`); default model `claude-sonnet-5-5` (`claude-haiku-5-5` is cheaper and faster). Uses the Claude Messages API with tool calling, so the agent, Autopilot evaluation, figure Explain, report summaries and annotation agents all work.
- **Private server**: the OpenAI-compatible address of a vLLM, Ollama, LM Studio or similar server, e.g. `http://hpctpa3pc0061:8193/v1` (`/v1` is added if missing). The key is optional. **List models** reads the server's models (e.g. `Qwen3.8-Flash-Next`). For the agent's tool calls, start vLLM with `--enable-auto-tool-choice --tool-call-parser <parser>` (e.g. `hermes` for Qwen models).

**Test and use** checks the connection (a key-only request for the model list) and, if it works, uses it for this browser session and ticks the data-sharing box. Details:

- **The key stays in this session's memory.** It is never written to disk, the session log, reports or the decision trace, and closing the tab forgets it.
- **Unencrypted servers:** an `http://` server other than localhost gets a warning that the key travels unencrypted.
- **Server settings:** **Use server settings** goes back to the `~/.Renviron` configuration.
- **Permanent setup:** set `BERLIN_API_STYLE` (`responses`, `chat` or `anthropic`), `BERLIN_API_BASE`, `BERLIN_MODEL` and `BERLIN_API_KEY` in `~/.Renviron`.

The outbound data guard applies to every provider: only aggregate summaries are sent, and requests that would contain cell barcodes, per-cell values or R objects are blocked before sending.

### Supplementary methods workbook (gene lists)

**Report tab > Supplementary methods: gene lists (Excel)** writes one workbook with every gene list that went into this
session's analyses, for a manuscript's supplementary methods:

- **Gene_sets**: one row per gene set, with its analysis, source, the genes listed in the source and the genes measured in
  this dataset (scores use measured genes only). Covers QC gene patterns, cell-cycle S and G2/M genes, functional programs,
  macrophage (TAM) subtypes, UCell pathway scores, genes that support each harmonized label, the marker dot heatmap, genes on
  UMAP, the biological-findings themes compared between conditions, GSEA gene sets and the genes in figures added to the report.
  Only analyses that were run appear.
- **Gene_set_members**: the same, one row per gene (easy to filter).
- **Parameters**: each analysis step with its program and settings.
- When run: **scFlowGate_gates**, **Identity_panels**, **GSEA_leading_edge** (FDR < 0.25), **CellChat_LR_pairs** (p < 0.05),
  **Cluster_markers_top25** and **Cell_subset_rules**.

It holds gene lists and settings only, no expression values or cell barcodes. UCell scores computed before this version did
not record their genes; library pathways are filled in from the gene-set library, custom sets are marked "genes not recorded"
until scored again.

### Add figures to the reports ("Add to report")

Every figure has an **Add to report** button next to Explain and Download figure. Each click saves that figure as it is
drawn at that moment (a PNG snapshot with its on-screen settings), so one panel can add several figures, for example the
same gene panel with different genes or the UMAP in several styles. In the dialog you can set the title, a caption, the
size and resolution, and whether it belongs in the analysis report or the QC report. The **Report** tab lists the saved
figures with thumbnails, where you can reorder, re-title, re-caption or remove them. When you download a report:

- the analysis (or QC) report gets a **Selected figures** section with each figure, its caption and the settings used;
- the slide deck gets one slide per figure;
- the Quarto ZIP gets the PNG files in `selected_figures/` and a "Selected figures" section in the document.

The list is cleared when a different data file is loaded. Snapshots do not change if the analysis changes later; add
the figure again to update it.

### Check which packages are installed

`Rscript check_packages.R` (from `inst/Agent_App`) lists every package the app uses by group (required, recommended and
each optional feature), says which are missing, too old or fail to load, prints install commands, and saves
`package_check_<date>.csv`. It installs nothing unless asked: `Rscript check_packages.R install` installs the missing
required and recommended packages; add group names (e.g. `install umapstyles trajectory`, or `install all`) for more.

### UMAP styles (Embedding tab)

The **UMAP styles** panel under the standard UMAP redraws the embedding in one of 13 styles. Choose the style, the embedding
(any 2-D reduction), what to colour by (clusters, annotations or any metadata column), a gene for the gene styles, an optional
condition to split by, and a palette, then press **Draw**. Explain and Download figure (PNG / PDF / SVG) work as for other figures.

| Style | Package | Without the package |
|---|---|---|
| Seurat DimPlot | Seurat | always available |
| Outlined dots, boxed labels; feature plot | SCpubr | install hint |
| Colour-blind-safe, boxed labels | dittoSeq | install hint |
| DimPlot_scCustom | scCustomize | install hint |
| CellDimPlot with outlines | SCP | install hint |
| Smooth outlines + corner axes | ggunchull, tidydr | ggforce hulls, drawn corner arrows |
| Labelled hulls | ggforce | install hint |
| Glow on dark background | ggshadow | install hint |
| Expression density | Nebulosa | same method with `ks` (expression-weighted kernel density) |
| Cell density | ggpointdensity | install hint |
| Where each condition concentrates (HDR contours, needs Split by) | ggdensity | install hint |
| Hexagon bins of a gene | schex | ggplot2 `stat_summary_hex` (needs `hexbin`) |

Palettes: Okabe-Ito and Tableau 10 are built in; MetBrewer, scico and ggsci palettes appear when those packages are installed.
Outlines use the central part of each group (the slider, 70% by default) so that a few stray cells do not stretch them.
Install everything with `Rscript install_reference_optional.R umapstyles`.

**Gene expression on the embedding** (the panel below UMAP styles) draws up to 12 genes, or numeric metadata such as UCell
scores, in one figure: one square panel per gene. Styles: plain (expressing cells drawn on top), SCpubr feature plot,
expression density (Nebulosa's method) and hexagon bins. With Split by, each gene is a row and each condition a column on
the same colour scale. Choose one colour scale per gene or one shared by all genes, the palette, and the number of columns.

### Trajectory (slingshot)

The **Trajectory** tab (between Annotation and Condition comparison) needs slingshot: `Rscript install_reference_optional.R trajectory` (or `BiocManager::install("slingshot")`).

1. **Fit lineages.** Choose the groups slingshot uses as clusters (clusters, identities, any resolution, your groupings or a metadata column), the space to fit in, the start group and optional end groups, and optionally restrict to the groups of one cell type.
   - *UMAP* draws the curves exactly. The PCA / integrated space uses more information; there the lineages are drawn through their groups' UMAP centroids.
   - *Start = Auto* picks the group with the highest naive / stem-like (TCF1) program score when functional programs were scored, and says so; otherwise slingshot chooses the root.
   - Pseudotime goes into the metadata as `slingshot_pt` (weighted average over lineages) and `slingshot_pt_Lineage1`, `slingshot_pt_Lineage2`, ..., so the feature explorer and the Metadata tab can use it too.
   - The lineage table lists each lineage's path of groups, cells and pseudotime range. The UMAP is coloured by pseudotime (average or one lineage) or by group, with curves and arrows, and can be split by condition.
2. **Genes and scores along pseudotime.** Up to 12 genes and/or metadata scores (UCell_, prog_, QC metrics) for one lineage: cells plus a GAM smooth (mgcv, k = 6) with its 95% band, one curve per condition when split; optional z-scaling. The association table gives each feature's deviance explained, GAM p-value (descriptive: cells are not independent) and peak pseudotime.
3. **Pseudotime heatmap of scores.** Cells on a lineage are cut into bins of equal cell number; each tile is the mean score per bin (3-bin running mean), z-scored per row across all panels, so KO and WT panels share one scale. Rows are ordered by where they peak. Defaults to all UCell_ and prog_ scores; genes can be typed in. **Binned values CSV** saves the numbers.
4. **Conditions along the lineages.** A density plot of each condition along a lineage, the % of each condition's cells on each lineage, and median pseudotime per replicate compared by t-test (primary, BH-adjusted); the cell-level Kolmogorov–Smirnov p is shown for reference only.

All figures have Explain (the agent gets the lineage table and condition summary only) and Download figure. Agent tools: `run_trajectory`, `get_trajectory_summary`.

### Pathway scores (UCell) and feature explorer (Expression plots tab)

**Pathway scores (UCell).** Search the gene-set library (about 33,000 sets; *Select all Hallmark pathways* adds the 50 Hallmark sets) and/or type your own sets, one per line as `Name: Gene1, Gene2, ...`. **Score and add to metadata** scores every cell with UCell (rank-based, 0–1, robust to sequencing depth) and adds one metadata column per set, `UCell_<set name>`. Re-scoring a set replaces its column. Sets need at least 3 measured genes; up to 60 sets per run. Without UCell installed, Seurat module scores are used and the status line says so. Agent tool: `score_pathways_ucell`.

**Explore a feature: metadata or gene.** Pick any metadata column (UCell scores, QC metrics, program scores, categorical labels) or any gene (expression values chosen under Markers: RNA log-normalized or SCT), then:

- **Plot:** violin, box or UMAP. With *Compare conditions* set (default: the comparison design), violins/boxes are split per group with outlined dots for each replicate's mean, and the UMAP is split side by side.
- **Group by:** clusters, identities, any resolution, your groupings or a metadata column; *Show groups* limits the plot and tests to some groups.
- **Statistics (numeric features):**
  - across groups: Kruskal–Wallis, then each group vs all other cells (Wilcoxon, BH);
  - between conditions within each group: the primary test uses the replicates, because cells from one sample are not independent. It is a Welch t-test on per-replicate means (pseudobulk) or, with ≥ 3 replicates per condition, a linear mixed model with the replicate as a random effect (likelihood-ratio test, `nlme`), BH-adjusted across groups. The cell-level Wilcoxon p is shown for reference only. Without a replicate column only the cell-level test is available, and the notes say it overstates significance. With 2 replicates per condition, the notes warn that non-significant results are inconclusive.
- **Statistics (categorical features):** % of cells per category, chi-square across groups, t-test on per-replicate proportions between conditions (Fisher's exact test without replicates).
- **Downloads:** Explain and Download figure on the plot; **Statistics CSV** with both tables. Agent tool: `compare_feature` (aggregate statistics only).

**Dot heatmap layout.** *Layout → Genes as rows (flipped)* puts genes on the rows and clusters (or cluster × condition) on the columns, so long gene lists fit; the figure height grows with the number of genes.

### Biological findings between conditions (reports)

When a comparison design is set (genotype or treatment, *Condition comparison* tab), the **analysis report** and the **slide deck** lead with the biology that differs between the test and reference condition. Every test-vs-reference result already computed in the session is gathered and grouped into themes: cytotoxic/effector molecules, NK-like/innate receptors, exhaustion, stem-like/memory (TCF1), tissue residency, interferon response, proliferation, TCR activation (NR4A/AP-1), NF-κB/TNF signalling, secreted mediators, MHC-II, metabolism and stress.

Evidence per theme comes from up to three independent analyses:

- **Differential expression** within each group (the condition DE run): significant theme genes, with log2FC, and genes changing the other way.
- **GSEA** (if run): pathways matching the theme with FDR < 0.05, and in how many cell types.
- **Functional-program scores**: mean score per replicate, overall and within each group; *all replicates separate* means every test replicate lies above (or below) every reference replicate.

A theme is **strong** when two or more analyses agree in direction, **moderate** when one analysis shows it broadly (≥ 4 genes or ≥ 2 cell types) or when a source is split within itself, **suggestive** otherwise and **mixed** when analyses disagree. The report also checks the **targeted gene** named in the design or experimental model (e.g. *Bcl11b* in "Bcl11b KO"): detection and mean expression per condition and per replicate. It also lists the strongest DE genes that fall outside every theme, the composition shifts and the CellChat pathways gained or lost, a suggested validation experiment for each theme, and caveats (replicate number). All of this text is written by fixed rules from the numbers. The optional AI summary receives the same aggregate themes and is told to lead with them without overstating their strength.

**In the app:** *Condition comparison → 5 · Biological findings and lead genes*. **Summarize findings** shows the headline (details per theme fold out), the theme evidence grid and the **lead-gene dot plot**: each theme's lead genes for reference and test side by side in every group (dot size = % of cells detecting the gene, colour = mean expression z-scored across panels, or plain mean log-expression). You can:

- choose the **themes** to plot and the **genes per theme** (1–15);
- **add your own genes** (comma-separated, shown as *Your genes*; genes not in the data are listed);
- choose the **columns** (clusters, harmonized annotation, any grouping or metadata column) and **show only some groups**.

Both figures have **Explain** (the agent gets the aggregate theme summary) and **Download figure**. **Lead-gene values CSV** saves the plotted % detected, mean, z-score and cell count per gene, group and condition; **Theme table CSV** saves the theme table.

### Analysis flowchart (Report tab)

**Draw analysis flowchart** shows a flowchart of every analysis step run in the session, in order: input data, QC, normalization, integration, clustering, markers, annotation, condition comparison, GSEA and CellChat (steps not run are left out). Each box gives the program and version and the key parameters. Its coloured header shows who ran the step (user, agent or Autopilot) and when it was last run, from the audit log. Orange boxes on the right hold the user's inputs and decisions: study context and sort, QC plan approval, batch and regression choices, the active resolution, annotation decisions, the comparison design, chosen pathways and cell types. The title gives the date and time it was generated, and a figure legend summarising the workflow and key outcomes appears below it. Like every figure, it has **Download figure** (PNG/PDF/SVG) and **Explain**; the file name is pseudonymised in what the agent receives. **5 · Analysis flowchart (HTML)** downloads a stand-alone page with the flowchart (SVG), the legend and a table of the steps.

### Explain a figure (pop-out window)

Every figure has an **Explain** button next to **Download figure**. It opens a floating window over the app:

- **Resize** it from the bottom-right corner and **drag** it by its title bar; the figure is redrawn at the window's size (sharp, not stretched). In a wide window the figure and the text sit side by side. Several windows can be open at once.
- The **agent's interpretation**: what the figure encodes, key findings with numbers, caveats and next checks. Ask **follow-up questions** in the box at the bottom; ↻ asks again from scratch.
- **⧉** opens the figure and the text in a separate browser window (e.g. for a second screen).
- **⤓ Word** downloads a Word document with the figure (redrawn at the window's proportions, 300 dpi) and the whole discussion so far (each answer and follow-up question), with a note on what the model received. Needs the `officer` package (`install.packages("officer")`; included in `install.R`).
- A *Drawing figure…* overlay shows while the window's figure is drawn or redrawn; figures in the main tabs show a spinner while they recalculate.

The model never sees the image or any cell-level values. It receives a text **digest** of the figure (titles, axis and legend labels, and the plotted values; figures with one point per cell are summarised per group as counts, medians and IQRs), the study context, the cluster identities for cluster-based figures, and the aggregate summary of the analysis behind CellChat, GSEA and annotation figures. Sample and capture names are replaced by pseudonyms (sample_1, ...). The digest is checked by the outbound data guard before anything is sent, and the window shows exactly what the agent received (*What the agent receives*). With **data sharing off** (sidebar), the window still opens with the resizable figure and the digest, and nothing is sent. Base-graphics figures (e.g. CellChat circle plots) have no plotted values to read, so their explanation relies on the analysis summary.

### Gene set enrichment (GSEA tab)

Pre-ranked GSEA of each annotated cell type's differential expression between two conditions:

1. **DE per cell type** (the lab's script): for each cell type (`harmonized_label` by default) and the chosen comparison (test = condition 1, reference = condition 2; defaults to the comparison design, e.g. KO vs WT), Seurat `FindMarkers` with the Wilcoxon test on the log-normalized RNA data over **all genes** (`min.pct = 0`, `min.diff.pct = -Inf`, `logfc.threshold = 0`, both directions, `min.cells.group` = *Min cells per condition*, default 3). Every gene is kept (NA where no statistic). Added columns: CPM per condition from raw counts, `CPM_log2FC = log2((CPM1+1)/(CPM2+1))`, BH `FDR` over all genes, and cells and samples per condition. Cell types with too few cells are listed as `Insufficient_cells`. Download all tables as one Excel workbook (one sheet per cell type plus `DE_summary`) or one CSV.
2. **Ranking:** −log10(p-value) × sign(log2FC) (Seurat `avg_log2FC` by default, or `CPM_log2FC`); p = 0 is replaced by the smallest non-zero p / 10, and ties among equal p-values are broken by log2FC.
3. **GSEA:** choose the cell types in a picker made for long lists (50–100+): a filter box (commas = any term), *Select shown* / *Clear shown* / *Select all* / *Clear all*, one-click lineage groups (the part of the label before " · "), "keep only those with at least N cells in each condition", a selected counter, and a scrollable grid sorted by lineage with cells per condition. fgsea (multilevel; the engine behind `clusterProfiler::GSEA`) per cell type, on whole **collections** (e.g. Hallmark, Reactome, GO BP) and/or **specific pathways** picked by name from the lab's library (~99,000 human and 33,000 mouse sets; the dataset's species is used and gene symbols are matched ignoring case). Set size 10–500 by default (adjustable), seed 101, BH FDR within each cell type.
4. **Results:** a summary paragraph written by fixed rules (pathways significant in most cell types, the strongest up and down per cell type, caveats about cells as units), an NES dot plot across cell types (colour = NES, size = −log10 FDR, ring = FDR < 0.05), the full results table (click a row), a gseaplot-style enrichment plot (running score, hits, ranked metric), its leading-edge genes with their DE statistics, and the same pathway's running score in every cell type.

The gene-set library lives in `knowledge/gsea/` (`GeneSet_Categories_HSMM_*.txt`, `GeneSets_HS_MM_List_*.rds`, the newest of each is used); it is not in the public repository (size and gene-set licences), so copy it there on each machine. Install fgsea with `Rscript install_reference_optional.R gsea`. Agent tools: `run_gsea_de`, `run_gsea`, `get_gsea_summary`, `list_gsea_collections`. The analysis report gains a GSEA section and the Methods a GSEA paragraph (Subramanian et al. 2005, PMID 16199517; Liberzon et al. 2015, PMID 26771021). Wilcoxon tests treat cells as independent, so p-values are optimistic; use the results as hypotheses and confirm key pathways with the replicate-aware pseudobulk DE in Condition comparison.

### Cell–cell communication (CellChat)

The **Connectivity** tab runs CellChat v2 (Jin et al. 2021, PMID 33597522; Jin et al. 2025, PMID 39289562) between **annotated cell types**, not raw clusters:

- **Cell types from:** `harmonized_label` by default (else `final_cell_type`, else clusters); any categorical column can be chosen (`final_cell_type`, `harmonized_identity`, `cluster_res_*`, ...). With *Short cell-type names* a harmonized label is shortened to identity · first program (e.g. `CD8 T cell · Stemness / self-renewal`), so cells sharing that label are one group. Cell types with fewer than *Min cells per cell type* (10) cells, and Unassigned cells, are left out and listed.
- **Database:** the mouse or human CellChatDB matched to the dataset's species; choose Secreted Signaling, ECM-Receptor, Cell-Cell Contact (default) and optionally Non-protein Signaling. Expression comes from the log-normalized RNA assay.
- **Method:** CellChat's standard workflow: over-expressed ligands/receptors per cell type, communication probability by trimean (default) or 10% truncated mean (more sensitive), 100 permutations, p < 0.05, links supported by fewer than *min cells* removed, pathway-level probabilities, network centralities.
- **Compare conditions by:** a column with 2–4 groups (defaults to the comparison design's condition, e.g. KO vs WT). CellChat is then also run per group with the same cell-type groups (groups missing in one condition get empty rows) and the runs are merged.

Sub-tabs (every figure has *Download figure*; tables download as CSV; the All cells / condition switch under the run button applies to every sub-tab):

0. **Key findings** (opens first): a written summary generated from the result by fixed rules (no AI model): number of links and pathways, leading pathways by share of communication probability, strongest senders and receivers, the strongest link between different cell types in each leading pathway with the % of sender cells expressing the ligand and receiver cells expressing the receptor, pairs that rest on genes detected in < 10% of cells, and, for a comparison, the change in interactions and strength, pathways found in only one condition, pathways with significantly different information flow, the largest sender→receiver changes and L–R pairs that change at least two-fold. Below it, a **dot heatmap** of the ligands (in senders) and receptor subunits (in receivers) of the strongest L–R pairs (default 25; filter by pathway) across cell types, optionally split by condition: size = % detected, colour = z-scored mean expression, black ring = the gene is used in a significant link (per condition when split). A **table** lists each significant link with ligand and receptor detection and mean expression (least-detected subunit for complexes), a low-detection flag, and per-condition probability, significance and log2 change. The summary, dot heatmap and table also go into the analysis report, and the summary into the AI report summaries.
1. **Overview:** circle plots of the number and strength of interactions, sender × receiver heatmap, pair table. Switch between all cells and each condition.
2. **Ligand–receptor pairs:** bubble plot for chosen senders, receivers and pathways (probability and p-value), plus the full table of significant links.
3. **Pathways:** for one pathway: circle, chord or heatmap network; contribution of each L–R pair; violin plots of its ligands/receptors per cell type; sender/receiver/mediator/influencer roles; table of all pathways.
4. **Signaling roles:** outgoing vs incoming strength per cell type; outgoing and incoming pathway heatmaps.
5. **Compare conditions:** interaction count/strength bars, differential circle plots and heatmaps (red = higher in the second condition), information flow per pathway (paired Wilcoxon), and bubble plots of L–R pairs higher in each condition.

The analysis report gains a CellChat section, the Methods paragraph describes the run with its parameters, and the Quarto bundle replays it. Agent tools: `run_cellchat`, `get_cellchat_summary` (aggregate tables only; the CellChat objects never leave the session). Install with `Rscript install_reference_optional.R cellchat`. Results are inferred from RNA expression; they are not protein, spatial or binding evidence.

The small **Quick ligand–receptor screen** (11 curated pairs, no statistics) remains below and now uses the same cell-type grouping.

### Proposed connectivity extensions

- **CellChat:** implemented (see above). Original proposal: a plugin with a species-matched interaction database, group selection, probability estimation, and explicit version/parameter logging. Keep the computed CellChat object local; give the agent aggregate prioritized links and pathway names only. Review cell abundance and replicate-level interpretation.
- **LIANA / NicheNet:** Add a tool adapter returning consensus scores or ligand-to-target hypotheses. Record database versions and assumptions.
- **Trajectory and networks:** Add Monocle 3/Slingshot and gene-regulatory modules, keeping alignment and root/lineage decisions auditable.
- **Replicate-aware differential expression:** Pseudobulk by sample × cell type using edgeR or DESeq2, explicitly validate sufficient biological replication and design matrix.

The included pilot intentionally ranks matched ligand/receptor pairs by the product of mean log-normalized expression, after detection thresholds. The heatmap uses the maximum displayed score per sender/receiver pair. No p-values, ligand activity, receptor occupancy, spatial or true physical communication are established. Same-cluster candidate links are allowed. Results only represent the small included list and are capped at the chosen maximum rows.

## Data governance and limitations

- The app sends the user's prompt, the session's earlier agent steps, aggregate QC (including pseudonymous capture-level distributions, flags, thresholds, marker-panel percentages and retention; no group mapping), cluster counts, up to eight marker genes per cluster, selected gene aggregate expression and up to twelve connectivity rows to the configured API after opt-in. Count matrices, R objects, per-cell values and barcodes are blocked in code by the outbound guard (see Data protection); filenames, metadata tables and raw clinical information are not sent. Do not type sensitive identifiers into the agent. Aggregate data can still be sensitive; use only an institutionally approved model endpoint for regulated or confidential research.
- API credentials stay in server environment; the app does not write them to disk or reports. The external API might retain data; review provider policies and institutional agreements.
- Cell-level Wilcoxon cluster markers are exploratory. Do not use them as independent-replicate condition-level DE. Cell type labels and AI reports require domain review. The software is not diagnostic.
- The software has optional scDblFinder scoring and exploratory technical proxy flags, but does not implement ambient RNA estimation/correction, cell calling, batch integration, donor-aware model, cell-cycle correction, or production-grade authentication/authorization. Use a preprocessing pipeline or add tools appropriately.
- All computation is synchronous and relies on a local or trusted Shiny session. For a multiuser deployment, add jobs/queues, resource limits, authentication, rate limits, robust upload handling, safe logging, and session persistence.
- No package lockfile: run tests on your R/Seurat version and pin deployment dependencies with renv after successful installation.

## Validation

From this directory run `Rscript tests/run_unit_tests.R` (see Unit test suite above). No API key is required. The smoke scripts can also be run individually, for example `Rscript tests/smoke.R`. Then perform an optional live agent test with a provider supporting tools, using the simulated demo.

Verified on R 4.4.3 / Seurat 5.5.1 (Linux): the app launches, all 130 unit tests and the 7 smoke scripts pass (reference tests needing SingleR, scGate or Azimuth skip when those are absent), and the simulated demo is recovered exactly. Not yet verified: a live OpenAI or vLLM call, scDblFinder and Azimuth runs, and real (non-simulated) datasets. This is a research prototype, not a validated production release.

## Technical references

- Seurat guided workflow: https://satijalab.org/seurat/articles/pbmc3k_tutorial.html
- Seurat FindAllMarkers reference: https://satijalab.org/seurat/reference/findallmarkers
- OpenAI function calling guide: https://developers.openai.com/api/docs/guides/function-calling
- OpenAI Responses migration: https://developers.openai.com/api/docs/guides/migrate-to-responses

## License

BERLIN-LogiQC is released under the **BSD 3-Clause License**. Copyright 2026 Moffitt Cancer Center.
See [LICENSE](LICENSE) for the full text; each source file carries `SPDX-License-Identifier: BSD-3-Clause`.

The scFlowGate folder is a bundled copy of scFlowGate (https://github.com/shawlab-moffitt/scFlowGate), also BSD-3-Clause, Copyright 2026 Moffitt Cancer Center; an installed scFlowGate >= 0.4.0 is used instead when present.

Components that keep their own licenses (not covered by the BSD-3-Clause license above):

- knowledge/berlin_markers (ScType_*_Geneset_DB.rda): ScType tissue marker databases (Ianevski et al. 2022,
  Nature Communications) as distributed with the BERLIN package; they remain under the license of their source
  (ScType: GPL-3).
- R packages the app calls (Seurat, SingleR, scGate, CellChat, UCell and others) are separate works under their own
  licenses and are not distributed here. scGate models downloaded to references/ and the MSigDB gene-set library in
  knowledge/gsea/ are kept locally and are not part of this repository.
