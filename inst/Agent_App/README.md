# BERLIN — Agent-assisted single-cell analysis workbench
Agent-assisted exploratory single-cell RNA sequencing analysis in R Shiny with a dedicated QC diagnostic and approval workflow.

BERLIN is a local-first prototype. Its distinguishing design is that the same typed tool registry is used by manual controls and an LLM agent. The model selects functions, R executes them, and the model receives a bounded summary of the actual result. It cannot execute arbitrary R or shell commands, access uploaded files directly, or invent tools.

## New: versioned 17-stage QC playbook

Start with **PLAYBOOK_IMPLEMENTATION.md** for the harmonized Claude × BERLIN workflow, coverage, structured decision protocol, version snapshots, ranking rubric and local tests. The core QC Workbench below remains available. The workbench is located in inst/Agent_App (or the extracted update bundle). See also **ANNOTATION_IMPLEMENTATION.md** for the context-aware cell identity workflow and safeguards.

## New: multi-method reference mapping

The new **Reference mapping** tab integrates actual optional SingleR (celldex and custom labeled references), scGate (local marker models and official model DB), Seurat anchor transfer to a trusted local tissue atlas, and Azimuth mapping to documented organ references. Agents can list compatible resources, run a supported method, compare prediction evidence and stage proposed identities. No tool can auto-approve a cell identity. See **REFERENCE_MAPPING.md** for installation, catalog, method distinctions, permissions and tests.

Install the optional SingleR/scGate dependencies separately: `Rscript install_reference_optional.R singler scgate`. Azimuth requires a compatible installation and is intentionally optional: `Rscript install_reference_optional.R azimuth`. No atlas download is bundled.

## Evidence-based cell identity annotation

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
4. Open Connectivity and run the ligand–receptor screen. This is a candidate screen, not a CellChat analysis.
5. Open Report and download HTML, Seurat RDS, marker CSV, link CSV and/or audit log.

The basic workflow and local mapping adapters do not need an LLM API key. Manual analysis uses the same validated functions as agent-directed execution, except applying a QC preview and reviewing a proposed cell identity are human-only. The QC challenge demo adds known artificial zero-depth, low-depth, high-mitochondrial, multiplet-like, stress and hemoglobin-enriched profiles.

## Configure the agent

The app supports two function-calling API protocols. Put **your own** values in your personal R environment file, outside the repository: run `usethis::edit_r_environ()` (or edit `~/.Renviron`), add the variables below, and restart R. `.Renviron.example` lists them and contains no secrets. (R reads a `.Renviron` in this folder only if R is started here, and a key file inside the repository risks being committed; `.gitignore` excludes it.)

### OpenAI Responses API (default)

```dotenv
BERLIN_API_STYLE=responses
BERLIN_API_BASE=https://api.openai.com/v1
BERLIN_MODEL=gpt-6.1-terra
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

### Approving from the agent panel

Applying a QC plan and approving a cell identity stay human-only: the agent cannot call those tools. When the agent stops at one, an approval card appears in the agent panel: **Approve QC plan** shows the cells kept and removed, and **Cell identities for your review** lists each proposed identity with **Expected: apply label** or **Leave unassigned** (plus **Approve all** when several are eligible). Proposals with weak, conflicting or exception-level evidence are not offered one-click approval and must be reviewed in the Annotation tab. With **Let the agent continue automatically after I approve** ticked (the default), the agent then carries on to the next stage, so "Run through the entire analysis" needs only your approvals. One-click identity approval records the answer "expected in this design"; use the Annotation tab when a more specific answer or note is needed. The simulated demo is loaded with its annotation context already confirmed (synthetic PBMC-like data expecting T, NK, B and myeloid cells), so it does not ask about the experimental design.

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

## Data protection: what the model provider can see

Raw count matrices, Seurat or other R objects, per-cell values and cell barcodes are never sent to OpenAI or a vLLM server. This is enforced in code by an outbound guard (`model_guard_check` in `R/agent.R`), not only by convention:

1. **Every tool result** returned to the agent is checked (`dispatch`). A result containing an R object (Seurat, sparse/dense matrix, environment, function, raw bytes), a vector or table with one entry per cell, a matrix with more than 2,500 values, a vector over 1,000 values, a table over 2,000 rows, any cell barcode, or an encoded binary blob is **withheld**. The step still runs locally; the model only learns it was withheld, and the audit log records `WITHHELD` with the reason.
2. **Every request body** (system prompt, context, history, your message) is checked immediately before sending. If it fails, nothing is sent; the chat says so and the decision trace records a `blocked` step. This also catches barcodes or count tables pasted into the chat.
3. The guard fails closed (an internal error blocks the send) and has no setting to disable it. `post_api()` is the only network call in the code base; a unit test enforces that.

What is sent: aggregate summaries (QC distributions, cluster sizes, top marker tables, playbook status, annotation evidence), your messages, and the agent's own earlier steps. The `PRIV` tests in the unit suite plant each kind of leak and confirm it is stopped.

## Unit test suite

130 offline, deterministic unit tests (testthat) cover 13 modules, including data protection (PRIV), input contracts, tool registry and validation, QC and human approval, the analysis pipeline (accuracy checked against the simulated truth), the 17-stage playbook, cell-identity review, original BERLIN resources, reference adapters, the agent tool loop (scripted mock models for both API styles), session memory, report/export, and the Shiny app. Each test has a stable ID (for example `QC-04`).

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

### Proposed connectivity extensions

- **CellChat:** Create a plugin with a species-matched interaction database, group selection, probability estimation, and explicit version/parameter logging. Keep the computed CellChat object local; give the agent aggregate prioritized links and pathway names only. Review cell abundance and replicate-level interpretation.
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
