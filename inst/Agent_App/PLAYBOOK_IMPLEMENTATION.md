# BERLIN Playbook Edition – implementation map

The previous BERLIN QC Workbench remains intact. This edition adds a versioned scientific QC knowledge base, a deterministic evidence orchestrator, a structured advisory-decision tool, and filter-preview ranking/rollback.

## Installation and quick test

Extract the zip and in R:

```r
setwd("/path/to/BERLIN_Playbook")
source("install.R")
shiny::runApp()
```

Optional actual doublet scoring: `source("install_qc_optional.R")`. Requires a user-confirmed expected doublet fraction and correct capture grouping.

1. Click **Load QC challenge demo** (synthetic). This edition injects known zero/low-depth, high-MT, multiplet-like, stress and hemoglobin signatures, artificial batch shifts and dilute pooled-expression spikes, with deliberately aliased condition and batch, two fictional donor IDs per arm.
2. In **Playbook**, verify species/tissue/chemistry, independent donor, condition and technical batch, and save. Confirm capture, preparation and called-cell status in **QC**. Study context informs suggestions, not automatic cell removal.
3. Optionally import measured sequencing/alignment summaries using the standardized CSV template. It expects 0–100 percentages and one row per capture; do not pass untouched vendor CSV unless columns are mapped. The app checks supplied values; it does not run aligners or infer sequencing statistics.
4. Click **Run / refresh all 68 checks**. A deterministic orchestrator enumerates all 17 stages in order. Select any check to inspect its measured evidence, possible causes, discriminating diagnostics and qualitative triage order.
5. Configure the API as described in README (OpenAI Responses or OpenAI-compatible Chat Completions, e.g. an internally hosted vLLM model with tool support). Enable aggregate-data sharing. Click **Review next unresolved check** or **Ask agent to review selected check**. The model is instructed to fetch KB/observations and submit an advisory decision via a validated function call.
6. In **Compare filtering candidates**, select a target issue (low depth, high mitochondrial, combined). Simulate seven plans: flag-only/current active subset and pooled/capture adaptive MAD values 2.5, 3, 4. The ranking reports exact retention, worst capture, frozen baseline flag burden and loss of known graph cluster memberships (only if already available). Send one candidate to the QC preview. The agent cannot approve: review and click **Review & apply current preview** in QC.
7. Continue the existing workflow (normalization, PCA, clustering, exploratory markers/labels, connectivity). Major stage actions rerun the ordered playbook, including previous screening checks, and record new flags or previously screen-clear proxies that become unavailable. The audit before and after manual approval is recorded.
8. Use **Approved QC versions & rollback previews** to reconstruct an earlier subset from the original RNA matrix. Restore is preview-only and requires the same QC configuration, current diagnostic state and explicit manual confirmation. Export local version masks and original RNA RDS to reconstruct QC states later. It does not store every transformed Seurat object; normalized/clustered versions must be rerun and are represented by the existing audit log.
9. Export full audit JSON, concise ledger CSV, KB JSON, local masks, QC HTML or full analysis report.

## Architecture and implementation boundary

| Playbook requirement | Implemented |
|---|---|
| Versioned knowledge | `knowledge/qc_playbook.json`, 68 unique records across all 17 stages, threshold context, all hypotheses, diagnostic routes, fixes, risk, no-change, escalation and success criteria |
| Deterministic orchestrator | `R/playbook.R`: all check records in step order; bounded scope and explicit states. No LLM is required to compute diagnostics. |
| Evidence tools | `run_playbook_audit`, `get_playbook_check`, `get_playbook_step`, `next_playbook_check`; retrieve actual aggregate evidence rather than inventing metrics |
| Validated decisions | `record_playbook_decision` takes check ID + JSON matching `knowledge/decision_input.schema.json`; code enumerates all KB causes, validates actual evidence keys and fix IDs, rejects unsupported records, limits reviews to three per check/audit, constrains unavailable-case confidence, records all alternatives, always marks human review required |
| Candidate triage | All checks have rule-based qualitative ordering (flag only first where evidence unavailable); no numerical efficacy scores for untested fixes |
| Counterfactual QC comparison | `compare_qc_candidates`, `preview_ranked_candidate`; seven masks compared without modifying object; no automatic application |
| Re-evaluation | Audit runs before/after approved filtering and after key analysis transitions; historical ledgers and newly flagged/unavailable prior screens recorded |
| Versions | Approved QC subset masks + cutoffs, capture config, revision and counts; preview-only restore; local raw object and masks export |
| Reports | Full 68-check ledger, context, donor/batch rank screen, candidate rankings, structured human-review recommendations and QC version history, JSON/CSV/HTML |
| Tests | Deterministic synthetic challenge and static source checks; local R smoke tests include model/mock and approval negative tests |

Statuses: **flagged** (measured review signal), **screen_clear** (a specific heuristic did not trigger, not a universal pass), **review** (measured but no calibrated rule or independent confirmation), **unavailable** (input/method/evidence missing or failed), **not_yet** (analysis stage not reached), **not_applicable** (explicit study scope excludes modality/assay). Missing evidence never counts as success. Structured advisory review is distinct from status; recommended action is not applied. Historic decisions stay in the export, but a new audit needs a fresh review.

## Supported screening vs future plugins

Executed when data and stage are available:
- Metadata completeness, donor counts, observed condition × batch combinations and condition-rank estimability.
- User-supplied sequencing Q30, valid barcodes, mapping/saturation/reads in cells, expected vs recovered cells, reference/chemistry consistency (screening thresholds are starting points).
- Existing intensive QC: raw/retained burden relative to frozen robust flags, per-capture sensitivity, MT/ribo/HB/stress/complexity panels, mixed lineages and sex-linked expression proxies.
- Optional scDblFinder calls and coverage; no estimated ambient fraction.
- Active rare-gene counts, symbol-based HVG categories, current assay/layer audit, fixed current workflow method, PC/QC associations, PC spectrum, graph cluster sizes and per-cluster QC/capture dominance, provisional label coverage, exploratory marker panel hits.
- Donor-level counts and limitations around conditions; existing markers are cell-level cluster discovery, not pseudobulk.
- Filter-mask counterfactuals and loss tracking.

Not implemented as executable algorithms: read-level QC, mapping, cell-calling models (barcode-rank evidence remains external), SoupX/CellBender/DecontX, genotype/HTO demultiplexing, SCT/scran/velocity, batch-aware HVG selection, regression comparisons, integration/scIB/iLISI/kBET, clustering stability/silhouette, reference annotation and CNV inference, donor-aware DE/composition model, trajectory or multimodal algorithms. Their KB records remain visible, with missing evidence or contextual review state. Do not interpret a recommendation as an executed result. A future plugin should add a typed evidence adapter, test corpus, stage prerequisites and explicit preview/apply requirements.

## Candidate ranking: transparent, conservative and bounded

Target is a union of measured original-dataset low-depth and/or high-MT flags, plus zero counts, evaluated against the same frozen diagnostic cutoff so post-filter thresholds cannot move the target. A candidate's heuristic score is:

```
0.50 * relative reduction in target-flag fraction
+ 0.30 * total retention
+ 0.20 * minimum capture retention
- 0.15 * maximum loss in already-known graph cluster (when measured)
```

Flag-only retains the current active subset; the other alternatives preview original-count masks. Plans retaining <30 cells, removing an entire capture, losing >30% overall or >40% in a capture, or removing >50% of an already-clustered population are flagged high-loss and placed after lower-risk plans. This is a review priority, not a universal exclusion rule. All candidate changes are reversible masks; biological preservation, marker separation, rare populations not yet annotated, cell-type loss beyond known graph memberships and integration preservation are **unmeasured**, explicitly not scored. A ≤0.1 margin is a review signal, not an automatic selection. Zero flags are not proof of good quality. A ranked preview cannot bypass approval.

## Model and orchestration choices

The deterministic app audits every record once per analysis state, and repeats prior checks after key analysis changes. The interactive agent loop is limited to eight model rounds and twelve tool calls per request; it will not make 68 LLM calls automatically. Check-level structured hypothesis/recommendation decisions are submitted via a JSON-validated function tool, not forced on every conversational model turn. This preserves function-calling compatibility and lets the scientist request deeper review incrementally. All hypotheses are enumerated in the ledger even without API access; model assessment is unresolved until reviewed. Evidence-key validation prevents nonexistent metric references but cannot prove the model's interpretation is scientifically correct. No made-up cause probabilities.

This is a research prototype, not a calibrated automatic correction system. It does not execute every KB recommendation or store all full-object versions. No automatic destructive fixes or condition-level inference are provided.

## Validation plan

Run from the extracted project folder:
```sh
Rscript tests/smoke.R
Rscript tests/qc_smoke.R
Rscript tests/playbook_smoke.R
```
The playbook test verifies all 68 checks, confounded synthetic design, explicit missing upstream tests, actual CSV measurements, absence of original donor/capture IDs in exposed summaries, structured decision validation, no-change/mask ranking, blocked programmatic agent approval, raw-count preservation, snapshot/restore, report and planted low-depth recall/false-flag reporting. These tests require R/Seurat; they were not executed in the delivery workspace because it lacks R. Static checks verified JSON validity, unique IDs, all 17 stages, no-change fix for each record, matching UI-server output IDs and tool registrations, balanced R delimiters, and archive integrity. Actual execution, live API calls, optional packages, model performance and statistical performance require local validation.

Future benchmark: public PBMC with injected known defects, species mixing/hashed or genotype-ground-truth multiplets, bona fide low-RNA/mitochondria-rich populations (e.g., granulocytes, cardiomyocytes, kidney tubule). Quantify recall, false flags, true populations lost, expert agreement and escalation rate. Do not call synthetic challenge metrics clinical sensitivity/specificity or validation of ambient correction.

## References and harmonization

- User-supplied scRNA-seq QC Agent Playbook (Claude draft), all 17 stages and 68 individual entries reconciled.
- Single-cell best practices QC: https://www.sc-best-practices.org/preprocessing-visualization/quality-control/
- Single-cell best practices differential expression: https://www.sc-best-practices.org/conditions/differential-gene-expression/
- Cell Ranger web-summary metrics: https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/outputs/cr-outputs-web-summary-count

Scientific qualifications: high mitochondrial signal in nuclei is a possible carry-over indicator, not definitive cytoplasmic contamination. Shared barcode sequences across captures are not proof of index hopping. Sex-linked RNA is not deterministic donor identity. Two donors per group are not sufficient to guarantee an inferential design. Fixed numeric alerts are review heuristics, not universal standards. UMAP geometry is not an optimization target.
