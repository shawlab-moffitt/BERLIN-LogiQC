# BERLIN-LogiQC: agent-assisted single-cell QC and annotation (development build)

[![License: BSD-3-Clause](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)](LICENSE)

This update extends **shawlab-moffitt/BERLIN — Basic Exploration of Single-Cell RNAseq Data and Lineages**.
The original source baseline was BERLIN main, commit `f06896b7cc0545906d42874b89d4a760e90945fc`.
BERLIN-LogiQC itself is BSD-3-Clause (see License below). The original BERLIN package (GPL-3), its documented exports,
marker libraries and old UMAP app remain unchanged except
for the new launcher, development version, added dependency declarations and README instructions.

## Installation

Clone this repository, then either launch the standalone workbench or integrate it into a BERLIN clone.

```sh
git clone https://github.com/shawlab-moffitt/BERLIN-LogiQC.git
```

Standalone (no need to install the full original package for the core workbench):

```r
setwd("BERLIN-LogiQC/inst/Agent_App")   # adjust to your clone path
source("install.R")                      # installs only missing required packages
shiny::runApp(".")
```

Check your setup first with `Rscript tests/run_unit_tests.R` from `inst/Agent_App` (about one minute, no API key needed); it should report 0 failures.

The original large BERLIN human/mouse gene-set libraries require an installed BERLIN package.
All bundled original ScType tissue signatures and scGate signature data are present locally.

Package integration (recommended for Shaw Lab):

```sh
git clone https://github.com/shawlab-moffitt/BERLIN.git
Rscript BERLIN-LogiQC/integrate_berlin_agent.R ./BERLIN
cd BERLIN
Rscript -e 'remotes::install_local(".", dependencies=TRUE, upgrade="never")'
Rscript -e 'BERLIN::berlin_agent_app()'
```

The integration script also adds scFlowGate to BERLIN's Suggests with `Remotes: shawlab-moffitt/scFlowGate`, so
`remotes::install_local(".", dependencies=TRUE)` installs it from GitHub.
The integration script stops if a new agent app or launcher already exists, rather than overwriting
other work. Use a feature branch and review git diff before committing. Original package dependencies
are preserved; use a compatible R / Bioconductor environment. For a lighter deployment, install only
the app dependencies and run the standalone app. Optional reference and QC packages have separate
installation scripts. Seurat 5.1+ recommended to match the upstream BERLIN package.

Optional for normalization and batch integration (sidebar step 3): `install.packages("harmony")` (Harmony method) and
`BiocManager::install("glmGamPoi")` (faster SCTransform). SingleR with a custom single-cell
reference also needs `scran` (installed by `install_reference_optional.R`).

## API

No key is needed for manual use. For the agent, put your key in your personal R environment file,
outside the repository, so it can never be committed: run `usethis::edit_r_environ()` (or edit `~/.Renviron`),
add `BERLIN_API_KEY=...` and `BERLIN_MODEL=gpt-6.1-terra`, then restart R. Settings can also be made in the
session before launch:

```r
Sys.setenv(BERLIN_API_STYLE="responses", BERLIN_MODEL="gpt-6.1-terra")
# Set BERLIN_API_KEY or OPENAI_API_KEY securely outside the script.
# OpenAI-compatible endpoint: BERLIN_API_STYLE="chat", BERLIN_API_BASE="https://your-server/v1"
BERLIN::berlin_agent_app()
```

See `inst/Agent_App/.Renviron.example` (no secret included). Older CELLPILOT_ API variables still work as fallback.
A researcher must consent to send bounded aggregate QC, query descriptions, gene/marker/gene-set names,
context, cluster and method summaries. **Raw count matrices, Seurat/R objects, per-cell values and cell
barcodes are never sent to OpenAI or a vLLM server:** an outbound guard checks every tool result and every
request before it leaves R, withholds or blocks anything cell-level, records why, fails closed, and cannot be
switched off (see "Data protection" in `inst/Agent_App/README.md`). Do not enter patient identifiers in
context, labels or gene-set/model names. Public reference downloads are separately authorized. Prefer local
inference for restricted data.

## Feature crosswalk

| Original BERLIN feature | Workbench integration / agent action |
|---|---|
| Multi-capture 10x MTX | Stage RNA matrices with barcodes/features, explicit consistent feature universe, anonymous capture IDs, then load manually |
| QC / ribosomal / complexity / per-capture review | Existing 68-check, 17-stage structured QC playbook, compare reversible filter previews, audit and human-only approval |
| SingleR | Actual local celldex and researcher atlas SingleR predictions, main/fine, cell/cluster scope |
| scGate | Local species panels, official downloaded models, original BERLIN signature list and positive gates, custom original-format hierarchical model |
| ScType | Original 15 tissue resources, specificity-weighted marker scoring with observed-marker coverage, optional immune negative markers, per-cell and cluster evidence; human-oriented |
| Gene-set intersection / Jaccard | Measured positive cluster markers vs original tissue markers, curated species panels, registered sets and original human/mouse pathway libraries. Literal search, coverage and overlap; descriptive |
| Gene expression dot plot | Measured mean log-normalized expression and raw-count detection by graph cluster |
| Cell-cycle scoring | Actual Seurat S/G2M and phase; no automatic regression |
| Optional covariate regression | Copy-only comparison of PC correlations after regression; no automatic adoption |
| DoubletFinder | Per real capture, expected rate saved in QC, explicit exploratory pK, actual predictions, bounded 100–6,000 eligible cells/capture; no deletion |
| Multi-resolution clustering | Same-graph sensitivity with ARI and number of clusters; preserve current graph clustering |
| Survey modes (new) | Run every applicable method locally first (no model calls), then evaluate after (one read-only model pass) or evaluate each step (a [CONTINUE]/[STOP] check after QC, clustering and annotation, for low-quality data) |
| scFlowGate (new) | Shaw-lab flow-cytometry-style gating (CD45 > lineage > cell type) from a paper-backed marker table, human and mouse tables, per-cluster PASS/NOTE/REVIEW lineage QC; bundled, or uses an installed scFlowGate ≥ 0.4.0 |
| scGate mouse/human (updated) | Official human and mouse scGate collections run whole (one label per cell; mouse HiTME); BERLIN positive-only panels kept as a fallback |
| Context from methods (new) | Paste a paper's methods to draft the study and annotation context with supporting quotes; the researcher saves it |
| Sorted populations (new) | Declare e.g. CD8 T-cell sorted; identities outside the sort are flagged as potentially false in ranking, references, scGate and proposals |
| Batch integration (new) | SCTransform v2 + CCA, RPCA or Harmony on a chosen batch column; stored separately and compared before vs after (ARI, batch mixing, identity cross-tables, Excel). Warns when batch is nested in condition |
| tSNE / UMAP | Extra tSNE reduction and existing UMAP; use graph evidence, not embedding geometry |
| Tissue-specific reference atlas | Seurat anchor label transfer, SingleR and optional Azimuth, all locally executed |
| Export | Extended metadata, RDS with reference predictions and sensitivity assignments, cluster RDS, optional H5Seurat, HTML report, audit CSV |
| Original UMAP app | Remains intact in inst/UMAP_App; not rewritten |

The updated workbench uses validated adapters for original algorithms and resources rather than
executing arbitrary original scripts with side effects. ScType is a BERLIN-style reimplementation
of the original score calculation, not a claim of bit-identical results. Original mouse and human
pathway libraries are read from the installed BERLIN package. Neither case conversion nor a score
is evidence of orthology, cell identity or malignant status.

Agent discovery: `list_berlin_resources`, `list_berlin_gene_sets`,
`list_berlin_gate_signatures`. Every execution adapter has typed arguments and a required stage.
The user must review every proposed identity in Annotation: **Would this cell type occur in this
experimental design?** Manual approvals are not agent-callable.

## Agent session memory

Within a session the agent keeps a complete decision trace: every request, reasoning summary (when the model
provides one), tool call with arguments, tool result and answer. Earlier steps are replayed to the model on
later requests so it stays consistent with earlier decisions; the current analysis state is always sent fresh
and takes precedence. The trace is shown under History → Agent decision trace, downloadable as CSV/JSON, and
included in the HTML report. It ends with the session unless downloaded.

## Validation and limitations

`inst/Agent_App/tests/run_unit_tests.R` runs 130 offline, deterministic unit tests (testthat) in 13 modules:
input contracts, tool registry and validation, QC and human approval, the analysis pipeline, the 17-stage
playbook, cell-identity review, BERLIN resources, reference adapters, the agent tool loop (scripted mock models
for both API styles), session memory, report/export, the Shiny app, and data protection. Accuracy is checked
against the simulated data's known truth (for example, clustering recovers the four simulated populations
exactly). It writes an HTML report, CSV and JUnit XML. The older `tests/*_smoke.R` scripts also remain.

Verified on R 4.4.3 with Seurat 5.5.1 (Linux): all tests pass; the three reference tests that need SingleR/celldex,
scGate or Azimuth are skipped when those optional packages are absent. Tests use simulated data and mock models:
they show the code works as designed, not how it performs on real tissue or with a live model. Run the suite
in your own environment, and test optional packages, public atlas downloads and a live API call there before
production or publication.

Raw droplets/FASTQ reprocessing, ambient correction, integrated batch corrections, donor-level
pseudobulk DE, composition, trajectory and multimodal inference remain QC-led recommendations
or future analysis adapters, not implemented algorithms. Existing connectivity is a descriptive
ligand–receptor screen, not CellChat or validated communication evidence. Generic H5Seurat and
metadata exports are not certified ISCVA-compliant. No diagnosis or clinical-grade claims.

## License

BERLIN-LogiQC is released under the **BSD 3-Clause License**. Copyright 2026 Moffitt Cancer Center.
See [LICENSE](LICENSE) for the full text; each source file carries `SPDX-License-Identifier: BSD-3-Clause`.

inst/Agent_App/scFlowGate is a bundled copy of scFlowGate (https://github.com/shawlab-moffitt/scFlowGate), also BSD-3-Clause, Copyright 2026 Moffitt Cancer Center; an installed scFlowGate >= 0.4.0 is used instead when present.

Components that keep their own licenses (not covered by the BSD-3-Clause license above):

- knowledge/berlin_markers (ScType_*_Geneset_DB.rda): ScType tissue marker databases (Ianevski et al. 2022,
  Nature Communications) as distributed with the BERLIN package; they remain under the license of their source
  (ScType: GPL-3).
- R packages the app calls (Seurat, SingleR, scGate, CellChat, UCell and others) are separate works under their own
  licenses and are not distributed here. scGate models downloaded to references/ and the MSigDB gene-set library in
  knowledge/gsea/ are kept locally and are not part of this repository.
