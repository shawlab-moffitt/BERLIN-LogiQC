# BERLIN agent-assisted integration (development build)

This update extends **shawlab-moffitt/BERLIN — Basic Exploration of Single-Cell RNAseq Data and Lineages**.
The original source baseline was BERLIN main, commit `f06896b7cc0545906d42874b89d4a760e90945fc`.
The original GPL-3 package, documented exports, marker libraries and old UMAP app remain unchanged except
for the new launcher, development version, added dependency declarations and README instructions.

## Installation

From the extracted bundle, either launch a standalone workbench or integrate into an existing clone.

Standalone (no need to install the full original package for the core workbench):

```r
setwd("BERLIN_Agent_Update/inst/Agent_App") # adjust to your extraction path
source("install.R")
shiny::runApp(".")
```

The original large BERLIN human/mouse gene-set libraries require an installed BERLIN package.
All bundled original ScType tissue signatures and scGate signature data are present locally.

Package integration (recommended for Shaw Lab):

```sh
git clone https://github.com/shawlab-moffitt/BERLIN.git
Rscript BERLIN_Agent_Update/integrate_berlin_agent.R ./BERLIN
cd BERLIN
Rscript -e 'remotes::install_local(".", dependencies=TRUE, upgrade="never")'
Rscript -e 'BERLIN::berlin_agent_app()'
```

The integration script stops if a new agent app or launcher already exists, rather than overwriting
other work. Use a feature branch and review git diff before committing. Original package dependencies
are preserved; use a compatible R / Bioconductor environment. For a lighter deployment, install only
the app dependencies and run the standalone app. Optional reference and QC packages have separate
installation scripts. Seurat 5.1+ recommended to match the upstream BERLIN package.

## API

No key is needed for manual use. Configure server environment variables before R startup,
or set them inside the R session before launch. Example:

```r
Sys.setenv(BERLIN_API_STYLE="responses", BERLIN_MODEL="gpt-5-mini")
# Set BERLIN_API_KEY or OPENAI_API_KEY securely outside the script.
# OpenAI-compatible endpoint: BERLIN_API_STYLE="chat", BERLIN_API_BASE="https://your-server/v1"
BERLIN::berlin_agent_app()
```

See .Renviron.example (no secret included). Older CELLPILOT_ API variables still work as fallback.
A researcher must consent to send bounded aggregate QC, query descriptions, gene/marker/gene-set names,
context, cluster and method summaries. Raw UMI matrices, cell IDs and local filenames are not intended to
leave R. Do not enter patient identifiers in context, labels or gene-set/model names. Public reference
downloads are separately authorized. Prefer local inference for restricted data.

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

## Validation and limitations

The bundled R smoke tests include synthetic counts, actual reference mapping where dependencies exist,
49 registered tools (46 callable by the agent), raw-count preservation, annotation review guards, marker resources, local export,
and multi-capture import. Run `Rscript tests/berlin_smoke.R` and the existing tests within the app directory.
The authoring environment did not have R or Rscript; package installation, R parsing, Shiny launch,
dependency compatibility and numerical execution could not be tested here. Perform these before
production or publication. Optional packages and public atlas downloads must be tested in the target
environment. The package has not been pushed to GitHub.

Raw droplets/FASTQ reprocessing, ambient correction, integrated batch corrections, donor-level
pseudobulk DE, composition, trajectory and multimodal inference remain QC-led recommendations
or future analysis adapters, not implemented algorithms. Existing connectivity is a descriptive
ligand–receptor screen, not CellChat or validated communication evidence. Generic H5Seurat and
metadata exports are not certified ISCVA-compliant. No diagnosis or clinical-grade claims.
