# BERLIN — reference mapping and agent-guided annotation

This edition adds real R adapters to the existing QC/marker annotation workflow, not placeholders or model-generated labels. The adapters are optional except Seurat transfer (core Seurat dependency). The original RNA counts, graph clusters and UMAP are not overwritten by mapping. An agent can compare measured data, but the researcher must approve each proposed cell identity in Annotation.

## Installation and running

From the extracted BERLIN_Reference folder:

    Rscript install.R
    Rscript install_reference_optional.R singler scgate
    Rscript install_reference_optional.R azimuth   # optional, separate dependency stack
    Rscript -e 'shiny::runApp(".", launch.browser=TRUE)'

Use a recent compatible R/Bioconductor release, Seurat 5 and matching package versions. Azimuth/SeuratData dependencies can be challenging on some platforms; install and test separately. The manual app still works when optional dependencies are missing. Reference data and the official scGate model DB are not bundled; first use may need downloads from their documented public providers. A researcher must authorize public reference/model downloads in Reference mapping before an agent can initiate one. A trusted local reference requires no public download. These adapters run locally, never use a web upload endpoint for query data. API consent is separate and permits aggregate evidence and study context only; avoid identifiable metadata, reference labels and free text.

## Reference selection

In Annotation confirm species, tissue, disease/model, preparation, sorting/enrichment, expected/unexpected cells and biological question. In Reference mapping, the catalog is sorted by species and heuristic tissue clues; a confirmed exact species match is required for built-in or registered references. For mixed-species samples, separate organisms first. Tissue hints do not guarantee tissue or disease fit.

| Method | Built-in reference IDs in catalog | Intended use |
|---|---|---|
| SingleR / celldex | hpca, monaco, blueprint, dice, novershtern | Human broad, immune, immune/stromal or hematopoietic reference |
| SingleR / celldex | immgen, mouse_rnaseq | Mouse immune or broad cell reference |
| Azimuth | pbmcref, bonemarrowref, tonsilref | Human blood, marrow, lymphoid |
| Azimuth | lungref, kidneyref, heartref, pancreasref, adiposeref | Human organ-specific mapping |
| Azimuth | humancortexref, mousecortexref | Human or mouse cortex, respectively |
| SingleR / Seurat transfer | custom1, custom2, custom3 | Researcher-provided same-species tissue/disease/sorted-population atlas |
| scGate | local panel IDs, or model IDs from loaded official scGate DB | Evaluate inclusion in one cell-type gate; not transcriptome atlas mapping |

Reference IDs follow documented catalog entries; catalog presence is not a guarantee of live download availability or compatibility. A human PBMC atlas cannot be treated as a universal tumor atlas. In cancer research, pair an immune reference with tumor/tissue matched reference and use the original marker evidence and study design. A normal kidney or lung reference helps establish a tissue compartment, but cannot establish malignant identity; use appropriate orthogonal evidence (e.g. CNV, genotype, pathology). References lacking treatment-specific states may assign a nearest known class even with a strong score. scGate's local gates are positive-only and derived from BERLIN's own panels. Official scGate models are loaded by species from the published database and preserve their original hierarchy and negative signatures; model definition is retained in the run provenance. Gate positivity is not independent validation of a marker panel. No filtering is applied.

## Custom tissue atlas

Prepare a trusted Seurat v5 RDS with one joined RNA counts layer and a cell-type metadata column (e.g. `cell_type`); or a trusted SummarizedExperiment/SCE RDS with raw numeric counts and colData biological labels. Dense or Matrix sparse counts are supported. Label categories must contain only biological cell types, 2–100 groups, at least three cells per group. Reference has at least 30 cells, no missing labels or zero-count cells; anchor transfer requires ≥50 cells in both datasets. Register in the Shiny tab with exact metadata field, species, tissue, provenance (atlas release/citation, cohort, processing). BERLIN checks the reference checksum and records cell/feature and label counts. Files are not automatically discovered, downloaded or converted. A suitable labeled subset of a Tabula Sapiens/Tabula Muris, lung atlas, kidney atlas, published CLL/AML or tumor-infiltrating T-cell atlas can be supplied through this route after preparing and verifying its raw counts and label taxonomy. References from the user's lab must be authorized for use.

For local units, the query and reference must share at least 200 exact feature identifiers. The user is responsible for gene symbol/Ensembl mapping and consistent gene IDs. Seurat transfer additionally needs ≥100 shared variable features. Larger atlases may exceed Shiny memory/upload limits (current default 300 MB per request); curate a representative reference on the server first. At most three local references are registered per session. Local-only per-cell prediction CSV retains query cell names for use in R. Aggregate exports and the agent exclude raw query/reference cell-level identifiers; biological reference labels and user-entered provenance are included.

## Methods and diagnostics

- **SingleR:** actual `SingleR::SingleR()` with classic reference markers for celldex and Wilcoxon markers for a registered single-cell reference. Uses query log RNA (cell mode) or raw RNA aggregated internally by original cluster (cluster mode), and reference logcounts. Reference label level main/fine supported where available. Reports original and pruned calls locally; summary displays retained label fractions, top competing labels, unresolved or pruned fraction and median delta.next. Cluster-level calls provide no cellular fractions; recommended first for very large data. Cell mode is limited to ≤150,000 active cells; actual memory requirements vary. Match exact feature identifiers and record overlap. 
- **scGate:** actual `scGate::scGate()` on a temporary query copy with existing PCA and seed 42. Local panel gate requires at least two present unambiguous core markers, records present genes and thresholds. Local negative threshold is unused (positive-only model). Downloaded official DB models retain model definitions and may have negative/hierarchical gates. Their explicit per-gene coverage is not measured by this adapter. Each model reports Pure pass fraction, not passing/unavailable and not scored separately. Independent gates can overlap. 
- **Seurat:** actual `FindTransferAnchors()` and `TransferData()` between local reference/query copies using LogNormalize, reference variable features and PCA projection. Record shared feature counts, dimensions and anchor count. Use exploratory minimum transfer score (default 0.5), mark low score unresolved; preserve raw calls/score locally. The score is not calibrated probability.
- **Azimuth:** actual `Azimuth::RunAzimuth()` with documented reference package name, query raw counts, RNA mapping, no ADT transfer. Uses annotation-level field with matching score (default prefer celltype.l2, otherwise first advertised categorical label). Records actual level, available levels, reference package version if installed, min score (0.5), and mapping score if present. Explicit shared feature count not measured by adapter. A compatible Azimuth installation must be tested with actual references; no cross-species conversion or arbitrary model paths.

All methods generate one aggregate row per original graph cluster (per method/reference/level/scope). Cell-level percentages use all cells in that cluster, including unresolved/not scored. The reference tab plots advisory labels on the original UMAP. Pairwise comparison is descriptive exact retained-label spelling among jointly assigned cells, not ontology agreement or accuracy; for gates, shows the fraction passing both. It compares the latest eight runs only. A difference can reflect granularity/synonyms rather than conflicting biology. Never average SingleR deltas, gate pass fractions and anchor scores into a confidence probability or force a consensus vote.

## Agent function calling

- list_annotation_references(): catalog, availability, download permission, local atlas IDs, marker panel IDs, loaded scGate models.
- run_singler(reference_id, level, scope)
- run_scgate(panel_id, pos_thr, neg_thr)
- load_scgate_database()
- run_scgate_database_model(model_id, pos_thr, neg_thr)
- run_seurat_reference(reference_id, dims, min_score)
- run_azimuth(reference_id, level, min_score)
- compare_annotation_methods(cluster): bounded aggregate comparison and provenance, pairwise diagnostics.
- Existing rank_cell_identities, inspect_annotation_cluster, inspect_annotation_genes, propose_cell_identity remain available. Proposals include a current reference evidence snapshot and the obligatory experimental plausibility question.

The agent cannot install packages, register arbitrary files, grant download permission, alter a model path or call review_cell_identity. The scientist must manually answer whether the identity would occur in the study design. New reference mapping invalidates pending proposals and flags active human-reviewed labels as requiring fresh review, without silently replacing them. Changes to QC, clustering, marker discovery or experimental context invalidate current mapping results and annotations. Historical summaries remain available; registered local atlases remain in the current session. Every mapping run executes on an isolated copy or read-only matrices. Reference results and pairwise comparisons are included in final HTML; CSV and JSON evidence exports remain local, with an opt-in local prediction CSV. The normal app's bounded tool loop may require several turns for a comprehensive review.

## Verification and known constraints

    Rscript tests/smoke.R
    Rscript tests/qc_smoke.R
    Rscript tests/playbook_smoke.R
    Rscript tests/annotation_smoke.R
    Rscript tests/reference_smoke.R

The reference smoke test includes a synthetic disjoint query/reference, registration and trust check, pruned-call and denominator summaries, species/permission guard, pending-proposal invalidation, agent schema prohibition, real Seurat transfer and optional real SingleR/scGate runs, and preservation of graph, UMAP and counts. No public atlas network calls in this test. Run a separate integration test using each real public reference with the chosen installation. This archive was statically validated; R/Rscript is unavailable in the build environment, so no R, package, API, or live atlas integration test was executed. Test on a compatible R server before deployment. Benchmark on independent tissue-matched and treatment-matched datasets, including genuine rare populations and unexpected cell states, with expected unassigned behavior.

## Official method documentation

- SingleR Bioconductor book, https://bioconductor.org/books/release/SingleRBook/
- SingleR reference diagnostics, https://bioconductor.org/books/release/SingleRBook/annotation-diagnostics.html
- scGate, https://github.com/carmonalab/scGate
- scGate model DB, https://github.com/carmonalab/scGate_models
- Seurat anchors, https://satijalab.org/seurat/reference/findtransferanchors
- Seurat transfer, https://satijalab.org/seurat/reference/transferdata
- Azimuth tutorial/catalog, https://satijalab.github.io/azimuth/articles/run_azimuth_tutorial.html
- Azimuth RunAzimuth, https://satijalab.github.io/azimuth/reference/RunAzimuth.html
