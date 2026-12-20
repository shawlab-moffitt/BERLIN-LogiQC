# Context-aware cell type annotation

**Reference mapping extension:** see REFERENCE_MAPPING.md for SingleR, scGate, Seurat transfer and optional Azimuth. The marker ranking remains an independent evidence layer, not a forced vote.

This edition extends the 17-stage QC Playbook rather than changing its scope. Annotation corresponds to playbook step 12, after graph clustering and cluster-marker discovery. Analysis remains exploratory, local-first and manually usable without an API key.

## Workflow

1. Load counts and confirm design in Playbook and preparation/capture in QC. Complete an approved filtering plan, normalization, PCA, clustering and exploratory positive marker discovery.
2. Open Annotation, confirm study species/tissue and specify specimen, sorting/enrichment, experiment/treatment, expected and unexpected lineages or specific identities. Free text is available for biological context. Use non-identifying details only if sharing with an API.
3. Rank all graph clusters. Review evidence for broad and fine-grained identities; inspect the underlying marker effects and detection, lineage anchor groups, competing lineages and functional state evidence. Choose a cluster and ask the agent for a detailed evidence-based proposal, or manually stage a hypothesis.
4. Each proposal prompts the scientist: **Would this cell type reasonably occur under this experimental design?** The question incorporates the saved context. An expected marker pattern is not proof, and an unexpected observation is not an automatic deletion. The investigator must answer expected, plausible, unexpected-but-possible, uncertain, or not expected. Record a decision and reasoning. A weak/conflicting/custom or unexpected candidate needs an explicit exception; uncertain/not-expected identities cannot be approved. Hold, reject and leave unassigned are legitimate outcomes.
5. Identity and functional program are separate fields. A cell type label never replaces the underlying graph cluster IDs. Review the ledger, UMAP and program overlay. The HTML report contains both questions and decisions. Export full evidence and historical reviews as JSON and the current ledger as CSV.

## Deterministic evidence model

The versioned JSON file `knowledge/cell_identity_panels.json` contains 52 original concise identity panels and 8 separate program panels. For human and mouse, panels provide core and supporting markers, lineage anchor groups, alternative-lineage checks, tissue hints and cautions. This is an extensible, deliberately incomplete expert starter catalog, not a reference atlas or a downloaded CellMarker database. Synthetic demo uses the human/mouse union; mixed or other use their shared symbols and need independent species assignment. Ambiguous symbol collisions and missing features are marked unavailable. Ensembl-only data require external mapping.

The pipeline tests positive cluster-versus-rest markers using Seurat FindAllMarkers. A qualifying marker must have positive log fold change >= 0.25, adjusted p <= 0.05, marker pct inside >= 0.10 and inside-minus-outside detection difference >= 0.05. These starting criteria are distinct from the marker search settings, and do not constitute replicate-aware DE. Return thresholds and subsampling can hide true markers. All active-cell detection and mean log-normalized expression are also computed for gene panels. No feature expression or barcode-level table is sent to the model by these tools.

Core/supporting marker weight combines bounded effect size and detection separation, using nominal panel denominators. Molecular score = 0.55 × mean core weight + 0.25 × mean support weight + 0.20 × lineage anchor coverage - 0.12 × up to two conflicting lineages; clipped to 0–1. At least two co-enriched markers from an alternative lineage are required for that conflict cue. Detected anchors are not necessarily DE. Rank first by evidence tier (strong, limited, weak, conflicting, insufficient), then by score with a small bounded context adjustment: explicitly expected +0.08, unexpected -0.08, compatible enrichment +0.04, less expected -0.05, compatible specimen +0.03. No positive DE means no context boost. These are transparent prioritization heuristics, not calibrated posterior probabilities. Recommend unassigned if no strong or limited candidate. Custom hypotheses require >=2 actual qualifying positive marker genes, and require exception review. No expression-derived identity can establish malignant status, antigen specificity, functional exhaustion, invariant NKT, TEMRA, or lineage direction alone.

Functional programs are separately assessed using multiple qualifying upregulated module genes. A state can be proposed only with at least two such markers. Review state evidence and cautions; a module signal is not a functional assay. Incompatible marker co-enrichment may reflect doublets, ambient RNA, real transitions, or heterogeneity; it is not a doublet classifier.

## Agent and governance

`plugins/annotation_tools.R`: rank_cell_identities, inspect_annotation_cluster, inspect_annotation_genes, propose_cell_identity; review_cell_identity is a human-only tool excluded from API schemas. App code asks the saved context question in both the Annotation tab and agent chat, independently of whether the model includes it. All arguments validated; no generated R execution. Manual review validates the exact proposal ID, explicit answer, rationale, evidence and exception rules. Older proposals are invalidated when QC, clustering, markers or context change; the review ledger remains in session. New dataset resets state. Raw counts remain intact. Reporting uses active labels only; previous review records are historical. Connectivity remains graph-cluster-based (labels contextualize results, not the numerical screen).

The manual workflow and local exports do not require a model. Only consented, bounded aggregate data and user-entered study context are sent to the chosen API. The agent's interactive response is free text, while its proposal and review records are structured by code. The tool loop remains bounded; for many clusters work in batches.

## Verification

From the extracted directory after installing dependencies:

    Rscript tests/smoke.R
    Rscript tests/qc_smoke.R
    Rscript tests/playbook_smoke.R
    Rscript tests/annotation_smoke.R

The annotation test uses known synthetic expression programs to evaluate broad marker evidence, context priors, rejection of fabricated genes, prohibition on agent approvals, stale proposal checks, explicit context review and invalidation, preservation of graph IDs, and report inclusion. This release was statically inspected and packaged in an environment without R/Rscript; actual Shiny/Seurat tests and API calls must be run in a compatible R installation. It does not certify annotation accuracy. Validate with independent tissue-matched reference mapping, curated marker resources, protein/TCR/BCR, genotype or CNV evidence as appropriate. For real research, evaluate against annotated held-out datasets, rare populations, unexpected but genuine cell types, doublets, ambient RNA, and nuclei-specific marker loss.

References for method background:
- Seurat FindAllMarkers: https://satijalab.org/seurat/reference/findallmarkers
- Single-cell best practices (cell type annotation): https://www.sc-best-practices.org/cellular_structure/annotation.html
- CellMarker 2.0: https://doi.org/10.1093/nar/gkac947
