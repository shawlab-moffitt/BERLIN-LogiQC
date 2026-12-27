# scFlowGate

<!-- badges: start -->
[![R-CMD-check](https://github.com/shawlab-moffitt/scFlowGate/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/shawlab-moffitt/scFlowGate/actions/workflows/R-CMD-check.yaml)
[![License: BSD-3-Clause](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)](LICENSE.md)
<!-- badges: end -->

Flow-cytometry-style gating of single-cell RNA-seq, driven by the Shaw-lab marker
table (`BM_Immune_Cell_Markers.xlsx`: 89 bone-marrow, blood, skin-resident, skin-cancer,
fibroblast-subtype and adipose cell types, 213 markers / 230 genes, each with a key paper).

Like [scGate](https://github.com/carmonalab/scGate), cells are gated hierarchically with
kNN-smoothed expression. The difference is that every marker in the table is read the
way a cytometrist reads a channel:

```
All cells
 └─ CD45 (PTPRC)+  Immune          └─ CD45-  Non-immune
     ├─ CD3+ T cell                    ├─ KRT5/14+ Keratinocyte / epithelial
     │   ├─ Naive CD8: CD8A+ CCR7+ SELL+ CD27+ CD28+ FAS-
     │   └─ ... (one gate per cell type, from the table)
     ├─ CD19/CD79+ B / plasma          ├─ PMEL/MLANA/SOX10+ Melanocytic
     ├─ CD3- NK / ILC                  ├─ COL1A1/DCN/PDGFRA+ Fibroblast: dermal, papillary,
     │                                 │     reticular, PI16+, COL15A1+, dermal papilla,
     │                                 │     myCAF/iCAF/apCAF, committed preadipocyte
     │                                 ├─ ADIPOQ/PLIN1/LEP+ Adipocyte
     ├─ Monocyte / macrophage / DC     ├─ CD31/VE-cadherin+ Endothelial
     ├─ Granulocyte                    └─ RGS5/PDGFRB+ Perivascular
     ├─ Mast cell / basophil
     └─ CD34+ Progenitor
```

Print the full tree with `fg_gate_tree()`.

## Install

```r
# install.packages("remotes")
remotes::install_github("shawlab-moffitt/scFlowGate")

# with the vignette
remotes::install_github("shawlab-moffitt/scFlowGate", build_vignettes = TRUE)
vignette("scFlowGate")
```

`pak::pak("shawlab-moffitt/scFlowGate")` and `devtools::install_github()` also work.
The only hard dependency is **Matrix**. Optional packages:

| Package | For |
|---|---|
| RANN | fast kNN search (recommended above ~20k cells) |
| ggplot2 | `fg_biaxial()`, `fg_qc_plot()` |
| readxl | `fg_read_workbook()` (edited copies of the marker workbook) |
| SeuratObject | Seurat input |
| SingleCellExperiment, SummarizedExperiment | SCE input |

```r
install.packages(c("RANN", "ggplot2", "readxl"))
```

Try it without your own data:

```r
library(scFlowGate)
sim <- fg_simulate(n_per_type = 30, context = "blood")
res <- fg_gate(sim$counts, context = "blood", clusters = sim$truth)
res
fg_qc_plot(res)
```

## Use

```r
library(scFlowGate)
obj <- scFlowGate(seurat_obj, context = "skin_cancer")   # adds fg_* columns to meta.data
res <- fg_gate(seurat_obj, context = "skin_cancer")      # full result object

fg_summary(res)                                    # population table (n, %, score, ambiguity)
fg_marker_check(res, "Tumour-infiltrating Treg")   # back-gating: expected vs observed per marker
fg_biaxial(res, "CD3E", "CD8A", parent = "T cell") # 2-D "flow plot" with gates and quadrant %
fg_explain(res, "AAACCTGAGAAGGCCT-1")              # marker-by-marker reason for one cell
```

Input can be a genes x cells matrix (counts or log-normalised; gene symbols as row names),
a Seurat object (v4/v5) or a SingleCellExperiment. See `vignette("scFlowGate")` and
`inst/examples/example_seurat.R`. Every function has a help page (`?fg_gate`).

`context` picks the candidate cell types: `"blood"` (41), `"bone_marrow"` (51),
`"skin_cancer"` (79: everything except marrow-only progenitors) or `"all"` (89).
`cell_types =` gives an explicit list.

## Mouse

```r
res <- fg_gate(mouse_obj, species = "mouse", context = "all", clusters = "seurat_clusters")
fg_gate_tree(species = "mouse")
```

`species = "mouse"` uses `inst/extdata/celltype_gates_mouse.tsv` and `lineage_gates_mouse.tsv`: 84 cell types in
mouse (MGI) gene symbols, with `Ptprc` as the CD45 gene. The table is built from the human one by
`data-raw/make_mouse_gates.R`: HGNC-MGI orthologs (babelgene), then curated overrides where the
ortholog is missing or is not the marker used in mouse. Every change is explained in the `mouse_note` column:

| Human marker | Mouse genes | Why |
|---|---|---|
| CD66b (CEACAM8) | Ly6g | no mouse ortholog; Ly6G marks mouse neutrophils |
| Siglec-8 | Siglecf | mouse eosinophil marker |
| BDCA-2 (CLEC4C), ILT7 (LILRA4) | Siglech | mouse pDC marker |
| CD56 (NCAM1) | Klrb1c, Ncr1 | CD56 is not an NK marker in mouse |
| CD161 (KLRB1) | Klrb1c | NK1.1 |
| HLA-DR | H2-Aa, H2-Ab1, H2-Eb1 | C57BL/6 mice don't express I-E alpha (H2-Ea) |
| CD14 on monocytes | Ly6c2, Cd14 | mouse monocytes split by Ly6C |
| CD1c | Clec4a4, Mgl2 | mouse cDC2 markers |
| LYZ | Lyz2, Lyz1 | Lyz2 is the myeloid lysozyme |

Human-only populations are left out: CD56bright, CD56dim and adaptive NK cells, TEMRA, AS-DC, DC3,
intermediate monocytes, and the human skin tumour cells. So are markers with no mouse counterpart:
GNLY, CD1a, KIRs, human TCR V segments, and CXCL13 on exhausted CD8 T cells.
`inst/extdata/mouse_gates_dropped.md` lists them all. The mouse table adds:

* Immature (CD27+ CD11b−) and mature (CD27− CD11b+) NK cells (10.1182/blood-2008-10-187179)
* Terminal effector CD8 T cells, KLRG1hi CD127lo (10.1016/j.immuni.2007.07.010)
* Effector-like exhausted CD8 T cells, CX3CR1+ TIM-3+ TCF-1− (10.1016/j.immuni.2019.11.002, 10.1016/j.immuni.2019.10.009)

If the gene symbols don't fit the chosen species (human symbols with `species = "mouse"`, or the
reverse), `fg_gate()` stops and suggests the other species.

## Annotating clusters

```r
obj <- scFlowGate(obj, context = "skin_cancer", clusters = "seurat_clusters")
res <- fg_gate(obj, context = "skin_cancer", clusters = "seurat_clusters")
res$clusters          # one row per cluster: call, purity, composition, QC status and flags
fg_qc_plot(res)       # lineage composition per cluster, with the cluster call and QC status
```

Each cluster is gated as one population, the way a flow stats table reads "% positive".
A marker is `+` for the cluster when at least 40% of its cells are positive
(`cluster_pos_frac`), and `++` when 40% are bright. The same CD45 > lineage > cell-type
gates are then applied to that profile. The cluster call (`cluster_cell_type`) is set
against the single-cell calls inside the cluster: the majority call (`vote_cell_type`,
`vote_frac`), lineage purity and lineage composition. In the Seurat object each cell gets
`fg_cluster_cell_type` and `fg_cluster_lineage`.

## Lineage-mismatch QC

Every run adds per-cell QC columns.

| Column | Meaning |
|---|---|
| `fg_qc_multi_lineage` | Positive for two incompatible lineages: on ≥ 2 gate genes each after smoothing, or ≥ 3 bright genes each in the cell's own unsmoothed profile. Possible doublet or heavy ambient RNA. |
| `fg_qc_conflict` | Which pair of lineages, e.g. `T cell + Keratinocyte / epithelial` (`(raw)` = seen in the unsmoothed profile). |
| `fg_qc_lineages_passed` | All lineage gates the cell passed. |
| `fg_qc_flag` | `OK`, or any of: multi-lineage; CD45/lineage conflict (CD45 call overruled by the lineage gates); cluster outlier (cell lineage differs from its cluster's call); unresolved. |
| `fg_qc_pass` | No multi-lineage flag and not a cluster outlier. |

Compatible lineage pairs aren't flagged: progenitors with early progeny, granulocyte/mast/
myeloid, T with NK/ILC, and fibroblast with perivascular or adipocyte. Edit them with
`fg_gate(..., compat = fg_lineage_compat(extra_pairs = rbind(c("T cell", "B cell / plasma cell"))))`.

With clusters, `res$clusters$qc_status` is `PASS`, `NOTE` or `REVIEW`:

| Flag | Status |
|---|---|
| lineage mismatch (cluster profile vs the cells' majority lineage) | REVIEW |
| mixed lineage (lineage purity < 0.8) | REVIEW |
| possible doublets (> 10% multi-lineage cells) | REVIEW |
| markers disagree with call (≥ 2 of the called type's markers contradict the cluster's % positive; listed in `marker_mismatches`) | REVIEW |
| CD45 mixed (20–80% PTPRC+) | NOTE |
| cell type differs from cell majority | NOTE |
| mostly unresolved (> 50%) | NOTE |

## CD45 isoforms from splice junctions

RNA expression can't separate CD45RA from CD45RO, so the table's isoform markers are skipped
unless you supply junction reads. PTPRC exons 4, 5 and 6 (A, B, C) encode the CD45RA, RB and
RC epitopes, and CD45RO skips all three. The ten junctions between exon 3, A, B, C and exon 7
show which exons each transcript carries.

```r
exons <- fg_ptprc_exons(gtf = "genes.gtf.gz")          # or exons = data.frame(...)
attr(exons, "junctions")                                # check these in a genome browser
sj  <- fg_read_starsolo_sj("Solo.out/SJ/raw")           # STARsolo --soloFeatures SJ
iso <- fg_ptprc_isoforms(sj, exons)                     # 10 junction types x cells
iso                                                     # how many cells have reads?

res <- fg_gate(obj, context = "blood", clusters = "seurat_clusters", isoform = iso)
# or, after gating: res <- fg_isoform_refine(res, iso, pool = "cluster")
```

Per cell, the junction reads are pooled (`pool = "knn"`, the default, weights the cell's own
reads as much as all its neighbours together; `"cluster"`; or `"none"`). The fractions are then:

| Value | How it is computed |
|---|---|
| CD45RA PSI | (reads joining exon A ÷ 2) ÷ (that + reads skipping over A) |
| CD45RB PSI, CD45RC PSI | the same for exons B and C |
| CD45RO fraction | exon 3 → exon 7 reads as a share of all reads leaving exon 3 or entering exon 7 |

A marker counts as measured when the pooled reads reach `min_reads` (5). It is positive at
≥ 0.4 and bright at ≥ 0.7. CD45RA and CD45RO then enter the gates like any other marker. For
T-cell gates that list only one of the two, the other is implied (CD45RA− → CD45RO+), so
memory subsets listed only as CD45RA− aren't disadvantaged.

What it adds:

* `fg_cell_type` is re-gated with the isoforms. `fg_cell_type_rna` keeps the RNA-only call,
  and `fg_iso_changed` marks cells whose call changed.
* Per-cell values `fg_iso_CD45RA`, `fg_iso_CD45RB`, `fg_iso_CD45RC`, `fg_iso_CD45RO` and
  `fg_iso_reads`, plus `iso_CD45RA`, `iso_CD45RO` and `iso_reads` per cluster. Cluster calls
  use cluster-pooled reads.
* QC: "isoform conflict" is flagged when the final call still contradicts the measured
  isoform (an expected + marker at ≤ 0.2, or an expected − marker at ≥ 0.4).
  "isoform-adjusted" is flagged when the isoform evidence changed the call.

On simulated blood (41 cell types), junction evidence raised accuracy for the populations
with CD45RA/RO gates. With per-cell pooling (default kNN), 2 PTPRC molecules per cell gave
0.85 → 0.87–0.88, and 6 molecules gave 0.85–0.86 → 0.90. With cluster pooling it rose to
0.93, and cluster calls reached 100%.

**Coverage caveat.** With 10x 3′ chemistry, PTPRC exons 3–7 lie several kb from the captured
3′ end and are rarely sequenced. Expect useful junction counts from 5′ kits, full-length
(Smart-seq2/3) or long-read data. If you have CITE-seq, CD45RA/CD45RO antibodies are the
direct readout.

## How a cell is gated

1. **Pseudo-intensity.** Each panel gene is log-normalised, averaged over the cell's
   k nearest neighbours (default k = 10) to fill in dropouts, then scaled to 0–1 by its
   99.5th percentile. The neighbours come from the object's PCA. If there is none,
   scFlowGate runs a PCA on the panel genes, like clustering a cytometry panel.
2. **Channel calls.** A gene is `+` at ≥ 0.2 and `++` (bright) at ≥ 0.5. You can set
   `thresholds = c(FOXP3 = 0.1)` per gene, or use `cuts = "auto"` for a per-gene Otsu split.
3. **CD45 gate.** PTPRC+ cells are immune. Back-gating rescue: CD45-dim cells that pass
   only immune lineage gates stay immune (plasma cells, basophils, neutrophils). CD45+
   cells that pass only non-immune gates become non-immune (ambient PTPRC).
4. **Lineage gates** (`inst/extdata/lineage_gates.tsv`): at least one positive gene, and
   no exclusion gene above 0.35.
5. **Cell-type gates** (`inst/extdata/celltype_gates.tsv`, exported from the workbook):

   | Table call | Gate rule | Weight |
   |---|---|---|
   | `+`, `+/lo` | positive | 1 |
   | `++` | bright (half credit if only positive) | 1 |
   | `−` | negative | 1 |
   | `dim`, `lo`, `int`, `−/lo`, `lo/−` | not bright | 0.5 |
   | `+/−`, `−/+`, `+/var` | not used (variable) | 0 |

   Markers that RNA cannot read are skipped: isoforms (CD45RA/RO) and tetramer reagents
   (MR1/CD1d). Glycan epitopes count half, because the listed gene is the enzyme that makes them.
   A cell passes a gate when it meets ≥ 70% of the weighted markers (`min_score`). The gate
   must have ≥ 50% of its marker weight measured (`min_coverage`), and the cell must pass
   the gate's lineage.
6. **Choosing between gates.** Among the gates a cell passes, the one with the most net
   evidence wins: markers passed minus 2 × markers failed. So a fully specified gate
   (GMP: CD34+ CD38+ CD123lo CD45RA+) beats a broad parent gate the cell also meets
   (MPP: CD34+ CD38−), as in sequential gating. A call is flagged `fg_ambiguous` when the
   runner-up is within one marker of evidence.
7. Cells that pass no cell-type gate are labelled at the deepest level they did pass,
   for example `T cell (unresolved)`.

Output columns: `fg_level1, fg_cd45, fg_lineage, fg_cell_type, fg_score, fg_second,
fg_second_score, fg_margin, fg_ambiguous, fg_path` (e.g. `CD45+ > T cell > Naive CD8 T cell`).

## Editing the gates

A copy of the workbook ships with the package:
`system.file("extdata", "BM_Immune_Cell_Markers.xlsx", package = "scFlowGate")`.
Edit a copy and call `fg_gate(x, gates = fg_read_workbook("my_markers.xlsx"))`.
You can also edit the two TSV files. New cell types need a lineage: add them to
`lineage_map` in `fg_read_workbook()`.

## Validation so far

* **Simulated data** (`fg_simulate()`; 60 cells per type, populations follow the table,
  Poisson noise, library-size noise and 500 background genes; clusters = true populations):

  | Context | Cell types | Single-cell | Cluster-level | Lineage | Singlets flagged multi-lineage |
  |---|---|---|---|---|---|
  | blood | 41 | 0.91 | 0.95 | ≥ 0.99 | 0.7% |
  | bone_marrow | 51 | 0.71 | 0.86 | ≥ 0.99 | 0% |
  | skin_cancer | 79 | 0.82 | 0.87 | ≥ 0.99 | 1.8% |
  | all | 89 | 0.73 | 0.91 | ≥ 0.99 | 0% |

  With perfect neighbour graphs, single-cell accuracy is 0.95–1.0. The remaining errors are
  mostly between near-identical gates: progenitor subsets, naive vs memory, blood vs dermal
  DC subsets, cSCC vs keratinocytes, and COL15A1+ fibroblasts or apCAFs vs dermal fibroblasts.
* **QC test** (simulated): 60 CD8 TRM + basal keratinocyte doublets were flagged
  multi-lineage 97–100% of the time, against 1–2% of singlets. Their cluster was marked
  REVIEW ("possible doublets"). A cluster made by merging naive B cells with classical
  monocytes was marked REVIEW ("mixed lineage").
* **Real PBMCs** (scanpy `pbmc68k_reduced`; 700 cells, only 765 genes, so 38 of 144 panel
  genes): lineage calls agreed with the sorted-population labels for B cells (88/95),
  monocytes (105/129) and CD4/CD8 T cells (177/184). Cell types whose genes were absent
  (e.g. CD14, CSF1R) were left at lineage level instead of being guessed. With the
  dataset's Louvain clusters, the 13-cell cluster 10 was marked REVIEW as mixed T/myeloid.

This is not yet benchmarked against annotated full-transcriptome atlases. Check new data
with `fg_marker_check()`, `fg_biaxial()` and the cluster QC, as you would back-gate a flow panel.

## Limits

* RNA is not protein. Tetramers and many low-abundance surface proteins can't be read.
  CD45RA/RO need junction reads (see above). CITE-seq ADT data would be the natural extension.
* Subsets defined mainly by protein level (naive vs TCM, CD56bright vs dim) are often
  flagged ambiguous. Read them as "one of these".
* Mature adipocytes rarely survive droplet scRNA-seq. Expect them in single-nucleus data.
* Marker-based doublet flags only catch heterotypic doublets between incompatible
  lineages. Use scDblFinder or a similar tool for the rest.
* Memory: the panel matrices are dense, about 230 genes × cells × 8 bytes each.
  Install `RANN` for data sets over ~20k cells.

## Citation

```r
citation("scFlowGate")
```

Please also cite the key paper listed for each marker you rely on (column
`key_paper_doi` in `fg_load_gates()`, or the workbook's Marker references sheet).

## Development

```r
devtools::document()   # regenerate man/ and NAMESPACE from the roxygen comments
devtools::test()
devtools::check()
```

GitHub Actions runs `R CMD check` on Linux, macOS and Windows for every push and pull
request (`.github/workflows/R-CMD-check.yaml`). Report problems on the
[issue tracker](https://github.com/shawlab-moffitt/scFlowGate/issues).

## How it was developed

scFlowGate was designed and directed by the Shaw Lab at Moffitt Cancer Center and written with
Claude (Anthropic), an AI coding assistant, from the lab's prompts, marker workbook and review.
The marker table, each marker's key paper and the gating strategy come from the lab's curation;
the code was checked with the package's unit tests and `R CMD check`. As with any annotation tool,
check its calls against your own markers before relying on them.

## License

BSD 3-Clause License. Copyright 2026 Moffitt Cancer Center. See `LICENSE.md`.
