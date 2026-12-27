# Third-party notices

The scFlowGate folder is a bundled copy of scFlowGate (https://github.com/shawlab-moffitt/scFlowGate), also BSD-3-Clause, Copyright 2026 Moffitt Cancer Center; an installed scFlowGate >= 0.4.0 is used instead when present.

Components that keep their own licenses (not covered by the BSD-3-Clause license above):

- knowledge/berlin_markers (ScType_*_Geneset_DB.rda): ScType tissue marker databases (Ianevski et al. 2022,
  Nature Communications) as distributed with the BERLIN package; they remain under the license of their source
  (ScType: GPL-3).
- R packages the app calls (Seurat, SingleR, scGate, CellChat, UCell and others) are separate works under their own
  licenses and are not distributed here. scGate models downloaded to references/ and the MSigDB gene-set library in
  knowledge/gsea/ are kept locally and are not part of this repository.
