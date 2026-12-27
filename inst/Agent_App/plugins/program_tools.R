# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Functional programs: score, prioritize per cluster and cell, and write columns into the Seurat object.
register_tool("score_functional_programs",paste("Score every cell for functional programs (default: T-cell states incl. stemness, exhaustion, effector, proliferation, IFN,",
  "plus activation, inflammatory, stress, hypoxia, MHC-II, OXPHOS), prioritize the top program per cluster and per cell, and write functional_program,",
  "functional_program_2nd, functional_program_cell, final_cell_type and final_identity_program into the Seurat object."),"clustered",
  list(groups=ann_str_default("Comma-separated program names from list_lineage_gene_sets, or default",1500,"default"),
       custom=ann_str_default("Own programs 'Name: GENE1, GENE2, GENE3; Name2: ...' or none",1500,"none")),
  function(s,a) prog_score(s,if(identical(a$groups,"default")) prog_default_groups() else trimws(strsplit(a$groups,",",fixed=TRUE)[[1]]),if(identical(a$custom,"none")) "" else a$custom))
register_tool("get_functional_programs","Read the prioritized functional program (and second program) of every cluster, with z-scores.","clustered",
  list(),function(s,a) {z<-prog_summary(s); if(is.null(z)) stop("Run score_functional_programs first."); z},mutates=FALSE)
register_tool("score_tam_subtypes",paste("Score macrophage-like clusters for the seven TAM functional subtypes of Ma, Black & Qian (Trends Immunol 2022): IFN-, Reg-, Inflam-,",
  "LA-, Angio-, RTM- and Prolif-TAMs. Writes tam_subtype (cluster) and tam_subtype_cell into the object. clusters = auto (annotated macrophage / monocyte / myeloid,",
  "else high macrophage core score) or comma-separated cluster ids."),"clustered",
  list(clusters=ann_str_default("auto or comma-separated cluster ids",200,"auto")),function(s,a) tam_score(s,a$clusters))
register_tool("get_tam_subtypes","Read the TAM subtype result per macrophage-like cluster (dominant subtype, % of cells, composition).","clustered",
  list(),function(s,a) {z<-tam_summary(s); if(is.null(z)) stop("Run score_tam_subtypes first."); z},mutates=FALSE)
