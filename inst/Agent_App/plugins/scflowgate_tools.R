# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# scFlowGate (Shaw Lab): flow-cytometry-style gating, CD45 > lineage > cell type, human or mouse gate tables.
register_tool("run_scflowgate",paste("Gate cells the way a cytometrist would with scFlowGate (Shaw Lab): CD45 split, lineage gates, then",
  "cell-type gates from a curated, paper-backed marker table, human or mouse by the confirmed species. Gives one call per cell, a call per",
  "cluster with PASS/NOTE/REVIEW lineage QC (mixed lineage, possible doublets), on a copy, without removing cells or applying labels."),"clustered",
  list(context=list(type="string",description="auto (from the specimen), all, blood, bone_marrow or skin_cancer (tissue/tumour, no marrow-only progenitors)",maxLength=20,default="auto"),
       restrict_to_sort=list(type="string",description="yes to test only cell types inside the declared sorted population (finer states), no to test all (detects contamination)",maxLength=3,default="no"),
       k=num("Neighbours used to smooth each marker",10,1,50,TRUE)),
  function(s,a) {
    if(!a$context %in% c("auto",sfg_contexts)) stop("context must be auto, all, blood, bone_marrow or skin_cancer.")
    if(!a$restrict_to_sort %in% c("yes","no")) stop("restrict_to_sort must be yes or no.")
    run_scflowgate(s,context=a$context,restrict_to_sort=a$restrict_to_sort=="yes",k=a$k)
  })
register_tool("get_scflowgate_summary","Return the latest scFlowGate result: lineage composition, multi-lineage %, and per-cluster calls with QC status (aggregate only).","clustered",
  list(),function(s,a) {z<-scflowgate_summary(s); if(is.null(z$run_id)) stop("Run scFlowGate first."); z},mutates=FALSE)
