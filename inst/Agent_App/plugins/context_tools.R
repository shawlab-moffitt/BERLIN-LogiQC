# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Draft the experimental context from methods text that the user pasted into the chat.
# Fills the Playbook and Annotation context forms as a draft only; saving remains a researcher action.
register_tool("propose_study_context","Fill the study and annotation context forms as a DRAFT from a paper's methods text the user provided. Pass only fields the text states, with short verbatim evidence phrases. The researcher reviews and saves; this does not confirm context.","loaded",
 list(context_json=str_param(paste0("JSON object. Keys (all optional): species, tissue, chemistry, modality (RNA only | RNA + ADT | RNA + hashing | RNA + VDJ | RNA + ATAC | Other / unknown), question, expected_cell_types, ",
   "organism (human|mouse|mixed|other), specimen (unknown|blood|marrow|lymphoid|tumor|tissue|kidney|lung|liver|brain|nervous|spleen|culture|heart|pancreas|adipose|tonsil), ",
   "enrichment (unknown|unselected|immune|t_cell|cd8_t|cd4_t|b_cell|epithelial|myeloid|culture|other), model, ",
   "expected and unexpected (comma-separated panel or lineage IDs from list_annotation_references), donor_field, condition_field, batch_field (exact metadata column names), notes, evidence (object: field -> verbatim phrase)."),6000)),
 function(s,a) {if(!exists("ctx_propose",mode="function")) stop("Context drafting module (R/context_extract.R) is not loaded."); ctx_propose(s,a$context_json)})
