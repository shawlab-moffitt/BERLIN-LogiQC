# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Subsetting cells by gene expression or metadata. Previews are agent-callable (aggregate counts only);
# applying or undoing a subset restarts the analysis and stays a researcher decision.
subset_rules_param <- str_param(paste("JSON array of rules. Gene rule: {\"type\":\"gene\",\"genes\":[\"CD3E\",\"CD3D\"],\"logic\":\"any|all|sum\",\"op\":\">\",\"value\":0,",
  "\"scale\":\"counts|lognorm\"}. Metadata rule: {\"type\":\"meta\",\"column\":\"sample\",\"op\":\"in|not_in\",\"levels\":[\"A\",\"B\"]} or {\"type\":\"meta\",\"column\":\"nCount_RNA\",\"op\":\">\",\"value\":1000}."),6000)
register_tool("preview_subset","Preview a cell subset: how many cells each rule matches and how many would remain per sample. Does not change the data.","loaded",
  list(rules=subset_rules_param,combine=ann_str_default("all (AND) or any (OR)",3,"all"),mode=ann_str_default("keep or remove the matching cells",6,"keep")),
  function(s,a) {p <- subset_preview(s,subset_parse_rules(a$rules),a$combine,a$mode); p$keep <- NULL; p},mutates=FALSE)
register_tool("subset_cells","Apply a cell subset: the kept cells become a new dataset (raw counts) at the loaded stage; QC and all later steps are rerun. The full dataset is kept for restore_all_cells.","loaded",
  list(rules=subset_rules_param,combine=ann_str_default("all (AND) or any (OR)",3,"all"),mode=ann_str_default("keep or remove the matching cells",6,"keep")),
  function(s,a) subset_apply(s,subset_parse_rules(a$rules),a$combine,a$mode),agent_allowed=FALSE)
register_tool("restore_all_cells","Undo subsetting: reload the full dataset (the subset's analysis is discarded).","loaded",list(),function(s,a) subset_restore(s),agent_allowed=FALSE)
register_tool("get_subset_summary","Read the subsetting applied to this dataset (rules, cells kept of the full dataset).","loaded",list(),
  function(s,a) subset_summary(s) %||% list(applied="none"),mutates=FALSE)
