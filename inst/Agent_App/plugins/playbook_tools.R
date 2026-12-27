# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
register_tool("run_playbook_audit","Enumerate all 68 QC checks in step order. Run available deterministic screening adapters; label unavailable, not-yet, and review checks without fabricating results. Does not remove cells.","loaded",
 list(detail=num("Standard full audit",1,1,1,TRUE)),function(s,a) pb_audit(s))
register_tool("get_playbook_check","Retrieve a versioned KB record and its current structured evidence, hypotheses, diagnostics and candidate fixes.","loaded",
 list(check_id=str_param("Exact check ID from audit, e.g. cellqc_high_mito",100)),function(s,a) pb_get_check(s,a$check_id),mutates=FALSE)
register_tool("get_playbook_step","Retrieve checklist records for one of 17 ordered stages, including current coverage statuses.","loaded",
 list(step=num("Step number 0–16",0,0,16,TRUE)),function(s,a) {
  rs<-Filter(function(r) r$step==a$step,pb_kb$records)
  list(current=pb_is_current(s),records=lapply(rs,function(r) list(check_id=r$check_id,title=r$title,
    status=if(is.null(s$playbook$run)) "not_yet" else s$playbook$run$records[[r$check_id]]$status,metric=r$metric)))
 },mutates=FALSE)
register_tool("next_playbook_check","Retrieve the first unresolved flagged, review or unavailable check in ordered audit; do not skip unavailable evidence.","loaded",
 list(detail=num("Standard detail",1,1,1,TRUE)),function(s,a) pb_next(s),mutates=FALSE)
register_tool("record_playbook_decision","Record a structured advisory decision, with every hypothesis enumerated and evidence references to observed keys. JSON object keys hypotheses (array of {cause_id,assessment: supports|contradicts|neutral|unmeasured,evidence_refs: [observed keys]}), recommendation_id (from KB), confidence low|medium|high, rationale (≤1000 characters). Does not act on recommendation; human review always required.","loaded",
 list(check_id=str_param("Exact check ID",100),decision_json=str_param("JSON object conforming to DecisionRecord input. No invented metrics or scores.",8000)),function(s,a) pb_record_decision(s,a$check_id,a$decision_json))
register_tool("compare_qc_candidates","Simulate no-change and six pooled/capture MAD filters on original counts; rank by frozen target flag reduction, global/capture retention, and known cluster loss. No downstream preservation claim or actual exclusion.","loaded",
 list(target=list(type="string",description="low_depth, high_mito, or combined",maxLength=20,default="low_depth"),
      use_mt=num("1 to include high-MT exclusion if appropriate; 0 default off",0,0,1,TRUE),
      remove_doublets=num("1 to include existing predicted doublet exclusion",0,0,1,TRUE)),function(s,a) do.call(pb_compare_filters,c(list(s),a)))
register_tool("preview_ranked_candidate","Copy one current simulated candidate to the existing QC preview. This does not apply it; human approval stays mandatory.","loaded",
 list(candidate=str_param("Exact candidate ID from comparison, excluding flag_only",100)),function(s,a) pb_select_candidate(s,a$candidate))
register_tool("restore_qc_version_preview","Human-only restore a saved QC mask as a preview; manual confirmation required to apply.","loaded",
 list(version=str_param("Saved version ID",20)),function(s,a) pb_restore_preview(s,a$version),agent_allowed=FALSE)
