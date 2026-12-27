# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# PB: 17-stage QC playbook
use_app_dir()
test_that("PB-01 | the playbook audit enumerates all 68 checks", {
  s<-fx_run(fx_loaded(),"run_playbook_audit",detail=1); expect_equal(nrow(pb_ledger(s)),68)
})
test_that("PB-02 | checks span 17 ordered stages", {
  s<-fx_run(fx_loaded(),"run_playbook_audit",detail=1); expect_equal(length(unique(pb_ledger(s)$step)),17)
})
test_that("PB-03 | unavailable evidence is never reported as a pass", {
  s<-fx_run(fx_loaded(),"run_playbook_audit",detail=1); L<-pb_ledger(s)
  expect_true(all(L$status %in% c("screen_clear","flagged","review","unavailable","not_yet","not_applicable")))
  expect_gt(sum(L$status=="unavailable"),0)
})
test_that("PB-04 | next_playbook_check returns knowledge-base and observed evidence", {
  s<-fx_run(fx_loaded(),"run_playbook_audit",detail=1); z<-dispatch(s,"next_playbook_check",list(detail=1),"agent")
  expect_true(z$result$ok); expect_true(all(c("kb","evidence") %in% names(z$result$data)))
})
test_that("PB-05 | a recorded decision with an invented evidence key is rejected", {
  s<-fx_run(fx_loaded(),"run_playbook_audit",detail=1); id<-pb_ledger(s)$check_id[1]
  bad<-json(list(check_id=id,recommendation="flag_only",confidence="low",rationale="x",evidence_refs=list("made_up_key")))
  expect_false(dispatch(s,"record_playbook_decision",list(check_id=id,decision_json=bad),"agent")$result$ok)
})
test_that("PB-06 | knowledge-base JSON files parse", {
  for(f in list.files("knowledge",pattern="\\.json$",full.names=TRUE)) expect_silent(jsonlite::fromJSON(f,simplifyVector=FALSE))
})
