# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Agent may calculate evidence and stage a proposal, never approve labels.
ann_str_default <- function(desc,max,default) list(type="string",description=desc,maxLength=max,default=default)
register_tool("rank_cell_identities","Rank candidate cell identities separately from functional states using measured positive cluster markers and confirmed study context. Does not apply labels.","clustered",
 list(),function(s,a) ann_rank(s))
register_tool("inspect_annotation_cluster","Inspect a cluster's marker evidence, ranked candidates, states and context question. Use candidate_id for detailed marker support and contradictory evidence.","clustered",
 list(cluster=str_param("Exact graph cluster ID",30),candidate_id=ann_str_default("Panel ID from rank or none",80,"none")),
 function(s,a) ann_get_cluster(s,a$cluster,a$candidate_id),FALSE)
register_tool("inspect_annotation_genes","Return measured in/out-cluster detection, mean log-normalized expression and positive DE evidence for up to 20 exact gene symbols. Missing is not zero.","clustered",
 list(cluster=str_param("Exact graph cluster ID",30),genes=str_param("Comma-separated gene symbols",300)),
 function(s,a) {ann_need(s);ann_evidence(s,a$cluster,ann_token_genes(a$genes))},FALSE)
register_tool("propose_cell_identity","Stage a provisional cell identity and optional independent state. Always return the explicit experimental-context question and ask the scientist to answer it in Annotation. This cannot label cells. Use panel ID or custom or unassigned. Custom label needs at least two measured positive DE genes.","clustered",
 list(cluster=str_param("Exact cluster ID",30),candidate_id=str_param("Panel ID, custom, or unassigned",80),
   label=ann_str_default("Custom identity label only; none for a curated panel",100,"none"),
   state_id=ann_str_default("Supported state panel ID or none",80,"none"),
   support_genes=ann_str_default("Comma-separated measured qualifying positive DE genes or auto for curated panel",300,"auto"),
   contrary_genes=ann_str_default("Measured contrary gene symbols or auto",300,"auto"),
   rationale=ann_str_default("Evidence, alternatives, caveats and biological context",1500,"Marker-panel suggestion for researcher review.")),
 function(s,a) do.call(ann_propose,c(list(s),a)))
register_tool("review_cell_identity","Human-only decision on an exact current proposal after answering whether the identity can occur in the experimental design. Never agent-callable.","clustered",
 list(cluster=str_param("Cluster ID",30),proposal_id=str_param("Exact pending proposal ID",80),
   plausibility=str_param("expected, plausible, unexpected, uncertain, or not_expected",30),
   decision=str_param("approve, approve_exception, hold, reject, unassigned",30),
   user_note=str_param("Researcher's rationale",1500)),
 function(s,a) do.call(ann_commit,c(list(s),a)),agent_allowed=FALSE)
