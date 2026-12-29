# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Sex-gene check: Xist / Tsix and Y-chromosome genes per cluster and sample; flags clusters whose sex differs from the host.
register_tool("run_sex_check",paste("Call each cell female-like (Xist/Tsix), male-like (Y-chromosome genes such as Ddx3y, Kdm5d, Eif2s3y, Uty), both or undetermined",
  "from raw counts, then summarise per cluster and sample. Clusters of the other sex than the host (declared, or the dataset majority) are flagged as candidate",
  "tumour, graft or donor cells; mixed clusters as possible doublets or host and tumour cells together. Evidence only: nothing is removed or relabelled."),"clustered",
  list(host_sex=list(type="string",description="Sex of the host animal or patient: female, male or unknown (then the dataset majority is the reference)",maxLength=7,default="unknown")),
  function(s,a) {if(!a$host_sex %in% c("unknown","female","male")) stop("Choose host_sex: female, male or unknown.")
    run_sex_check(s,host_sex=a$host_sex)})
register_tool("get_sex_check_summary","Return the latest sex-gene check per cluster and per sample (percent female-like, male-like, both, undetermined; call; flags). Aggregate only.","clustered",
  list(),function(s,a) {z<-sex_check_summary(s); if(!isTRUE(z$run)) stop("Run the sex-gene check first."); z},mutates=FALSE)
