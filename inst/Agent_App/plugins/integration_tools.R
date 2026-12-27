# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Batch integration is chosen at normalization (see the normalize tool); this reads its check.
register_tool("compare_integration",paste("Return the batch-integration check for an integrated analysis: integrated (active) vs unintegrated clustering",
  "of the same SCTransform PCA, with cluster agreement (ARI) and batch mixing (aggregate tables only)."),"clustered",
  list(),function(s,a) {z<-integration_summary(s); if(is.null(z)) stop("The analysis is not integrated: normalize with method sct and a batch_field, then run PCA and clustering."); z},mutates=FALSE)
