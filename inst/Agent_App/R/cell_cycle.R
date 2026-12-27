# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Cell-cycle estimation, part of the initial QC (qc_diagnose).
# As in Seurat: log-normalize (NormalizeData), then CellCycleScoring with cc.genes.updated.2019 (Tirosh et al. 2016),
# mouse symbols matched by case or ortholog (gene_resolve). Adds per cell:
#   S.Score, G2M.Score, Phase, Proliferation.Score = (S.Score + G2M.Score) / 2, CC.Difference = S.Score - G2M.Score.
# The scores are written into the loaded data's metadata, so they travel with the cells after filtering. Regressing
# CC.Difference at SCTransform (step 3) removes the S-versus-G2M difference but keeps the cycling-versus-resting
# difference; regressing S.Score and G2M.Score removes all cell-cycle signal.

cc_gene_sets <- function(u) {
  e <- new.env(parent=baseenv()); utils::data("cc.genes.updated.2019",package="Seurat",envir=e); db <- e$cc.genes.updated.2019
  list(s=gene_resolve(db$s.genes,u),g2m=gene_resolve(db$g2m.genes,u),n_s=length(db$s.genes),n_g2m=length(db$g2m.genes))
}
cc_score_object <- function(obj,seed=42) {
  g <- cc_gene_sets(rownames(obj))
  if(min(length(g$s),length(g$g2m))<5) stop("Cannot score the cell cycle: fewer than 5 S or G2M marker genes are measured.")
  obj <- Seurat::CellCycleScoring(obj,s.features=g$s,g2m.features=g$g2m,set.ident=FALSE,seed=seed,ctrl=min(100L,max(10L,floor(nrow(obj)/50))))
  obj$Proliferation.Score <- (obj$S.Score+obj$G2M.Score)/2
  obj$CC.Difference <- obj$S.Score-obj$G2M.Score
  attr(obj,"cc_genes") <- g; obj
}

qc_cell_cycle <- function(s) {
  need(s,"loaded")
  obj <- s$raw; Seurat::DefaultAssay(obj) <- "RNA"
  obj <- suppressWarnings(Seurat::NormalizeData(obj,normalization.method="LogNormalize",scale.factor=1e4,verbose=FALSE))
  obj <- cc_score_object(obj); g <- attr(obj,"cc_genes")
  m <- obj[[c("S.Score","G2M.Score","Phase","Proliferation.Score","CC.Difference")]]
  zero <- Matrix::colSums(SeuratObject::LayerData(obj,assay="RNA",layer="counts"))<=0; m[zero,] <- NA
  gf <- s$qc_config$group_field %||% "none"
  grp <- if(!identical(gf,"none") && gf %in% names(obj[[]])) as.character(obj[[gf]][,1]) else rep("all cells",ncol(obj))
  ph <- factor(m$Phase,levels=c("G1","S","G2M"))
  by <- do.call(rbind,lapply(sort(unique(grp)),function(v) {i <- grp==v & !is.na(ph)
    data.frame(group=v,cells=sum(i),G1_pct=round(100*mean(ph[i]=="G1"),1),S_pct=round(100*mean(ph[i]=="S"),1),G2M_pct=round(100*mean(ph[i]=="G2M"),1),
      cycling_pct=round(100*mean(ph[i]!="G1"),1),mean_proliferation=round(mean(m$Proliferation.Score[i]),3),stringsAsFactors=FALSE)}))
  ok <- !is.na(ph)
  list(cells=data.frame(cell=colnames(obj),m,group=grp,stringsAsFactors=FALSE),by_group=by,
    overall=list(cells=sum(ok),G1_pct=round(100*mean(ph[ok]=="G1"),1),S_pct=round(100*mean(ph[ok]=="S"),1),G2M_pct=round(100*mean(ph[ok]=="G2M"),1),
      cycling_pct=round(100*mean(ph[ok]!="G1"),1)),
    genes=list(s_used=length(g$s),s_total=g$n_s,g2m_used=length(g$g2m),g2m_total=g$n_g2m),
    method="Seurat NormalizeData (log, 10,000 scale factor) + CellCycleScoring with cc.genes.updated.2019")
}

cc_findings <- function(cc) {
  if(is.null(cc)) return(NULL); o <- cc$overall; b <- cc$by_group; rows <- list()
  add <- function(level,issue,evidence,action) rows[[length(rows)+1L]] <<- data.frame(level,issue,evidence,action,stringsAsFactors=FALSE)
  add("INFO","Cell-cycle phase estimated",paste0(o$cycling_pct,"% of cells in S or G2M (S ",o$S_pct,"%, G2M ",o$G2M_pct,"%); ",cc$genes$s_used,"/",cc$genes$s_total," S and ",
    cc$genes$g2m_used,"/",cc$genes$g2m_total," G2M genes measured."),"Scores are added as S.Score, G2M.Score, Phase, Proliferation.Score and CC.Difference.")
  if(o$cycling_pct>=30) add("REVIEW","Many cycling cells",paste0(o$cycling_pct,"% of cells are in S or G2M."),
    "Consider regressing CC.Difference at SCTransform (step 3): it removes the S-versus-G2M difference but keeps cycling and resting cells apart. Regress S and G2M scores only if proliferation is not of interest.")
  if(nrow(b)>1 && diff(range(b$cycling_pct))>=20) add("REVIEW","Cycling fraction differs between captures",
    paste0("Cycling cells range from ",min(b$cycling_pct),"% (",b$group[which.min(b$cycling_pct)],") to ",max(b$cycling_pct),"% (",b$group[which.max(b$cycling_pct)],")."),
    "Check whether this is biology (e.g. treatment) or capture quality before regressing; regressing it can remove a real difference between conditions.")
  do.call(rbind,rows)
}

qc_cell_cycle_plot <- function(s) {
  cc <- s$qc_diagnostics$cell_cycle; if(is.null(cc)) stop("Run QC diagnostics first.")
  b <- cc$by_group; long <- data.frame(group=rep(b$group,3),phase=factor(rep(c("G1","S","G2M"),each=nrow(b)),levels=c("G2M","S","G1")),pct=c(b$G1_pct,b$S_pct,b$G2M_pct))
  cols <- c(G1="#C9D3D8",S="#4E9AA6",G2M="#C2410C")
  p1 <- ggplot2::ggplot(long,ggplot2::aes(group,pct,fill=phase))+ggplot2::geom_col(width=.75)+ggplot2::scale_fill_manual(values=cols,name="Phase")+
    ggplot2::labs(x=NULL,y="% of cells",title="Cell-cycle phase per capture")+plot_style()+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=30,hjust=1))
  d <- cc$cells[!is.na(cc$cells$Phase),,drop=FALSE]; if(nrow(d)>20000) d <- d[sample.int(nrow(d),20000),]
  p2 <- ggplot2::ggplot(d,ggplot2::aes(S.Score,G2M.Score,colour=Phase))+ggplot2::geom_point(size=.35,alpha=.5)+ggplot2::scale_colour_manual(values=cols)+
    ggplot2::geom_abline(slope=1,intercept=0,linetype=2,colour="#6B7280")+ggplot2::labs(title="S and G2M scores per cell")+plot_style()+ggplot2::theme(aspect.ratio=1)
  patchwork::wrap_plots(p1,p2,ncol=2,widths=c(1.2,1))
}
