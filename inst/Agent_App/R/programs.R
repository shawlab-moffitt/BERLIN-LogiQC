# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
# Functional programs: score every cell for a library of programs (T-cell states and general programs from
# knowledge/lineage_gene_sets.csv, plus your own gene lists), then prioritize per cluster and per cell, and write
# the result into the Seurat object next to the final cell type.
#
# Scores: UCell (rank-based, robust to depth) on the chosen expression values when installed, else Seurat module scores.
# Cluster priority: each program's mean score per cluster, z-scored across clusters; the program with the highest z
#   (at least 0.5 SD above the other clusters) is the cluster's prioritized program, the next one is second.
# Cell priority: each program's score z-scored across cells; the top program when it is at least 1 SD above average.
# Columns written: prog_<program> (scores), functional_program, functional_program_2nd, functional_program_cell,
#   final_cell_type, final_cell_type_status, final_identity_program ("cell type · program").

prog_default_groups <- function() lineage_kb$group[lineage_kb$category %in% c("T-cell states","Functional programs")]
prog_col <- function(g) paste0("prog_",gsub("_+","_",gsub("[^A-Za-z0-9]+","_",g)) |> sub(pattern="_$",replacement=""))

prog_gene_sets <- function(s,groups=prog_default_groups(),custom=NULL) {
  sp <- lineage_species(s); u <- expr_genes(s)
  sets <- lapply(setNames(groups,groups),function(g) {r<-lineage_kb[lineage_kb$group==g,][1,]; gene_resolve(trimws(strsplit(r[[sp]],";",fixed=TRUE)[[1]]),u)})
  if(length(custom)) for(n in names(custom)) sets[[n]] <- gene_resolve(custom[[n]],u)
  sets[lengths(sets)>=3]
}

# custom: text "Name: GENE1, GENE2, ...; Name2: ..." (at least 3 measured genes each).
prog_parse_custom <- function(text) {
  if(is.null(text) || !nzchar(trimws(text))) return(NULL)
  lines <- trimws(strsplit(text,"\n|;",perl=TRUE)[[1]]); lines <- lines[nzchar(lines)]
  out <- list(); for(l in lines) {if(!grepl(":",l,fixed=TRUE)) stop("Write each custom program as 'Name: GENE1, GENE2, GENE3'.")
    nm <- trimws(sub(":.*$","",l)); g <- trimws(strsplit(sub("^[^:]*:","",l),",",fixed=TRUE)[[1]]); g <- g[nzchar(g)]
    if(!nzchar(nm) || length(g)<3) stop("Each custom program needs a name and at least 3 genes."); out[[nm]] <- g}
  out
}

prog_score <- function(s,groups=prog_default_groups(),custom_text="") {
  need(s,"clustered"); custom <- prog_parse_custom(custom_text)
  bad <- setdiff(groups,lineage_kb$group); if(length(bad)) stop(paste0("Unknown program: ",bad[1],". Use list_lineage_gene_sets for the names."))
  sets <- prog_gene_sets(s,groups,custom); if(!length(sets)) stop("No program has at least 3 measured genes in this dataset.")
  a <- expr_assay(s); obj <- s$object; Seurat::DefaultAssay(obj) <- a
  old <- grep("^prog_",names(obj[[]]),value=TRUE); for(k in old) obj[[k]] <- NULL
  cols <- prog_col(names(sets)); names(sets) <- cols
  sc <- if(requireNamespace("UCell",quietly=TRUE)) {
    x <- UCell::ScoreSignatures_UCell(SeuratObject::LayerData(obj,assay=a,layer=if(a=="SCT") "data" else "counts"),features=sets,ncores=1)
    m <- as.matrix(x[colnames(obj),paste0(cols,"_UCell"),drop=FALSE]); colnames(m) <- cols; method <- "UCell"; m
  } else {
    q <- Seurat::AddModuleScore(obj,features=unname(sets),name="progtmp",assay=a,seed=seed)
    m <- as.matrix(q[[paste0("progtmp",seq_along(sets))]]); colnames(m) <- cols; method <- "Seurat module score"; m
  }
  obj <- Seurat::AddMetaData(obj,as.data.frame(m)); Seurat::DefaultAssay(obj) <- "RNA"
  lab <- setNames(c(intersect(groups,lineage_kb$group),names(custom))[match(cols,prog_col(c(intersect(groups,lineage_kb$group),names(custom))))],cols)
  # Cluster-level priority.
  cl <- as.character(obj$seurat_clusters); ks <- unique(cl); ks <- ks[order(suppressWarnings(as.numeric(ks)),ks)]
  mu <- t(vapply(ks,function(k) colMeans(m[cl==k,,drop=FALSE]),numeric(ncol(m)))); rownames(mu) <- ks
  z <- scale(mu); z[is.na(z)] <- 0
  pick <- function(i,rank) {o<-order(-z[i,]); if(z[i,o[rank]]<0.5) "No dominant program" else unname(lab[colnames(z)[o[rank]]])}
  tab <- data.frame(cluster=ks,identity=vapply(ks,function(k) cl_identity(s,k),""),cells=as.integer(table(cl)[ks]),
    prioritized_program=vapply(seq_along(ks),pick,"",rank=1),z_top=round(apply(z,1,max),2),
    second_program=vapply(seq_along(ks),pick,"",rank=2),z_second=round(apply(z,1,function(r) sort(r,decreasing=TRUE)[2]),2),stringsAsFactors=FALSE)
  # Cell-level priority.
  zc <- scale(m); zc[is.na(zc)] <- 0; top <- max.col(zc,ties.method="first")
  cellprog <- ifelse(zc[cbind(seq_len(nrow(zc)),top)]>=1,unname(lab[colnames(m)[top]]),"No dominant program")
  obj$functional_program <- tab$prioritized_program[match(cl,tab$cluster)]
  obj$functional_program_2nd <- tab$second_program[match(cl,tab$cluster)]
  obj$functional_program_cell <- cellprog
  s$object <- obj
  s$programs <- list(table=tab,cluster_means=round(mu,4),z=round(z,2),labels=lab,genes=lapply(sets,function(g) g),method=method,assay=a,
    time=format(Sys.time(),tz="UTC",usetz=TRUE))
  s <- prog_write_final(s)
  s
}

# Final cell type per cell: human-reviewed label, else the pending proposal, else the top-ranked identity; with the program.
prog_write_final <- function(s) {
  if(!at_least(s,"clustered")) return(s)
  cl <- as.character(s$object$seurat_clusters); ks <- unique(cl)
  info <- lapply(setNames(ks,ks),function(k) tryCatch(de_cluster_identity(s,k),error=function(e) list(cell_type="",status="")))
  ct <- vapply(info,function(x) {v<-x$cell_type %||% ""; if(!length(v)||is.na(v)||!nzchar(v)) "Unassigned" else v},"")
  st <- vapply(info,function(x) {v<-x$status %||% ""; if(!length(v)||is.na(v)||!nzchar(v)) "Not annotated" else v},"")
  s$object$final_cell_type <- unname(ct[cl]); s$object$final_cell_type_status <- unname(st[cl])
  if("functional_program" %in% names(s$object[[]])) s$object$final_identity_program <- ifelse(s$object$functional_program=="No dominant program",
    s$object$final_cell_type,paste0(s$object$final_cell_type," \u00b7 ",s$object$functional_program))
  level_tag_columns(s)
}

prog_summary <- function(s) {z<-s$programs; if(is.null(z)) return(NULL)
  list(method=paste0(z$method," on the ",expr_assay_label(z$assay)),clusters=z$table,
    note="Prioritized program = the program most raised in this cluster relative to the other clusters (z of cluster mean scores, >= 0.5).")}

prog_heatmap <- function(s) {
  z <- s$programs; if(is.null(z)) return(NULL)
  d <- as.data.frame(as.table(z$z),stringsAsFactors=FALSE); names(d) <- c("cluster","col","z"); d$program <- unname(z$labels[d$col])
  ids <- vapply(d$cluster,function(k) tryCatch(cl_identity(s,k),error=function(e) z$table$identity[match(k,z$table$cluster)]),""); d$row <- ifelse(ids=="not annotated",paste("Cluster",d$cluster),paste0(d$cluster," \u00b7 ",ids))
  lev <- unique(d$row[order(suppressWarnings(as.numeric(d$cluster)))]); d$row <- factor(d$row,levels=rev(lev))
  top <- z$table$prioritized_program[match(d$cluster,z$table$cluster)]; d$mark <- ifelse(d$program==top,"\u2605","")
  d$program <- factor(d$program,levels=unique(unname(z$labels)))
  ggplot2::ggplot(d,ggplot2::aes(x=program,y=row,fill=pmax(pmin(z,2.5),-2.5)))+ggplot2::geom_tile(colour="white")+
    ggplot2::geom_text(ggplot2::aes(label=mark),size=4)+
    ggplot2::scale_fill_gradient2(low="#3B6FB6",mid="#F7F7F7",high="#C0392B",midpoint=0,limits=c(-2.5,2.5),name="Program score\n(z across clusters)")+
    ggplot2::labs(x=NULL,y=NULL,caption="\u2605 prioritized program of the cluster")+ggplot2::theme_minimal(base_size=11)+
    ggplot2::theme(axis.text.x=ggplot2::element_text(angle=50,hjust=1),panel.grid=ggplot2::element_blank(),plot.margin=ggplot2::margin(8,8,8,60))
}

programs_ui_panel <- function() panel("Functional programs (written to the Seurat object)",
  tags$p("Scores every cell for each program, ranks programs per cluster, and adds columns to the object next to the final cell type:",
    tags$code("functional_program"),", ",tags$code("functional_program_2nd"),", ",tags$code("functional_program_cell"),", ",tags$code("final_cell_type"),", ",
    tags$code("final_identity_program"),", and one ",tags$code("prog_..."),"score column per program."),
  selectizeInput("prog_groups","Programs",choices=list(`T-cell states`=lineage_kb$group[lineage_kb$category=="T-cell states"],
    `Functional programs`=lineage_kb$group[lineage_kb$category=="Functional programs"],`Other gene sets`=lineage_kb$group[!lineage_kb$category %in% c("T-cell states","Functional programs")]),
    selected=prog_default_groups(),multiple=TRUE,options=list(plugins=list("remove_button"))),
  textAreaInput("prog_custom","Your own programs (optional, one per line: Name: GENE1, GENE2, GENE3)","",rows=2),
  action("prog_run","Score and prioritize programs"),uiOutput("prog_status"),fig_output("prog_heat",height=420),DTOutput("prog_table"),
  subtitle="Prioritized = most raised in the cluster relative to other clusters. Final cell type = your approved label, else the pending proposal, else the top-ranked identity; columns update when you approve identities.")

# ---- Macrophage (TAM) functional subtypes: Ma, Black & Qian, Trends Immunol 2022;43:546-563 (doi:10.1016/j.it.2022.04.008) ----
# Seven subsets from the paper's Table 1 (IFN-, Reg-, Inflam-, LA-, Angio-, RTM-, Prolif-TAMs), scored with UCell in
# macrophage-like cells only. Mouse sets = the paper's mouse genes plus its human genes in mouse case (its mouse lists are short).
tam_groups <- function() lineage_kb$group[lineage_kb$category=="TAM subtypes (Ma 2022)"]
tam_short <- function(g) sub(" \\(.*$","",g)
tam_core <- list(human=c("CD68","CD14","CSF1R","C1QA","C1QB","C1QC","MRC1","CD163","APOE","FCGR1A","MS4A7","MAFB"),
                 mouse=c("Cd68","Csf1r","C1qa","C1qb","C1qc","Adgre1","Mrc1","Cd163","Apoe","Fcgr1","Ms4a7","Mafb"))
tam_label_rx <- "macrophage|monocyte|myeloid|kupffer|microglia|histiocyte|\\bTAM|mono/mac"

tam_ucell <- function(s,cells,sets) {
  a <- expr_assay(s); x <- SeuratObject::LayerData(s$object,assay=a,layer=if(a=="SCT") "data" else "counts")[,cells,drop=FALSE]
  if(requireNamespace("UCell",quietly=TRUE)) {m <- as.matrix(UCell::ScoreSignatures_UCell(x,features=sets,ncores=1))[cells,paste0(names(sets),"_UCell"),drop=FALSE]; colnames(m) <- names(sets); m}
  else {q <- subset(s$object,cells=cells); Seurat::DefaultAssay(q) <- a; q <- Seurat::AddModuleScore(q,features=unname(sets),name="tamtmp",assay=a,seed=seed)
    m <- as.matrix(q[[paste0("tamtmp",seq_along(sets))]]); colnames(m) <- names(sets); m}
}

# Which clusters are macrophage-like: by identity label, else by the macrophage core score.
tam_auto_clusters <- function(s) {
  need(s,"clustered"); cl <- as.character(s$object$seurat_clusters); ks <- unique(cl)
  ids <- vapply(ks,function(k) cl_identity(s,k),""); hit <- ks[grepl(tam_label_rx,ids,ignore.case=TRUE)]
  cons <- tryCatch(annotation_consensus(s),error=function(e) NULL)
  if(!is.null(cons)) hit <- union(hit,cons$cluster[grepl(tam_label_rx,cons$consensus_lineage,ignore.case=TRUE)])
  if(length(hit)) return(list(clusters=sort(hit),reason="annotated as macrophage, monocyte or myeloid"))
  core <- gene_resolve(tam_core[[lineage_species(s)]],expr_genes(s)); if(length(core)<4) return(list(clusters=character(),reason="too few macrophage core genes measured"))
  sc <- tam_ucell(s,colnames(s$object),list(core=core))[,1]; mu <- tapply(sc,cl,mean); z <- (mu-mean(mu))/stats::sd(mu)
  hit <- names(mu)[z>=1.5 & mu>=0.15]
  list(clusters=sort(hit),reason=if(length(hit)) "high macrophage core score (CD68, CSF1R, C1Q, MRC1, ...)" else "no cluster with a high macrophage core score",core_score=round(mu,3))
}

tam_score <- function(s,clusters="auto") {
  need(s,"clustered"); cl <- as.character(s$object$seurat_clusters)
  pick <- if(identical(clusters,"auto")) tam_auto_clusters(s) else {k<-trimws(unlist(strsplit(paste(clusters,collapse=","),",",fixed=TRUE)))
    bad<-setdiff(k,unique(cl)); if(length(bad)) stop(paste0("No such cluster: ",bad[1],".")); list(clusters=k,reason="chosen by you")}
  if(!length(pick$clusters)) stop(paste0("No macrophage-like clusters found (",pick$reason,"). Choose the clusters yourself."))
  cells <- colnames(s$object)[cl %in% pick$clusters]; if(length(cells)<20) stop("The chosen clusters have fewer than 20 cells.")
  sp <- lineage_species(s); u <- expr_genes(s)
  sets <- lapply(setNames(tam_groups(),tam_groups()),function(g) gene_resolve(strsplit(lineage_kb[[sp]][lineage_kb$group==g],";",fixed=TRUE)[[1]],u))
  found <- lengths(sets); sets <- sets[found>=3]; if(!length(sets)) stop("Too few TAM signature genes are measured.")
  cols <- paste0("tam_",gsub("[^A-Za-z]","",sub("-TAMs.*$","",names(sets)))); lab <- setNames(tam_short(names(sets)),cols); names(sets) <- cols
  m <- tam_ucell(s,cells,sets)
  z <- scale(m); z[is.na(z)] <- 0; top <- max.col(z,ties.method="first")
  cellsub <- ifelse(z[cbind(seq_len(nrow(z)),top)]>=0.5,unname(lab[colnames(m)[top]]),"Mixed / unpolarized")
  obj <- s$object; for(k in grep("^tam_",names(obj[[]]),value=TRUE)) obj[[k]] <- NULL
  full <- matrix(NA_real_,ncol(obj),ncol(m),dimnames=list(colnames(obj),colnames(m))); full[cells,] <- m
  obj <- Seurat::AddMetaData(obj,as.data.frame(full))
  sub_all <- setNames(rep(NA_character_,ncol(obj)),colnames(obj)); sub_all[cells] <- cellsub; obj$tam_subtype_cell <- unname(sub_all)
  cc <- cl[match(cells,colnames(obj))]
  tab <- do.call(rbind,lapply(sort(unique(cc)),function(k) {i<-cc==k; t<-sort(table(cellsub[i]),decreasing=TRUE); t2<-t[names(t)!="Mixed / unpolarized"]
    dom <- if(length(t2) && t2[1]/sum(i)>=0.25) names(t2)[1] else "Mixed / unpolarized"
    data.frame(cluster=k,identity=cl_identity(s,k),cells=sum(i),dominant_subtype=dom,dominant_pct=round(100*(if(dom=="Mixed / unpolarized") t[[dom]] %||% 0 else t2[[1]])/sum(i),1),
      composition=paste0(names(t)," ",round(100*t/sum(i)),"%",collapse=", "),t(round(colMeans(m[i,,drop=FALSE]),3)),check.names=FALSE,stringsAsFactors=FALSE)}))
  names(tab)[match(colnames(m),names(tab))] <- paste0("mean_",lab[colnames(m)])
  dom_all <- setNames(rep(NA_character_,ncol(obj)),colnames(obj)); dom_all[cells] <- tab$dominant_subtype[match(cc,tab$cluster)]; obj$tam_subtype <- unname(dom_all)
  s$object <- obj
  s$tam <- list(clusters=pick$clusters,reason=pick$reason,table=tab,labels=lab,genes_used=lapply(sets,length),genes_listed=as.list(found),
    method=if(requireNamespace("UCell",quietly=TRUE)) "UCell" else "Seurat module score",assay=expr_assay(s),
    reference="Ma RY, Black A, Qian BZ. Macrophage diversity in cancer revisited in the era of single-cell omics. Trends Immunol 2022;43:546-563. doi:10.1016/j.it.2022.04.008",
    z_cluster=t(vapply(sort(unique(cc)),function(k) colMeans(z[cc==k,,drop=FALSE]),numeric(ncol(z)))),time=format(Sys.time(),tz="UTC",usetz=TRUE))
  s
}

tam_summary <- function(s) {z<-s$tam; if(is.null(z)) return(NULL)
  list(clusters=z$clusters,why=z$reason,method=paste0(z$method," on the ",expr_assay_label(z$assay)),
    table=z$table[,c("cluster","identity","cells","dominant_subtype","dominant_pct","composition")],reference=z$reference,
    note="Subtype per cell = the TAM signature most raised in that cell relative to the other macrophage-like cells (z >= 0.5), else Mixed / unpolarized.")}

tam_plot <- function(s) {
  z <- s$tam; if(is.null(z)) return(NULL); tb <- z$table
  d <- do.call(rbind,lapply(seq_len(nrow(tb)),function(i) {k<-tb$cluster[i]; v<-s$object$tam_subtype_cell[as.character(s$object$seurat_clusters)==k]
    t<-table(v); data.frame(cluster=paste0(k,if(tb$identity[i]!="not annotated") paste0(" \u00b7 ",tb$identity[i]) else ""),subtype=names(t),pct=as.numeric(100*t/sum(t)))}))
  lv <- c(unname(z$labels),"Mixed / unpolarized"); d$subtype <- factor(d$subtype,levels=lv)
  pal <- setNames(c(cmp_palette(length(z$labels)),"#CFCFCF"),lv)
  ggplot2::ggplot(d,ggplot2::aes(x=cluster,y=pct,fill=subtype))+ggplot2::geom_col(width=.75,colour="white",linewidth=.2)+
    ggplot2::scale_fill_manual(values=pal,drop=FALSE,name="TAM subtype\n(Ma et al. 2022)")+ggplot2::labs(x=NULL,y="% of the cluster's cells")+
    ggplot2::theme_classic(base_size=12)+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=30,hjust=1))
}

tam_ui_panel <- function() panel("Macrophage functional subtypes (Ma, Black & Qian 2022)",
  tags$p("For macrophage-like clusters: scores the seven TAM subsets of",tags$a(href="https://doi.org/10.1016/j.it.2022.04.008",target="_blank","Ma et al., Trends Immunol 2022"),
    "(IFN-, Reg-, Inflam-, LA-, Angio-, RTM- and Prolif-TAMs; signature genes from its Table 1) and writes",tags$code("tam_subtype"),"(cluster),",tags$code("tam_subtype_cell"),
    "and one",tags$code("tam_..."),"score per subset into the object; other cells stay empty."),
  div(class="inline-inputs",uiOutput("tam_clusters_ui"),action("tam_run","Score TAM subtypes")),
  uiOutput("tam_status"),fig_output("tam_plot",height=380),DTOutput("tam_table"),
  subtitle="Auto picks clusters annotated as macrophage / monocyte / myeloid, else clusters with a high macrophage core score. Compare subtype shares between conditions in Metadata or Condition comparison (column tam_subtype_cell).")
