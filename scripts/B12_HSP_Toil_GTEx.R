#!/usr/bin/env Rscript
# Run from repo root: Rscript --vanilla B12_HSP_Toil_GTEx.R INPUT_DIR OUTPUT_DIR
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
a <- commandArgs(TRUE); stopifnot(length(a)==2)
fi <- function(s) file.path(a[1],s)
fo <- function(s) file.path(a[2],s)
dir.create(a[2],recursive=TRUE,showWarnings=FALSE)
outs <- c('toil_hsp_gene_contrasts.tsv','toil_hsp_score_contrasts.tsv','toil_hsp_scores_by_sample.tsv','toil_hsp_qc.tsv','toil_hsp_provenance.txt')
stopifnot(!any(file.exists(fo(outs))))
panel_path <- 'data/panels/panel_HSP.tsv'
p <- fread(panel_path)
f <- fread(fi('toil_features.tsv'))
m <- fread(fi('toil_sample_manifest.tsv'))[unique_donor_group==1L]
x <- fread(fi('toil_expression.tsv.gz'),check.names=FALSE)
stopifnot(identical(x$probe_id,f$probe_id),setequal(names(x)[-1],m$sample_id),!anyDuplicated(f$ensembl_id),!anyDuplicated(m[,.(project,group,donor_id)]))
mat <- as.matrix(x[,-1L]); rm(x); stopifnot(all(is.finite(mat)),min(mat)>=-9.967)
rownames(mat) <- f$ensembl_id
contr <- list(adjacent_vs_GTEx=c('TCGA_adjacent','GTEx'),tumor_vs_GTEx=c('TCGA_tumor','GTEx'),tumor_matched_subset_vs_GTEx=c('TCGA_tumor','GTEx'),tumor_vs_adjacent_paired_Toil=c('TCGA_tumor','TCGA_adjacent'))
welch <- function(x,y) {
  d <- rowMeans(x)-rowMeans(y)
  vx <- matrixStats::rowVars(x)/ncol(x); vy <- matrixStats::rowVars(y)/ncol(y)
  s <- sqrt(vx+vy); df <- (vx+vy)^2/(vx^2/(ncol(x)-1)+vy^2/(ncol(y)-1))
  z <- qt(.975,df)*s; flag <- s>0 & is.finite(df)
  data.table(effect=ifelse(flag,d,NA_real_),CI95_low=d-z,CI95_high=d+z,PValue=ifelse(flag,2*pt(-abs(d/s),df),NA_real_))
}
paired <- function(x,y) {
  z <- x-y; d <- rowMeans(z); s <- sqrt(matrixStats::rowVars(z)/ncol(z)); b <- qt(.975,ncol(z)-1)*s
  data.table(effect=ifelse(s>0,d,NA_real_),CI95_low=d-b,CI95_high=d+b,PValue=ifelse(s>0,2*pt(-abs(d/s),ncol(z)-1),NA_real_))
}
run <- function(proj) {
  mm <- m[project==proj]
  ids <- split(mm$sample_id,mm$group)
  cutoff <- log2(1.001)
  # Share the rank universe across prespecified alternative regions of the same organ.
  stem <- sub('_.*$','',proj)
  siblings <- unique(m$project[sub('_.*$','',m$project)==stem])
  universe_groups <- split(m[project %chin% siblings,sample_id],m[project %chin% siblings,interaction(project,group,drop=TRUE)])
  keep <- Reduce('|',lapply(universe_groups,function(i) rowMeans(mat[,i,drop=FALSE]>=cutoff)>=.2))
  coding <- keep & f$gencode36_protein_coding==1L
  stopifnot(sum(coding)>10000)
  ranks <- apply(mat[coding,mm$sample_id,drop=FALSE],2,function(z) (rank(z,ties.method='average')-1)/(length(z)-1)-.5)
  ff <- lapply(split(p[family!='HSF',ensembl_id],p[family!='HSF',family]),intersect,rownames(ranks))
  hs <- intersect(p[hsf1_target=='reactome_curated',ensembl_id],rownames(ranks)); up <- f[coding & hallmark_upr==1L,ensembl_id]
  stopifnot(length(hs)>=8,length(up)>=80,all(lengths(ff)>0))
  scores <- rbind(HSP_family_balanced=Reduce('+',lapply(ff,function(i) colMeans(ranks[i,,drop=FALSE])))/length(ff),HSF1_curated=colMeans(ranks[hs,,drop=FALSE]),ER_UPR_Hallmark=colMeans(ranks[up,,drop=FALSE]))
  stopifnot(identical(colnames(scores),mm$sample_id))
  idx <- match(p$ensembl_id,rownames(mat)); stopifnot(!anyNA(idx))
  zz <- mat[idx[keep[idx]],,drop=FALSE]
  go <- function(k) {
    g <- contr[[k]]
    x1 <- if(k %in% names(contr)[3:4]) mm[group==g[1] & paired_bridge==1L][order(donor_id),sample_id] else ids[[g[1]]]
    x2 <- if(k==names(contr)[4]) mm[group==g[2] & paired_bridge==1L][order(donor_id),sample_id] else ids[[g[2]]]
    fn <- if(k==names(contr)[4]) paired else welch
    if(k==names(contr)[4]) stopifnot(identical(substr(x1,1,12),substr(x2,1,12)))
    d <- cbind(data.table(ensembl_id=rownames(zz)),fn(zz[,x1,drop=FALSE],zz[,x2,drop=FALSE]))
    d <- merge(p[,.(ensembl_id,symbol,family)],d,by='ensembl_id',all.x=TRUE,sort=FALSE)
    d[, tested:=!is.na(PValue)]
    v <- cbind(data.table(score=rownames(scores),mean_group1=rowMeans(scores[,x1,drop=FALSE]),mean_group2=rowMeans(scores[,x2,drop=FALSE])),fn(scores[,x1,drop=FALSE],scores[,x2,drop=FALSE]))
    for(z in list(d,v)) z[, `:=`(project=proj,contrast=k,n_group1=length(x1),n_group2=length(x2),FDR_within=p.adjust(PValue,'BH'))]
    list(d=d,v=v)
  }
  eligible <- names(contr)[c(length(ids$TCGA_adjacent)>=5, length(ids$TCGA_tumor)>=5, sum(mm$paired_bridge)>=10, sum(mm$paired_bridge)>=10)]
  stopifnot(length(ids$GTEx)>=5, length(eligible)>0)
  ll <- lapply(eligible,go)
  sl <- cbind(mm,as.data.table(t(scores)))
  qc <- data.table(project=proj, n_GTEx=length(ids$GTEx),n_adjacent=length(ids$TCGA_adjacent),n_tumor=length(ids$TCGA_tumor),n_pairs=sum(mm$paired_bridge)/2,n_rank_universe=sum(coding),n_HSP_testable=sum(keep[idx]),n_HSP_score=sum(lengths(ff)),n_HSF1=length(hs),n_UPR=length(up),family_coverage=paste(names(ff),lengths(ff),sep=':',collapse=';'))
  list(d=rbindlist(lapply(ll,`[[`,'d')),v=rbindlist(lapply(ll,`[[`,'v')),s=sl,q=qc)
}
res <- lapply(unique(m$project),run)
parts <- lapply(c('d','v','s','q'),function(k) rbindlist(lapply(res,`[[`,k)))
for(j in 1:2){z <- parts[[j]]; z[contrast %chin% names(contr)[1:2], FDR_external:=p.adjust(PValue,'BH')]}
# Exact bridge identity on the same paired subset using the same fixed score universe.
v <- parts[[2]]; w <- dcast(v,project+score~contrast,value.var='effect')
if(all(names(contr) %chin% names(w))) {
  bb <- m[group=='TCGA_adjacent',.(all_adjacent_matched=all(paired_bridge==1L)),project]
  ww <- w[project %chin% bb[all_adjacent_matched==TRUE,project]]
  er <- abs(ww$tumor_matched_subset_vs_GTEx-ww$adjacent_vs_GTEx-ww$tumor_vs_adjacent_paired_Toil)
  stopifnot(all(er[is.finite(er)]<1e-12))
}
for(j in 1:4) fwrite(parts[[j]],fo(outs[j]),sep='\t',na='NA')
inputs <- c(fi(c('toil_expression.tsv.gz','toil_features.tsv','toil_sample_manifest.tsv','toil_extraction_provenance.txt')),panel_path)
writeLines(c('Toil (2016-09-03), log2(TPM+0.001); no merge with GDC counts and no source correction.',
             'One sample per donor within group; ambiguous GTEx donor/tissue units excluded. Cross-source tests: Welch, no covariate adjustment; Toil matched bridge: paired t.',
             'Fixed within-project universe: unique Toil Ensembl features, GENCODE v36 protein-coding, TPM >=1 in >=20% of one or more groups; same for all contrasts.',
             'FDR_external: BH across all available external contrasts in this run; separate families for panel genes and scores. Secondary contrasts not in FDR_external.',
             'Differences on transformed TPM are not count-model log2 fold changes, especially near the pseudocount.',
             paste(tools::md5sum(inputs),basename(inputs)),capture.output(sessionInfo())),fo(outs[5]))
print(parts[[4]])
