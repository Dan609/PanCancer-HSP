#!/usr/bin/env Rscript
# Score sensitivity: sex standardization to pooled sex distribution, stratified Welch variance.
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); stopifnot(length(a)==1L)
m <- fread(file.path(a[1],'toil_hsp_scores_by_sample.tsv')); scores <- c('HSP_family_balanced','HSF1_curated','ER_UPR_Hallmark')
stopifnot(all(m$sex %chin% c('Female','Male')))
con <- c(adjacent_vs_GTEx='TCGA_adjacent',tumor_vs_GTEx='TCGA_tumor')
z <- rbindlist(lapply(c('THCA','LIHC'),function(p) rbindlist(lapply(names(con),function(k) {
  x <- m[project==p & group %chin% c(con[[k]],'GTEx')]; w <- prop.table(table(x$sex)); n <- table(x$group,x$sex); stopifnot(min(n)>=5L)
  rbindlist(lapply(scores,function(s) {
    r <- x[,.(mu=mean(get(s)), v=var(get(s)), n=.N),.(group,sex)]
    r[, `:=`(w=as.numeric(w[sex]), dir=ifelse(group=='GTEx',-1,1))]
    r[, vpart:=w^2*v/n]; se <- sqrt(sum(r$vpart)); df <- sum(r$vpart)^2/sum(r$vpart^2/(r$n-1)); d <- sum(r$dir*r$w*r$mu)
    data.table(project=p,contrast=k,score=s,effect_sex_standardized=d,CI95_low=d-qt(.975,df)*se,CI95_high=d+qt(.975,df)*se,PValue=2*pt(-abs(d/se),df),pooled_fraction_female=as.numeric(w['Female']))
  }))
}))))
z[,FDR_external:=p.adjust(PValue,'BH')]
f <- file.path(a[1],'toil_score_sex_sensitivity.tsv'); stopifnot(!file.exists(f)); fwrite(z,f,sep='\t'); print(z[,.(project,contrast,score,effect=round(effect_sex_standardized,4),q=signif(FDR_external,3))])
