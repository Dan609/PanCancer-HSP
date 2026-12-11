#!/usr/bin/env Rscript
# Rscript --vanilla B11_HSP_score_sensitivity.R RESULT_DIR
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); stopifnot(length(a)==1L)
io <- function(f) file.path(a[1],f)
s <- fread(io('tcga_score_samples.tsv'))
t <- fread(io('tcga_score_paired_tests.tsv'))
q <- fread(io('tcga_run_qc.tsv'))
d <- fread(io('tcga_de_HSP.tsv'))
p <- fread(io('tcga_paired_cohort_inventory.tsv'))
stopifnot(nrow(t)==3*nrow(q),nrow(d)==108*nrow(q),nrow(s)==2*sum(q$n_pairs),sum(q[tier=='primary',n_pairs])==sum(p[unambiguous_pairs>=10,unambiguous_pairs]), !anyDuplicated(s[,.(project,case_id,condition)]))
z <- rbindlist(lapply(seq_len(nrow(t)), function(i){
  pp <- t$project[i]; ss <- t$score[i]
  w <- dcast(s[project==pp],case_id~condition,value.var=ss)
  dx <- w$tumor-w$normal
  stopifnot(length(dx)==t$n_pairs[i],isTRUE(all.equal(mean(dx),t$mean_paired_delta[i])))
  loo <- (sum(dx)-dx)/(length(dx)-1L)
  wt <- wilcox.test(dx, exact=FALSE, correct=TRUE)
  data.table(project=pp,score=ss,tier=t$tier[i],n_pairs=length(dx),mean_delta=mean(dx),median_delta=median(dx),
             LOO_min_mean=min(loo),LOO_max_mean=max(loo),LOO_sign_stable=all(sign(loo)==sign(mean(dx))),
             wilcoxon_P=wt$p.value,paired_t_q=t$FDR_score_primary_pan[i])
}))
z[tier=='primary', wilcoxon_q_primary_pan := p.adjust(wilcoxon_P,'BH')]
f <- io('tcga_score_sensitivity.tsv'); stopifnot(!file.exists(f)); fwrite(z,f,sep='\t',na='NA')
print(z[tier=='primary',.(sign_stable=sum(LOO_sign_stable),t_significant=sum(paired_t_q<.05),wilcoxon_significant=sum(wilcoxon_q_primary_pan<.05),t_significant_retained=sum(paired_t_q<.05 & wilcoxon_q_primary_pan<.05)),score])
