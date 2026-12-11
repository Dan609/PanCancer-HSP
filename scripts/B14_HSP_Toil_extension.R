#!/usr/bin/env Rscript
# Rscript --vanilla B14_HSP_Toil_extension.R SPLIT_INPUT TMP_WORK FINAL_OUT
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); stopifnot(length(a)==3L); dir.create(a[2],recursive=TRUE,showWarnings=FALSE); dir.create(a[3],recursive=TRUE,showWarnings=FALSE)
inputs <- list.dirs(a[1],recursive=FALSE,full.names=TRUE); stopifnot(length(inputs)>0)
rr <- file.path(a[2],basename(inputs)); runner <- '01_Scripts/TrackB_Panels/B12_HSP_Toil_GTEx.R'
for(i in seq_along(inputs)) {
  expected <- file.path(rr[i],c('toil_hsp_gene_contrasts.tsv','toil_hsp_score_contrasts.tsv','toil_hsp_scores_by_sample.tsv','toil_hsp_qc.tsv','toil_hsp_provenance.txt'))
  if(!all(file.exists(expected))) {
    stopifnot(!any(file.exists(expected)))
    code <- system2(file.path(R.home('bin'),'Rscript'),c('--vanilla',shQuote(runner),shQuote(inputs[i]),shQuote(rr[i])))
    stopifnot(code==0L)
  }
}
nms <- c('toil_hsp_gene_contrasts.tsv','toil_hsp_score_contrasts.tsv','toil_hsp_scores_by_sample.tsv','toil_hsp_qc.tsv')
stopifnot(!any(file.exists(file.path(a[3],nms))))
for(n in nms) {
  z <- rbindlist(lapply(file.path(rr,n),fread))
  if('FDR_external' %chin% names(z)) {
    z[contrast %chin% c('adjacent_vs_GTEx','tumor_vs_GTEx'),FDR_external:=p.adjust(PValue,'BH')]
  }
  fwrite(z,file.path(a[3],n),sep='\t',na='NA')
}
writeLines(unlist(lapply(file.path(rr,'toil_hsp_provenance.txt'),readLines)),file.path(a[3],'toil_hsp_provenance.txt'))
