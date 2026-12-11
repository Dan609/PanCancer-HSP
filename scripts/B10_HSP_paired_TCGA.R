#!/usr/bin/env Rscript
# Run at repo root: Rscript --vanilla scripts/B10_HSP_paired_TCGA.R INVENTORY_DIR UPR_GMT OUTPUT_DIR [PROJECT ...]
suppressPackageStartupMessages({library(data.table); library(edgeR)})
setDTthreads(2)
args <- commandArgs(TRUE)
stopifnot(length(args)>=3)
manifest <- fread(file.path(args[1], 'tcga_file_sample_manifest.tsv'))
inv <- fread(file.path(args[1], 'tcga_paired_cohort_inventory.tsv'))
upg <- strsplit(readLines(args[2],warn=FALSE), '\t', fixed=TRUE)[[1L]]
stopifnot(upg[1]=='HALLMARK_UNFOLDED_PROTEIN_RESPONSE', length(upg)>80, !anyDuplicated(upg[-(1:2)]))
panel_path <- 'data/panels/panel_HSP.tsv'
panel <- fread(panel_path)
star_root <- Sys.getenv('HSP_STAR_ROOT',unset=file.path(dirname(normalizePath('.')),'PanCancerRPK'))
proj <- inv[unambiguous_pairs>=5,project]
if(length(args)>3) { stopifnot(all(args[-(1:3)] %chin% proj)); proj <- args[-(1:3)] }
out <- args[3]; dir.create(out, recursive=TRUE, showWarnings=FALSE)
outputs <- file.path(out,c('tcga_de_HSP.tsv','tcga_score_samples.tsv','tcga_score_paired_tests.tsv','tcga_run_qc.tsv','tcga_model_provenance.txt'))
stopifnot(!any(file.exists(outputs)))
strip <- function(x) sub('\\.[0-9]+$','',x)
norm_rank <- function(x) (rank(x, ties.method='average')-1)/(length(x)-1)-.5
fit_cohort <- function(p) {
  m <- manifest[project==p & pair_selected==1L & status=='ok'][order(case_id, sample_type)]
  m[startsWith(file_path,'06_Data/'),file_path:=file.path(star_root,file_path)]
  if(any(!file.exists(m$file_path))) stop('Missing STAR files; set HSP_STAR_ROOT to the directory containing 06_Data. Example: ',m$file_path[!file.exists(m$file_path)][1L])
  m[, condition := factor(ifelse(sample_type=='Primary Tumor','tumor','normal'), levels=c('normal','tumor'))]
  stopifnot(all(table(m$case_id, m$condition)==1L), !anyDuplicated(m$file_id), identical(unname(tools::md5sum(m$file_path)),m$md5))
  np <- uniqueN(m$case_id); tier <- if(np>=10L) 'primary' else 'exploratory'
  read_counts <- function(path) {
    stopifnot(identical(readLines(path,n=1L,warn=FALSE),'# gene-model: GENCODE v36'))
    z <- fread(path,skip=1,select=c('gene_id','gene_name','gene_type','unstranded'),showProgress=FALSE)[startsWith(gene_id,'ENSG')]
    stopifnot(nrow(z)>50000L,!anyDuplicated(z$gene_id),is.integer(z$unstranded),!anyNA(z$unstranded),all(z$unstranded>=0L))
    z
  }
  ref <- read_counts(m$file_path[1L]); counts <- matrix(0L,nrow=nrow(ref),ncol=nrow(m),dimnames=list(ref$gene_id,m$sample_id))
  counts[,1L] <- ref$unstranded
  for(i in seq.int(2L,nrow(m))) {
    z <- read_counts(m$file_path[i]); stopifnot(identical(z$gene_id,ref$gene_id))
    counts[,i] <- z$unstranded
  }
  y <- DGEList(counts); lib <- y$samples$lib.size
  keep <- filterByExpr(y,group=m$condition)
  stopifnot(sum(keep)>5000L,min(lib)>0)
  y <- normLibSizes(y[keep,,keep.lib.sizes=FALSE], method='TMM')
  design <- model.matrix(~factor(case_id)+condition, data=m)
  stopifnot(qr(design)$rank==ncol(design),nrow(design)-ncol(design)==np-1L)
  v <- limma::voom(y, design, plot=FALSE)
  fit <- limma::eBayes(limma::lmFit(v,design), robust=TRUE)
  j <- match('conditiontumor',colnames(design))
  se <- as.vector(fit$stdev.unscaled[,j]*sqrt(fit$s2.post))
  logfc <- fit$coefficients[,j]; q <- qt(.975,df=fit$df.total)
  all_de <- data.table(gencode_id=rownames(fit),logFC=logfc,CI95_low=logfc-q*se,CI95_high=logfc+q*se,
                       AveExpr=fit$Amean,t=fit$t[,j],PValue=fit$p.value[,j])
  all_de[, `:=`(ensembl_id=strip(gencode_id), FDR_transcriptome=p.adjust(PValue,'BH'))]
  stopifnot(!anyDuplicated(all_de$ensembl_id), all(is.finite(all_de$PValue)))
  de <- merge(panel[,.(symbol,ensembl_id,family)],all_de,by='ensembl_id',all.x=TRUE,sort=FALSE)
  de[, `:=`(project=p,tier=tier,n_pairs=np,tested=!is.na(PValue),FDR_HSP_within=p.adjust(PValue,'BH'))]
  # Per-cohort fixed score universe: all protein-coding features passing filterByExpr.
  coding <- ref[match(rownames(y),gene_id), .(gene_id,gene_name,gene_type)][gene_type=='protein_coding']
  stopifnot(nrow(coding)>5000L)
  rr <- apply(cpm(y,log=FALSE)[coding$gene_id,,drop=FALSE],2L,norm_rank)
  map_id <- strip(coding$gene_id)
  names_u <- coding[!duplicated(gene_name) & !duplicated(gene_name,fromLast=TRUE)]
  upr <- names_u$gene_id[match(upg[-(1:2)],names_u$gene_name)]
  ix <- function(ids) na.omit(match(ids,map_id))
  families <- split(panel[family!='HSF',ensembl_id],panel[family!='HSF',family])
  hf <- lapply(families,ix)
  hs <- ix(panel[hsf1_target=='reactome_curated',ensembl_id]); ui <- na.omit(match(upr,rownames(rr)))
  stopifnot(all(lengths(hf)>=ceiling(.5*lengths(families))),length(hs)>=8L,length(ui)>=ceiling(.7*(length(upg)-2L)))
  ff <- vapply(hf,function(j) colMeans(rr[j,,drop=FALSE]), numeric(nrow(m)))
  sc <- m[,.(project,case_id,sample_id,condition)]
  sc[, `:=`(HSP_family_balanced=rowMeans(ff), HSF1_curated=colMeans(rr[hs,,drop=FALSE]), ER_UPR_Hallmark=colMeans(rr[ui,,drop=FALSE]))]
  tests <- rbindlist(lapply(names(sc)[5:7],function(s) {
    w <- dcast(sc,case_id~condition,value.var=s)
    d <- w$tumor-w$normal
    t <- t.test(d)
    data.table(project=p,tier=tier,n_pairs=np,score=s,mean_paired_delta=mean(d),median_paired_delta=median(d),CI95_low=t$conf.int[1],CI95_high=t$conf.int[2],PValue=t$p.value)
  }))
  qc <- data.table(project=p,tier=tier,n_pairs=np,n_files=nrow(m),n_features=nrow(ref),n_tested=sum(keep),n_HSP_tested=sum(de$tested),
                   n_score_universe=nrow(rr),n_HSP_score=sum(lengths(hf)),n_HSF1_score=length(hs),n_UPR_score=length(ui),
                   HSP_score_family_coverage=paste(names(hf),lengths(hf),sep=':',collapse=';'),
                   min_raw_library=min(lib),median_raw_library=median(lib),max_raw_library=max(lib),min_TMM=min(y$samples$norm.factors),max_TMM=max(y$samples$norm.factors))
  message(p, ' | ', tier, ' | pairs=',np,' | genes=',sum(keep),' | HSP=',sum(de$tested),' | UPR=',length(ui))
  list(de=de,sc=sc,tests=tests,qc=qc)
}
x <- lapply(proj,fit_cohort)
comb <- function(key) rbindlist(lapply(x, `[[`, key))
de <- comb('de'); st <- comb('tests')
de[tier=='primary', FDR_HSP_primary_pan := p.adjust(PValue,'BH')]
st[tier=='primary', FDR_score_primary_pan := p.adjust(PValue,'BH')]
fwrite(de,outputs[1],sep='\t',na='NA'); fwrite(comb('sc'),outputs[2],sep='\t',na='NA'); fwrite(st,outputs[3],sep='\t',na='NA'); fwrite(comb('qc'),outputs[4],sep='\t',na='NA')
inputs <- c(file.path(args[1],c('tcga_file_sample_manifest.tsv','tcga_paired_cohort_inventory.tsv')),args[2],panel_path)
writeLines(c(paste('Projects:',paste(proj,collapse=' ')), 'Primary reporting threshold >=10 pairs; exploratory 5-9; neither guarantees power.',
             'Raw unstranded counts; patient fixed effects; limma-voom with robust empirical Bayes; edgeR TMM; whole-transcriptome mean-variance estimation.',
             'Scores: centered normalized within-sample gene ranks, fixed filtered protein-coding universe within project; compare paired differences within projects only.',
             'HSP score: mean across 8 equally weighted chaperome families; HSF1 score: Reactome curated; ER/UPR: full Hallmark set intersect score universe.',
             'FDR_HSP_primary_pan adjusts all tested gene x project combinations in primary tier; FDR_score_primary_pan adjusts all primary score x project tests.',
             paste(unname(tools::md5sum(inputs)),basename(inputs)),capture.output(sessionInfo())),outputs[5])
