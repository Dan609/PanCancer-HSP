# scripts/utils/hsp_paired_input.R
# Verified B10 STAR inputs; use from repository root.
suppressPackageStartupMessages({library(data.table);library(edgeR);library(dplyr);library(tidyr)})
hsp_projects <- function(default) {
 x <- trimws(strsplit(Sys.getenv('HSP_PROJECTS',paste(default,collapse=',')),',',fixed=TRUE)[[1]])
 stopifnot(length(x)>0,!anyDuplicated(x),all(grepl('^TCGA-[A-Z]+$',x))); x
}
hsp_envint <- function(key,default) { n<-as.integer(Sys.getenv(key,default));stopifnot(length(n)==1L,!is.na(n),n>=1L);n }
hsp_cpe <- function(samples) {
 x<-as.data.table(TCGAbiolinks::Tumor.purity)[,.(key=substr(Sample.ID,1,15),cpe=suppressWarnings(as.numeric(sub(',','.',CPE,fixed=TRUE))))]
 x<-unique(x[is.finite(cpe)&between(cpe,0,1)]);x<-x[!duplicated(key)&!duplicated(key,fromLast=TRUE)]
 x$cpe[match(substr(samples,1,15),x$key)]
}
hsp_residualize <- function(M,cpe) {
 stopifnot(ncol(M)==length(cpe),all(is.finite(cpe)),sd(cpe)>0)
 # Fit separately by tissue; subtract slope only, preserving each tissue's sample mean.
 x<-rank(cpe);x<-x-mean(x); M - tcrossprod(drop(M%*%x)/sum(x^2),x)
}

hsp_load_paired <- function(project, cfg, min_pairs = cfg$min_pairs) {
  z<-fread('results/tables/HSP_Paired_TCGA/tcga_file_sample_manifest.tsv'); p<-project
  z<-z[project==p & pair_selected==1L & status=='ok'][order(case_id)]
  t<-z[sample_type=='Primary Tumor']; a<-z[sample_type=='Solid Tissue Normal']; stopifnot(nrow(t)+nrow(a)==nrow(z),identical(t$case_id,a$case_id),!anyDuplicated(t$case_id),!anyDuplicated(z$sample_id))
  if(nrow(t)<min_pairs)return(NULL)
  pairs<-data.frame(patient=t$case_id,tumor=t$sample_id,adjacent=a$sample_id)
  z<-rbind(t,a); root<-Sys.getenv('HSP_STAR_ROOT',file.path(dirname(normalizePath('.')),'PanCancerRPK'))
  z[startsWith(file_path,'06_Data/'),file_path:=file.path(root,file_path)]
  stopifnot(all(file.exists(z$file_path)),identical(unname(tools::md5sum(z$file_path)),z$md5))
  read<-function(f){stopifnot(identical(readLines(f,n=1),'# gene-model: GENCODE v36'));fread(f,skip=1,select=c('gene_id','gene_type','unstranded'))[startsWith(gene_id,'ENSG')]}
  r<-read(z$file_path[1]); m<-vapply(z$file_path,function(f){v<-read(f);stopifnot(identical(v$gene_id,r$gene_id),!anyNA(v$unstranded));v$unstranded},integer(nrow(r)))
  stopifnot(!anyDuplicated(r$gene_id)); dimnames(m)<-list(r$gene_id,z$sample_id)
  list(project=project,pairs=pairs,counts=m,ann=data.frame(gencode_id=r$gene_id,gene_type=r$gene_type))
}

# Центрированный нормированный ранг u = (r - 1)/(m - 1) - 0.5 внутри образца по общей вселенной белок-кодирующих генов
hsp_rank_matrix <- function(x, prior_count = 2) {
  y <- DGEList(counts = x$counts)
  grp <- factor(rep(c('tumor', 'adjacent'), each=nrow(x$pairs)))
  k<-filterByExpr(y,group=grp); y<-normLibSizes(y[k,,keep.lib.sizes=FALSE])
  coding<-x$ann$gencode_id[k & x$ann$gene_type=='protein_coding']
  lcpm <- cpm(y, log=TRUE, prior.count=prior_count)[coding,,drop=FALSE]
  m <- length(coding)
  u <- apply(cpm(y,log=FALSE)[coding,,drop=FALSE], 2, function(v) (rank(v, ties.method = 'average') - 1) / (m - 1) - 0.5)
  ids<-sub('\\.[0-9]+$','',coding);stopifnot(!anyDuplicated(ids));rownames(u)<-rownames(lcpm)<-ids
  panel<-fread('data/panels/panel_HSP.tsv'); fam<-split(panel[family!='HSF',ensembl_id],panel[family!='HSF',family])
  s<-fread('results/tables/HSP_Paired_TCGA/tcga_score_samples.tsv'); id<-x$project; s<-s[project==id]; check<-rowMeans(vapply(fam,function(g)colMeans(u[intersect(g,rownames(u)),,drop=FALSE]),numeric(ncol(u))))
  stopifnot(max(abs(check-s$HSP_family_balanced[match(colnames(u),s$sample_id)]))<1e-10)
  dimnames(u) <- dimnames(lcpm)
  list(u = u, lcpm = lcpm, m = m)
}