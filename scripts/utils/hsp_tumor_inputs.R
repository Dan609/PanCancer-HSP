# Toil TCGA primary specimens: one reference per disease, never pool GTEx as survival subjects.
tumor_scores <- function(){
 x<-toil_input('toil_hsp_scores_by_sample')[project %chin% tissue_projects & group=='TCGA_tumor' & unique_donor_group==1]
 x[,cancer:=sub('_.*$','',project)]; stopifnot(!anyDuplicated(x,by=c('cancer','donor_id'))); x
}
read_tumor_matrix <- function(folder,proj,genes=NULL){
 f<-fread(file.path(folder,'toil_features.tsv')); m<-fread(file.path(folder,'toil_sample_manifest.tsv'))[project==proj & unique_donor_group==1 & group=='TCGA_tumor']
 stopifnot(nrow(m)>0,!anyDuplicated(m$donor_id)); h<-c('probe_id',m$sample_id)
 x<-fread(file.path(folder,'toil_expression.tsv.gz'),select=h); stopifnot(identical(x$probe_id,f$probe_id)); if(!is.null(genes)){i<-which(f$toil_symbol %chin% genes & f$gencode36_protein_coding==1); f<-f[i]; x<-x[i]}
 z<-as.matrix(x[,-1L]); rownames(z)<-f$ensembl_id; list(z=z,f=f,m=m)
}
block_dir <- function(project){
 if(project %chin% c('THCA','LIHC'))return('data/external/HSP_Toil_THCA_LIHC')
 path<-file.path(Sys.getenv('HSP_TOIL_SPLIT',file.path(res,'cache','toil_split')),sub('_.*$','',project)); if(!dir.exists(path))stop('Missing Toil split: ',path,'; run A08 (see README)'); path
}
