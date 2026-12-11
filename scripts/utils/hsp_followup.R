suppressPackageStartupMessages({library(data.table); library(ggplot2)})
setDTthreads(2)
stopifnot(file.exists('data/panels/panel_HSP.tsv'))
res <- Sys.getenv('HSP_FOLLOWUP_OUT','results/hsp_followup')
tab <- function(s) fread(file.path('results/tables',s),na.strings=c('','NA','[Not Available]','[Not Applicable]','[Discrepancy]'))
paired_input <- function(s) tab(file.path('HSP_Paired_TCGA',paste0(s,'.tsv')))
toil_input <- function(s) rbindlist(lapply(c('HSP_GTEx_THCA_LIHC','HSP_GTEx_Extension'),function(d)tab(file.path(d,paste0(s,'.tsv')))))
score <- 'HSP_family_balanced'
scores <- c(score,'HSF1_curated','ER_UPR_Hallmark')
write_tab <- function(x,id){dir.create(file.path(res,'tables'),recursive=TRUE,showWarnings=FALSE); fwrite(x,file.path(res,'tables',paste0(id,'.tsv')),sep='\t',na='NA')}
read_tab <- function(id) fread(file.path(res,'tables',paste0(id,'.tsv')))
fig_path <- function(id){dir.create(file.path(res,'figures'),recursive=TRUE,showWarnings=FALSE); file.path(res,'figures',id)}
fig <- function(id,p,w=9,h=6){ggsave(fig_path(paste0(id,'.pdf')),p,width=w,height=h,device=grDevices::cairo_pdf); ggsave(fig_path(paste0(id,'.png')),p,width=w,height=h,dpi=300,bg='white')}
log_session <- function(id){d<-file.path(res,'logs'); dir.create(d,recursive=TRUE,showWarnings=FALSE); writeLines(capture.output(sessionInfo()),file.path(d,paste0(id,'.txt')))}
fdr <- function(p) p.adjust(p,'BH')
zero <- geom_vline(xintercept=0,linetype=2,colour='grey55')
theme_set(theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),legend.position='bottom'))
get_cpe <- function(){
 if(!requireNamespace('TCGAbiolinks',quietly=TRUE)) stop('TCGAbiolinks required for CPE')
 x <- as.data.table(TCGAbiolinks::Tumor.purity)[,.(key=substr(Sample.ID,1L,15L),CPE=suppressWarnings(as.numeric(sub(',','.',CPE,fixed=TRUE))))]
 x <- unique(x[is.finite(CPE)]); stopifnot(all(between(x$CPE,0,1))); x[!duplicated(key)&!duplicated(key,fromLast=TRUE)]
}
tissue_projects <- c('GBM_Cortex','LGG_Cortex','COAD_Transverse','KIRC','KIRP','LIHC','LUAD','LUSC','PAAD','PRAD','STAD','THCA')
critical <- function() fread('data/panels/panel_HSP_critical.tsv')$symbol
heat <- function(nm) scale_fill_gradient2(low='#2166AC',mid='white',high='#B2182B',na.value='grey75',name=nm)
meta <- function(x,v,min_k=5L){
 hit<-is.finite(x)&is.finite(v)&v>0
 if(sum(hit)<min_k)return(NULL)
 m<-tryCatch(metafor::rma.uni(yi=x[hit],vi=v[hit],method='REML',test='knha'),error=function(e)NULL)
 if(is.null(m))return(NULL)
 data.table(k=m$k,estimate=as.numeric(m$b),lo=m$ci.lb,hi=m$ci.ub,P=m$pval,I2=m$I2,tau2=m$tau2,Q_P=m$QEp)
}
