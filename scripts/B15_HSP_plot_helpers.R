# Shared helpers for B16/B17. No statistical models or BH corrections are refit.
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
argv <- commandArgs(trailingOnly=TRUE)
if (length(argv)>2L) stop('Usage: Rscript SCRIPT [PROJECT_ROOT [FIGURE_OUT_DIR]]')
root <- normalizePath(if (length(argv)) argv[1] else '.', mustWork=TRUE)
results <- file.path(root,'results','tables')
out <- if (length(argv)==2L) argv[2] else file.path(root,'results','figures','HSP')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
load_tab <- function(folder,name) fread(file.path(results,folder,paste0(name,'.tsv')),na.strings=c('NA',''))
score_names <- c(HSP_family_balanced='Family-balanced HSP',HSF1_curated='HSF1-response',ER_UPR_Hallmark='Hallmark ER/UPR')
score_ids <- names(score_names)
score_factor <- function(x) {stopifnot(all(x %in% score_ids)); factor(x,levels=score_ids,labels=unname(score_names))}
score_cols <- setNames(c('#0072B2','#D55E00','#009E73'),unname(score_names))
fdr_class <- function(q) factor(ifelse(is.na(q),'Not in BH family',ifelse(q<.05,'BH FDR < 0.05','BH FDR ≥ 0.05')),levels=c('BH FDR < 0.05','BH FDR ≥ 0.05','Not in BH family'))
panel_genes <- function() {
  p <- fread(file.path(root,'data','panels','panel_HSP.tsv'))
  stopifnot(!anyDuplicated(p$ensembl_id),!anyDuplicated(p$symbol)); p[order(family,symbol)]
}
gene_axis <- function(x){p <- panel_genes(); factor(x,levels=p$ensembl_id,labels=p$symbol)}
family_breaks <- function(){p <- panel_genes(); head(cumsum(rle(p$family)$lengths),-1L)+.5}
no_dupes <- function(x,keys) stopifnot(!anyDuplicated(x,by=keys))
revfactor <- function(x) factor(x,levels=rev(unique(x)))
base <- theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),strip.text=element_text(face='bold'),plot.title=element_text(face='bold'),legend.position='bottom',plot.title.position='plot')
zero <- geom_vline(xintercept=0,linetype=2,linewidth=.35,colour='grey45')
shape_q <- scale_shape_manual(values=c('BH FDR < 0.05'=19,'BH FDR ≥ 0.05'=1,'Not in BH family'=17),name=NULL)
ci <- function(...) geom_segment(aes(x=CI95_low,xend=CI95_high,yend=axis_label),linewidth=.45,...)
save_fig <- function(id,p,width,height){
  ggsave(file.path(out,paste0(id,'.pdf')),plot=p,width=width,height=height,device=grDevices::cairo_pdf,bg='white')
  ggsave(file.path(out,paste0(id,'.png')),plot=p,width=width,height=height,dpi=240,bg='white')
  message('Saved ',id,' (.pdf, .png)')
}
heat_fill <- function(cap,title) scale_fill_gradient2(low='#2166AC',mid='white',high='#B2182B',midpoint=0,limits=c(-cap,cap),oob=scales::squish,na.value='grey77',name=title)
heat_style <- theme(axis.text.x=element_text(angle=90,vjust=.5,hjust=1,size=6),panel.grid=element_blank(),axis.text.y=element_text(size=8))
