source('scripts/utils/hsp_followup.R')
d <- paired_input('tcga_de_HSP'); hits <- critical(); stopifnot(!anyDuplicated(hits))
write_tab(data.table(symbol=hits,in_panel=hits %chin% unique(d$symbol)),'HSP07_critical_coverage')
d[,q:=fifelse(tier=='primary',FDR_HSP_primary_pan,FDR_HSP_within)]
classify <- function(d,cut){z<-copy(d); z[,direction:=fcase(!tested,'Not tested',q<.05&logFC>=cut,'Up',q<.05&logFC<= -cut,'Down',default='NS')]; z}
summarize_genes <- function(z,frac){z[tier=='primary',{
 n<-sum(tested); u<-sum(direction=='Up'); v<-sum(direction=='Down'); med<-if(n)median(logFC[tested])else NA_real_
 .(n_tested=n,n_up=u,n_down=v,median_log2FC=med,category=if(n==0)'not_tested' else if(u>0&&v>0)'context_dependent' else if(n>=8&&u/n>=frac)'broad_up' else if(n>=8&&v/n>=frac)'broad_down' else if(u+v>0)'restricted' else 'no_discovery')
},by=.(ensembl_id,symbol,family)]}
z <- classify(d,1); s <- summarize_genes(z,.5)
cf <- read_tab('HSP06_lfc_by_control')[project %chin% tissue_projects]
cf[,project:=paste0('TCGA-',sub('_.*$','',project))]
pur <- read_tab('HSP06_purity_sensitivity')[,.(project,delta_high)]
support <- merge(merge(cf,z[,.(project,ensembl_id,direction,logFC)],by=c('project','ensembl_id')),pur,by='project',all.x=TRUE)
support[,sensitivity_supported:=fifelse(direction %chin% c('Up','Down') & !is.na(delta_high),agree & sign(logFC)==sign(paired_Toil) & delta_high>0,NA)]
write_tab(support,'HSP07_sensitivity_support')
s <- merge(s,support[,.(n_control_cohorts=.N,fraction_same_sign=mean(agree),n_supported=sum(sensitivity_supported,na.rm=TRUE),n_support_evaluable=sum(!is.na(sensitivity_supported))),by=ensembl_id],by='ensembl_id',all.x=TRUE)
tables <- list(T1_HSP_DE_long=z,T2_log2FC_wide=dcast(z,symbol+family~project,value.var='logFC'),T3_BH_wide=dcast(z,symbol+family~project,value.var='q'),T4_cancer_summary=z[,.(n_tested=sum(tested),up=sum(direction=='Up'),down=sum(direction=='Down'),fraction=sum(direction %chin% c('Up','Down'))/sum(tested)),by=.(project,tier)],T5_gene_summary=s,T6_family_by_cancer=z[tested==TRUE,.(n_tested=.N,up=sum(direction=='Up'),down=sum(direction=='Down'),median_log2FC=median(logFC)),by=.(project,tier,family)],T7_threshold_grid=rbindlist(lapply(c(.58,1),function(cut)rbindlist(lapply(c(.4,.5,.6),function(frac){x<-summarize_genes(classify(d,cut),frac); x[,`:=`(abs_log2FC=cut,broad_fraction=frac)]; x})))))
for(n in names(tables))write_tab(tables[[n]],paste0('HSP07_',n))
if(requireNamespace('openxlsx',quietly=TRUE))openxlsx::write.xlsx(tables,file.path(res,'tables','HSP07_tables.xlsx'),overwrite=TRUE)
v <- z[tested==TRUE & is.finite(q)]; v[,`:=`(critical=symbol %chin% hits,y=pmin(35,-log10(pmax(q,.Machine$double.xmin))),col=ifelse(direction=='NS','NS',family),strength=abs(logFC)*-log10(pmax(q,.Machine$double.xmin)))]
vol <- function(x,labels=TRUE){
  lab<-x[direction!='NS'&!critical][order(-strength)][,head(.SD,if(labels)5L else 3L),by=project]
  ggplot(x,aes(logFC,y))+geom_vline(xintercept=c(-1,1),linetype=3)+geom_hline(yintercept=-log10(.05),linetype=3)+geom_point(aes(colour=col,size=AveExpr),alpha=.75)+geom_point(data=x[critical==TRUE],shape=1,size=2.5,colour='black')+ggrepel::geom_text_repel(data=lab,aes(label=symbol),size=2.6,seed=7,max.overlaps=Inf)+{if(labels)ggrepel::geom_text_repel(data=x[critical==TRUE],aes(label=symbol),size=2.55,seed=7,fontface='bold',max.overlaps=Inf,max.time=1)}+labs(x='Paired log2FC',y='−log10(BH FDR), capped at 35',colour='Family / NS',size='limma AveExpr')
}
if(!dir.exists(fig_path('volcano')))dir.create(fig_path('volcano'))
pp<-lapply(sort(unique(v$project)),function(id){x<-v[project==id]; p<-vol(x)+labs(title=id,subtitle=sprintf('%s | Up %d; Down %d',x$tier[1],sum(x$direction=='Up'),sum(x$direction=='Down'))); ggsave(fig_path(paste0('volcano/',id,'.png')),p,width=9,height=6,dpi=300,bg='white'); p})
grDevices::cairo_pdf(fig_path('HSP07_volcano_by_cancer.pdf'),width=9,height=6); for(p in pp)print(p); dev.off()
fig('HSP07_volcano_facets',vol(v,FALSE)+facet_wrap(~project,ncol=4)+theme(legend.position='none'),14,13)
p<-ggplot(s[n_tested>0],aes(median_log2FC,n_up-n_down,colour=category,size=n_tested))+zero+geom_hline(yintercept=0,colour='grey70')+geom_point(alpha=.8)+ggrepel::geom_text_repel(data=s[n_tested>0 & abs(n_up-n_down)>=6],aes(label=symbol),seed=7,show.legend=FALSE)+labs(x='Median paired log2FC across primary cohorts',y='Number up − number down',size='Cohorts tested',colour=NULL)
fig('HSP07_gene_breadth',p,10,7); log_session('HSP07')
