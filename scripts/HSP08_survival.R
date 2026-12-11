source('scripts/utils/hsp_followup.R'); source('scripts/utils/hsp_tumor_inputs.R')
library(survival)
clinical <- 'data/clinical/TCGA_CDR_Xena.tsv'; stopifnot(file.exists(clinical))
c <- fread(clinical,na.strings=c('','NA','[Not Available]','[Not Applicable]','[Discrepancy]'))
c <- unique(c[,.(cancer=`cancer type abbreviation`,donor_id=`_PATIENT`,age=suppressWarnings(as.numeric(age_at_initial_pathologic_diagnosis)),sex=toupper(gender),stage=sub('^Stage (IV|III|II|I)([ABC].*|[ ].*|$)','\\1',ajcc_pathologic_tumor_stage),OS,OS.time)])
c[!stage %chin% c('I','II','III','IV'),stage:=NA_character_]; c[!sex %chin% c('MALE','FEMALE'),sex:=NA_character_]
c <- c[!duplicated(c,by=c('cancer','donor_id'))&!duplicated(c,by=c('cancer','donor_id'),fromLast=TRUE)]
s <- tumor_scores()[,.(cancer,donor_id,sample_id,project,HSP_family_balanced)]
d <- merge(s,c,by=c('cancer','donor_id'))[OS %in% c(0,1) & is.finite(OS.time) & OS.time>0]; d[,`:=`(time=pmin(OS.time/365.25,10),event=as.integer(OS==1 & OS.time<=3652.5))]
d[,x:=as.numeric(scale(HSP_family_balanced)),by=cancer]; d[,grp:=factor(ifelse(x>median(x),'High','Low'),levels=c('Low','High')),by=cancer]
write_tab(d[,.(cancer,donor_id,sample_id,age,sex,stage,time,event,x,grp)],'HSP08_patient_data')
qc <- merge(s[,.(n_tumor=.N),by=cancer],d[,.(n_OS=.N,events=sum(event),stage_fraction=mean(!is.na(stage))),by=cancer],by='cancer',all.x=TRUE)
qc[,status:=ifelse(!is.na(events)&events>=20,'eligible','insufficient_events')]; write_tab(qc,'HSP08_QC')
fitone <- function(z,adjusted){
  z<-copy(z[is.finite(x)]); cov<-character()
  if(adjusted){
    if(mean(!is.na(z$age))<.7||uniqueN(na.omit(z$age))<2)return(NULL)
    cov<-'age'; if(mean(!is.na(z$sex))>=.7&&uniqueN(na.omit(z$sex))>1)cov<-c(cov,'sex')
    if(mean(!is.na(z$stage))>=.7&&uniqueN(na.omit(z$stage))>1)cov<-c(cov,'stage')
  }
  z<-z[complete.cases(z[,c('x',cov),with=FALSE])]; if(nrow(z)<20||sum(z$event)<20||sd(z$x)==0)return(NULL)
  for(v in intersect(cov,c('sex','stage')))if(uniqueN(z[[v]])<2)cov<-setdiff(cov,v)
  df<-1+sum(vapply(cov,function(v)if(v=='age')1 else uniqueN(z[[v]])-1,numeric(1)))
  if(sum(z$event)<max(20,10*df))return(NULL)
  f<-tryCatch(withCallingHandlers(coxph(reformulate(c('x',cov),'Surv(time,event)'),data=z,x=TRUE),warning=function(w)stop(conditionMessage(w))),error=function(e)NULL)
  if(is.null(f)||!is.finite(coef(f)['x'])||!all(is.finite(vcov(f))))return(NULL)
  b<-unname(coef(f)['x']); se<-sqrt(vcov(f)['x','x']); if(se<=0)return(NULL)
  ph<-tryCatch(cox.zph(f)$table['x','p'],error=function(e)NA_real_)
  data.table(model=if(adjusted)'Adjusted'else 'Univariable',n=nrow(z),events=sum(z$event),logHR=b,SE=se,HR=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se),P=2*pnorm(-abs(b/se)),p_PH=ph,covariates=paste(cov,collapse='+'))
}
coh <- function(z)rbindlist(lapply(c(FALSE,TRUE),function(a)fitone(z,a)))
ct <- d[,coh(.SD),by=cancer]; ct[,`:=`(q=fdr(P),q_PH=fdr(p_PH)),by=model]; write_tab(ct,'HSP08_cox_score')
po <- ct[,meta(logHR,SE^2),by=model]
# Exploratory small-study asymmetry diagnostic; cancer types are not a literature sample.
egger <- function(z) if(nrow(z)>=10L)metafor::regtest(z$logHR,vi=z$SE^2,model='rma',predictor='sei')$pval else NA_real_
eg <- rbindlist(lapply(split(ct,by='model'),function(z)data.table(model=z$model[1],egger_P=egger(z))))
po[,egger_P:=eg$egger_P[match(model,eg$model)]]
po[,`:=`(HR=exp(estimate),HR_lo=exp(lo),HR_hi=exp(hi))]; write_tab(po,'HSP08_pooled')
lo <- ct[,rbindlist(lapply(cancer,function(j){m<-meta(logHR[cancer!=j],SE[cancer!=j]^2,4); if(!is.null(m))m[,excluded:=j]; m})),by=model]; write_tab(lo,'HSP08_leave_one_out')
forest <- function(z,y,title){ggplot(z,aes(HR,.data[[y]]))+geom_vline(xintercept=1,linetype=2)+geom_segment(aes(x=lo,xend=hi,yend=.data[[y]]))+geom_point(colour='#0072B2')+scale_x_log10()+labs(x='Hazard ratio per 1 SD',y=NULL,title=title)}
for(mod in unique(ct$model)){
 z<-copy(ct[model==mod]); z[,label:=paste0(cancer,' (',n,'/',events,')')]; mp<-po[model==mod]; if(nrow(mp))z<-rbind(z,data.table(label=sprintf('REML (k=%s; I²=%.0f%%)',mp$k,mp$I2),HR=mp$HR,lo=mp$HR_lo,hi=mp$HR_hi),fill=TRUE)
 z[,label:=factor(label,levels=rev(label))]; fig(paste0('HSP08_meta_forest_',tolower(mod)),forest(z,'label',mod),8,6)
}
if(nrow(lo)){z<-copy(lo); z[,`:=`(HR=exp(estimate),lo=exp(lo),hi=exp(hi))]; fig('HSP08_meta_leave_one_out',forest(z,'excluded','Leave one cancer out')+facet_wrap(~model),10,6)}
grDevices::cairo_pdf(fig_path('HSP08_KM.pdf'),width=7,height=5)
for(j in qc[status=='eligible',cancer]){z<-d[cancer==j]; if(uniqueN(z$grp)<2)next; plot(survfit(Surv(time,event)~grp,data=z),col=c('#0072B2','#D55E00'),mark.time=TRUE,xlab='Years',ylab='Overall survival',main=j); legend('bottomleft',levels(z$grp),col=c('#0072B2','#D55E00'),lty=1,bty='n')}; dev.off()
panel <- fread('data/panels/panel_HSP.tsv')[symbol %chin% critical()]; gene_cox<-list()
for(j in qc[status=='eligible',cancer]){
 pid<-unique(s[cancer==j,project]); block<-read_tumor_matrix(block_dir(pid),pid,panel$symbol); p<-merge(panel[,.(symbol,ensembl_id)],block$f,by='ensembl_id'); ht<-d[cancer==j]; ix<-match(ht$sample_id,colnames(block$z)); stopifnot(!anyNA(ix))
 gene_cox[[j]]<-rbindlist(lapply(seq_len(nrow(p)),function(i){v<-block$z[p$ensembl_id[i],ix]; if(sd(v)<=0||sum(v>=log2(1.001))<.2*length(v))return(NULL); z<-copy(ht); z[,x:=as.numeric(scale(v))]; a<-fitone(z,FALSE); if(!is.null(a))a[,`:=`(symbol=p$symbol[i],cancer=j)]; a}))
}
gc<-rbindlist(gene_cox); if(nrow(gc)){
 gc[,q:=fdr(P)]; write_tab(gc,'HSP08_critical_cox'); gp<-gc[,meta(logHR,SE^2),by=symbol]; gp[,q:=fdr(P)]; write_tab(gp,'HSP08_critical_pooled')
 if(nrow(gp)){
  gp[,`:=`(HR=exp(estimate),lo=exp(lo),hi=exp(hi))]; fig('HSP08_critical_genes_meta',forest(gp,'symbol','Critical genes: exploratory REML'),9,7)
  grDevices::cairo_pdf(fig_path('HSP08_critical_gene_forests.pdf'),width=7,height=5)
  for(g in gp$symbol){a<-gc[symbol==g,.(cancer,HR,lo,hi)]; b<-gp[symbol==g,.(cancer=sprintf('REML (k=%d)',k),HR,lo,hi)]; print(forest(rbind(a,b),'cancer',g))}; dev.off()
 }
}
write_tab(data.table(path=clinical,md5=unname(tools::md5sum(clinical)),source='https://pancanatlas.xenahubs.net/download/Survival_SupplementalTable_S1_20171025_xena_sp'),'HSP08_clinical_provenance'); log_session('HSP08')
