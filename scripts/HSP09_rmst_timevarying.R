source('scripts/utils/hsp_followup.R'); library(survival)
d <- read_tab('HSP08_patient_data'); tau<-5; split_at<-2
qc <- d[,.(n=.N,events=sum(event),n_low=sum(grp=='Low'),n_high=sum(grp=='High'),risk5_low=sum(grp=='Low'&time>=tau),risk5_high=sum(grp=='High'&time>=tau)),by=cancer]; write_tab(qc,'HSP09_QC')
a<-list(); b<-list(); adj<-list(); ph<-list(); saved<-list(); saved_adj<-list()
for(j in qc[events>=20,cancer]){
 x<-d[cancer==j]; x[,arm:=as.integer(grp=='High')]; x[,grp:=factor(grp,levels=c('Low','High'))]
 z<-coxph(Surv(time,event)~x,data=x,x=TRUE); ph[[j]]<-cox.zph(z)
 q<-qc[cancer==j]; if(min(q$risk5_low,q$risk5_high)>=5 && min(q$n_low,q$n_high)>=15){
  r<-survRM2::rmst2(x$time,x$event,x$arm,tau=tau); saved[[j]]<-r
  u<-r$unadjusted.result; v<-u[1,]; rat<-u[2,]
  a[[j]]<-data.table(cancer=j,tau=tau,n_low=q$n_low,n_high=q$n_high,low=unname(r$RMST.arm0$rmst[1]),high=unname(r$RMST.arm1$rmst[1]),delta=v[1],lo=v[2],hi=v[3],P=v[4],ratio=rat[1],ratio_lo=rat[2],ratio_hi=rat[3]);
  if(mean(!is.na(x$age))>=.7){
   covs<-c('age',intersect(c('sex','stage'),names(x)[vapply(x,function(y)mean(!is.na(y))>=.7&&uniqueN(na.omit(y))>1,logical(1))])); cc<-complete.cases(x[,covs,with=FALSE]); w<-x[cc]
   covs<-covs[vapply(covs,function(y)uniqueN(w[[y]])>1,logical(1))]; at<-table(factor(w$arm[w$time>=tau],levels=0:1))
   if('age' %in% covs && all(at>=5) && sum(w$event)>=20){
    mm<-model.matrix(reformulate(covs),w)[,-1,drop=FALSE]; if(qr(mm)$rank==ncol(mm) && sum(w$event)>=10*(ncol(mm)+1)){
     ra<-tryCatch(withCallingHandlers(survRM2::rmst2(w$time,w$event,w$arm,tau=tau,covariates=mm),warning=function(e)stop(conditionMessage(e))),error=function(e)NULL)
     if(!is.null(ra)&&all(is.finite(ra$adjusted.result[1,]))){saved_adj[[j]]<-ra; g<-ra$adjusted.result; adj[[j]]<-data.table(cancer=j,tau=tau,n=nrow(w),n_low=sum(w$arm==0),n_high=sum(w$arm==1),delta=g[1,1],lo=g[1,2],hi=g[1,3],P=g[1,4],ratio=g[2,1],ratio_lo=g[2,2],ratio_hi=g[2,3],covariates=paste(covs,collapse='+'))}
    }
   }
  }
 }
 y<-survSplit(Surv(time,event)~x,data=x,cut=split_at,episode='period');
 b[[j]]<-rbindlist(lapply(1:2,function(k){q<-y[ y$period==k, ]; if(sum(q$event)<10||sd(q$x)==0)return(NULL); f<-tryCatch(coxph(Surv(tstart,time,event)~x,data=q),error=function(e)NULL); if(is.null(f))return(NULL); u<-coef(f)[1]; se<-sqrt(vcov(f)[1,1]); data.table(cancer=j,period=if(k==1)'0–2 years'else '>2 years',n=nrow(q),events=sum(q$event),HR=exp(u),lo=exp(u-1.96*se),hi=exp(u+1.96*se),P=2*pnorm(-abs(u/se)))}))
}
m<-rbindlist(a); h<-rbindlist(b); m[,q:=fdr(P)]; h[,q:=fdr(P)]; write_tab(m,'HSP09_rmst_by_cancer'); write_tab(h,'HSP09_period_HR'); file.copy(file.path(res,'tables','HSP08_patient_data.tsv'),file.path(res,'tables','HSP09_rmst_patient_data.tsv'),overwrite=TRUE)
aa<-rbindlist(adj); if(nrow(aa)){aa[,q:=fdr(P)]; write_tab(aa,'HSP09_adjusted_by_cancer')}
pool<-rbindlist(lapply(list(unadjusted=m,adjusted=aa),function(z) if(nrow(z))meta(z$delta,((z$hi-z$lo)/3.92)^2)else NULL),idcol='model'); if(nrow(pool))write_tab(pool,'HSP09_pooled')
dir.create(file.path(res,'objects'),recursive=TRUE,showWarnings=FALSE); saveRDS(list(unadjusted=saved,adjusted=saved_adj),file.path(res,'objects','HSP09_rmst_objects.rds'))
if(requireNamespace('openxlsx',quietly=TRUE))openxlsx::write.xlsx(list(by_cancer=m,adjusted=aa,pooled=pool,patient_data=d,period_HR=h),file.path(res,'tables','HSP09_rmst_results.xlsx'),overwrite=TRUE)
grDevices::cairo_pdf(fig_path('HSP09_Schoenfeld.pdf'),width=7,height=5); for(j in names(ph)){plot(ph[[j]],main=j); abline(h=0,lty=2)}; dev.off()
grDevices::cairo_pdf(fig_path('HSP09_rmst_curves.pdf'),width=7,height=5); for(j in names(saved)){plot(saved[[j]]); title(main=j)}; dev.off()
pm<-rbindlist(list(Unadjusted=m,Adjusted=aa),idcol='model',fill=TRUE)
p<-ggplot(pm,aes(delta,reorder(cancer,delta)))+zero+geom_segment(aes(x=lo,xend=hi,yend=cancer))+geom_point(aes(colour=q<.05))+labs(x='RMST difference, High − Low (years)',y=NULL,colour='BH FDR < 0.05',subtitle='Common horizon: 5 years')+facet_wrap(~model); fig('HSP09_delta_rmst',p)
p<-ggplot(h,aes(HR,cancer))+geom_vline(xintercept=1,linetype=2)+geom_segment(aes(x=lo,xend=hi,yend=cancer))+geom_point()+scale_x_log10()+facet_wrap(~period)+labs(x='HR per 1 SD',y=NULL); fig('HSP09_period_HR',p,10,6)
if(nrow(pool)){
 p<-ggplot(pool,aes(estimate,model))+zero+geom_segment(aes(x=lo,xend=hi,yend=model))+geom_point(colour='#0072B2',size=2)+geom_text(aes(y=model,label=paste0('k=',k,'; I²=',round(I2),'%')),nudge_y=.25,size=3.4)+labs(x='Pooled High − Low RMST (years)',y=NULL,subtitle='Five-year horizon; REML / Knapp–Hartung')
 fig('HSP09_pooled_RMST',p,8,4)
}
log_session('HSP09')
