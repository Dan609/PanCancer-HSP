#!/usr/bin/env Rscript
# From repository root. Set HSP_STAR_ROOT if not at ../PanCancerRPK; optional HSP_NET_OUT.
suppressPackageStartupMessages({library(data.table);library(edgeR);library(ggplot2)})
setDTthreads(2); set.seed(11026); B <- 3999L
stopifnot(file.exists('scripts/B10_HSP_paired_TCGA.R'))
inp <- 'results/tables/HSP_Paired_TCGA'; out <- Sys.getenv('HSP_NET_OUT','results/hsp_network')
dir.create(file.path(out,'figures'),recursive=TRUE,showWarnings=FALSE); dir.create(file.path(out,'tables'),showWarnings=FALSE)
save <- function(z,n) fwrite(z,file.path(out,'tables',paste0('HSP11_',n,'.tsv')),sep='\t',na='NA')
fig <- function(p,n,w,h) ggsave(file.path(out,'figures',paste0('HSP11_',n,'.pdf')),p,width=w,height=h,device=grDevices::cairo_pdf,bg='white')
m <- fread(file.path(inp,'tcga_file_sample_manifest.tsv')); inv <- fread(file.path(inp,'tcga_paired_cohort_inventory.tsv'))
pp <- fread('data/panels/panel_HSP.tsv'); fam <- split(pp[family!='HSF',ensembl_id],pp[family!='HSF',family]); stopifnot(length(fam)==8L)
ref_scores <- fread(file.path(inp,'tcga_score_samples.tsv'))
star <- Sys.getenv('HSP_STAR_ROOT',file.path(dirname(normalizePath('.')),'PanCancerRPK'))
# Use the identical GDC rank background and membership as B10. LogCPM is a sensitivity analysis.
rank01 <- function(x) (rank(x,ties.method='average')-1)/(length(x)-1)-.5
extract <- function(id){
 z <- m[project==id & pair_selected==1L & status=='ok'][order(case_id,sample_type)]; z[,condition:=factor(ifelse(sample_type=='Primary Tumor','tumor','normal'),levels=c('normal','tumor'))]
 z[startsWith(file_path,'06_Data/'),file_path:=file.path(star,file_path)]; stopifnot(all(table(z$case_id,z$condition)==1L),all(file.exists(z$file_path)),identical(unname(tools::md5sum(z$file_path)),z$md5))
 read <- function(f){stopifnot(identical(readLines(f,n=1),'# gene-model: GENCODE v36')); fread(f,skip=1,select=c('gene_id','gene_type','unstranded'))[startsWith(gene_id,'ENSG')]}
 a<-read(z$file_path[1]); x<-vapply(z$file_path,function(f){d<-read(f);stopifnot(identical(a$gene_id,d$gene_id),!anyNA(d$unstranded)); d$unstranded},integer(nrow(a))); rownames(x)<-a$gene_id
 y<-DGEList(x); k<-filterByExpr(y,group=z$condition); y<-normLibSizes(y[k,,keep.lib.sizes=FALSE]); coding<-a$gene_id[a$gene_type=='protein_coding' & k]; ids<-sub('\\.[0-9]+$','',coding)
 r<-apply(cpm(y,log=FALSE)[coding,,drop=FALSE],2,rank01); L<-cpm(y,log=TRUE,prior.count=2)[coding,,drop=FALSE]
 ix<-lapply(fam,function(g)which(ids %chin% g)); stopifnot(all(lengths(ix)>=ceiling(lengths(fam)/2)))
 score <- function(mat)vapply(ix,function(i)colMeans(mat[i,,drop=FALSE]),numeric(nrow(z)))
 u<-score(r); l<-score(L); b<-ref_scores[project==id]; i<-match(z$sample_id,b$sample_id); err<-max(abs(rowMeans(u)-b$HSP_family_balanced[i])); stopifnot(err<1e-10)
 cat(id,nrow(z)/2,sprintf('rank cross-check %.2g',err),'\n'); list(meta=z[,.(project,case_id,sample_id,condition)],rank=u,logCPM=l,qc=data.table(project=id,n=nrow(z)/2,coding=length(ids),max_abs_B10_difference=err,family_counts=paste(names(ix),lengths(ix),sep=':',collapse=';')))
}
ids<-inv[unambiguous_pairs>=25,project]; blocks<-setNames(lapply(ids,extract),ids); save(rbindlist(lapply(blocks,`[[`,'qc')),'QC')
# CPE matched by sample-type barcode with conflicting records removed (same rule as HSP06).
cp<-as.data.table(TCGAbiolinks::Tumor.purity)[,.(key=substr(Sample.ID,1L,15L),CPE=suppressWarnings(as.numeric(sub(',','.',CPE,fixed=TRUE))))]
cp<-unique(cp[is.finite(CPE)]); stopifnot(all(between(cp$CPE,0,1))); cp<-cp[!duplicated(key)&!duplicated(key,fromLast=TRUE)]
stopifnot(nrow(cp)>1000,mean(startsWith(cp$key,'TCGA-'))>.95)
tri<-which(upper.tri(matrix(0,8,8)),arr.ind=TRUE); fn<-names(fam)
zcor<-function(x){r<-cor(x,method='spearman')[tri]; atanh(pmax(-.999999,pmin(.999999,r)))}
pair <- function(b,v='rank'){
 m<-b$meta; t<-which(m$condition=='tumor'); a<-which(m$condition=='normal'); stopifnot(identical(m$case_id[t],m$case_id[a])); list(t=b[[v]][t,,drop=FALSE],a=b[[v]][a,,drop=FALSE],cpe=cp$CPE[match(substr(m$sample_id[t],1,15),cp$key)])
}
diffz<-function(t,a) zcor(t)-zcor(a)
# Giant-component AUC is descriptive; thresholds are correlation cutoffs, not edge occupation probabilities.
giant<-function(R,u){A<-R>=u;diag(A)<-FALSE; seen<-rep(FALSE,nrow(A)); s<-0
 for(i in seq_len(nrow(A))) if(!seen[i]){ix<-i; repeat{more<-which(colSums(A[ix,,drop=FALSE])>0); nx<-union(ix,more); if(length(nx)==length(ix))break; ix<-nx}; seen[ix]<-TRUE; s<-max(s,length(ix))}; s/nrow(A)}
threshold<-seq(.2,.8,.1)
boot <- function(b,id){
 q<-pair(b); n<-nrow(q$t); t<-q$t; a<-q$a; dd<-diffz(t,a); stopifnot(all(is.finite(dd)))
 draws<-replicate(B,{i<-sample.int(n,n,replace=TRUE);diffz(t[i,,drop=FALSE],a[i,,drop=FALSE])}); ok<-colSums(!is.finite(draws))==0; stopifnot(mean(ok)>.99); if(!all(ok)) for(j in which(!ok))repeat{i<-sample.int(n,n,replace=TRUE);d<-diffz(t[i,,drop=FALSE],a[i,,drop=FALSE]);if(all(is.finite(d))){draws[,j]<-d;break}}
 cv<-pair(b,'logCPM'); use<-is.finite(q$cpe); adj<-rep(NA_real_,nrow(tri)); sub<-adj
 if(sum(use)>=15 && sd(q$cpe[use])>0){t0<-t[use,,drop=FALSE];a0<-a[use,,drop=FALSE]; sub<-diffz(t0,a0); X<-cbind(1,rank(q$cpe[use])); adj<-diffz(qr.resid(qr(X),apply(t0,2,rank)),qr.resid(qr(X),apply(a0,2,rank))) }
 tops<-rbindlist(lapply(c('Adjacent','Tumor'),function(s)data.table(project=id,condition=s,threshold=threshold,fraction=vapply(threshold,function(u)giant(cor(if(s=='Adjacent')a else t,method='spearman'),u),numeric(1)))))
 eff<-data.table(project=id,n=n,n_CPE=sum(use),HSP_delta=mean(t-a),mean_adj_rho=mean(tanh(zcor(a))),mean_tumor_rho=mean(tanh(zcor(t))),delta_z=mean(dd),delta_logCPM=mean(diffz(cv$t,cv$a)),delta_CPE_subset=mean(sub),delta_CPE_adjusted=mean(adj));
 list(draws=draws, dd=dd, eff=eff, tops=tops, edges=data.table(project=id,n=n,family1=fn[tri[,1]],family2=fn[tri[,2]],rho_adj=tanh(zcor(a)),rho_tumor=tanh(zcor(t)),delta_z=dd))
}
qfun<-function(d)unname(quantile(d,c(.025,.975))); pv<-function(d,s)(1+sum(abs(d-s)>=abs(s)))/(length(d)+1)
rr<-Map(boot,blocks,names(blocks)); cb<-rbindlist(lapply(rr,function(b){e<-b$eff; d<-colMeans(b$draws); e[,c('lo','hi','P'):=as.list(c(qfun(d),pv(d,delta_z)))];e})); cb[,q:=p.adjust(P,'BH')]; save(cb,'cohort_connectivity')
po<-Reduce(`+`,lapply(rr,`[[`,'draws'))/length(rr); pz<-rowMeans(sapply(rr,`[[`,'dd')); overall<-mean(pz); d<-colMeans(po)
summary<-data.table(k=length(rr),n_pairs=sum(cb$n),bootstrap=B,delta_z=overall,lo=qfun(d)[1],hi=qfun(d)[2],P=pv(d,overall),delta_logCPM=mean(cb$delta_logCPM),k_CPE=sum(is.finite(cb$delta_CPE_adjusted)),delta_CPE_subset=mean(cb$delta_CPE_subset,na.rm=TRUE),delta_CPE_adjusted=mean(cb$delta_CPE_adjusted,na.rm=TRUE),burden_connectivity_spearman=cor(cb$HSP_delta,cb$delta_z,method='spearman')); save(summary,'pooled_connectivity')
e<-rbindlist(lapply(rr,function(b){x<-b$edges; ci<-t(apply(b$draws,1,qfun)); x[,`:=`(lo=ci[,1],hi=ci[,2],P=vapply(seq_len(.N),function(j)pv(b$draws[j,],delta_z[j]),numeric(1)))];x}));e[,q:=p.adjust(P,'BH')];save(e,'cohort_edges')
ci<-t(apply(po,1,qfun)); pe<-data.table(family1=fn[tri[,1]],family2=fn[tri[,2]],delta_z=pz,lo=ci[,1],hi=ci[,2],P=vapply(seq_along(pz),function(i)pv(po[i,],pz[i]),numeric(1)));pe[,q:=p.adjust(P,'BH')];save(pe,'pooled_edges')
loo<-rbindlist(lapply(seq_along(rr),function(i){p<-Reduce(`+`,lapply(rr[-i],`[[`,'draws'))/(length(rr)-1); est<-mean(cb$delta_z[-i]);data.table(excluded=cb$project[i],delta_z=est,lo=qfun(colMeans(p))[1],hi=qfun(colMeans(p))[2])}));save(loo,'leave_one_cohort_out')
to<-rbindlist(lapply(rr,`[[`,'tops')); save(to,'threshold_components'); toAvg<-to[,.(fraction=mean(fraction)),by=.(condition,threshold)]
base<-theme_bw(base_size=12); clean<-function(x)sub('^TCGA-','',x)
ff<-rbind(cb[,.(project,delta_z,lo,hi,q)],data.table(project='Equal-cohort mean',delta_z=overall,lo=summary$lo,hi=summary$hi,q=NA_real_)); ff[,label:=factor(clean(project),levels=rev(c(clean(cb$project),'Equal-cohort mean')))];
fig(ggplot(ff,aes(delta_z,label))+geom_vline(xintercept=0,linetype=2)+geom_segment(aes(x=lo,xend=hi,yend=label))+geom_point(aes(colour=project=='Equal-cohort mean'),size=2.3)+scale_colour_manual(values=c('#333333','#b23a48'),guide='none')+labs(x='Tumor minus adjacent: mean Fisher z',y=NULL)+base,'A_connectivity',7,4.3)
fig(ggplot(pe,aes(family1,family2))+geom_tile(aes(fill=delta_z),colour='white')+geom_point(data=pe[q<.05],size=1.7)+scale_fill_gradient2(low='#2b6cb0',high='#b23a48',mid='white',name=expression(Delta*z))+coord_equal()+scale_x_discrete(labels=function(x)gsub('_','/',x))+scale_y_discrete(labels=function(x)gsub('_','/',x))+labs(x=NULL,y=NULL)+base+theme(axis.text.x=element_text(angle=38,hjust=1)),'B_edges',6.5,4.4)
fig(ggplot(to,aes(threshold,fraction,colour=condition))+geom_line(aes(group=interaction(condition,project)),alpha=.16,linewidth=.35)+geom_line(data=toAvg,linewidth=1.25)+geom_point(data=toAvg,size=1.8)+scale_colour_manual(values=c('#2b6cb0','#b23a48'))+scale_x_continuous(breaks=threshold)+labs(x='Positive Spearman threshold',y='Largest component / 8',colour=NULL)+base+theme(legend.position='bottom'),'C_threshold',6.5,4.0)
fig(ggplot(cb,aes(HSP_delta,delta_z,label=clean(project)))+geom_hline(yintercept=0,linetype=3)+geom_vline(xintercept=0,linetype=3)+geom_point(colour='#21596d',size=2)+ggrepel::geom_text_repel(seed=26,max.overlaps=Inf,size=3.2)+labs(x='Paired mean HSP shift (rank units)',y='Connectivity change (Fisher z)')+base,'D_burden',6.5,4.0)
fig(ggplot(cb[is.finite(delta_CPE_adjusted)],aes(delta_CPE_subset,delta_CPE_adjusted,label=clean(project)))+geom_abline(linetype=2)+geom_hline(yintercept=0,linetype=3)+geom_vline(xintercept=0,linetype=3)+geom_point(colour='#21596d',size=2)+ggrepel::geom_text_repel(seed=26,max.overlaps=Inf,size=3.2)+labs(x='Unadjusted on CPE-complete pairs',y='After CPE rank adjustment')+base,'E_purity',6.5,4.0)
writeLines(c(paste('Bootstrap draws:',B,'; seed: 11026'),paste('Manifest MD5:',tools::md5sum(file.path(inp,'tcga_file_sample_manifest.tsv'))),capture.output(sessionInfo())),file.path(out,'HSP11_provenance.txt'))
print(summary);print(cb[,.(project,n,delta_z,lo,hi,q,delta_logCPM,delta_CPE_adjusted)]);print(pe[order(q)][1:5]);print(loo)
