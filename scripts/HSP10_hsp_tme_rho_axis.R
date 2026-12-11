source('scripts/utils/hsp_followup.R'); source('scripts/utils/hsp_tumor_inputs.R')
src<-Sys.getenv('HSP_TME_GMT','data/panels/tme_signatures_exploratory.gmt'); l<-strsplit(readLines(src),'\t',fixed=TRUE); sets<-setNames(lapply(l,function(x)unique(x[-(1:2)])),vapply(l,`[`,character(1),1L)); stopifnot(!anyDuplicated(names(sets)))
targets<-strsplit(Sys.getenv('HSP_TME_PROJECTS','THCA,LIHC,LUAD'),',',fixed=TRUE)[[1]]
panel<-fread('data/panels/panel_HSP.tsv'); cpe<-get_cpe(); sm<-tumor_scores(); sig<-list(); cors<-list(); coverage<-list()
for(j in targets){
 b<-read_tumor_matrix(block_dir(j),j); z<-b$z; f<-b$f
 expr<-rowMeans(z>=log2(1.001))>=.2 & f$gencode36_protein_coding==1L; f<-f[expr]; z<-z[expr,,drop=FALSE]
 # Exclude all HSP/HSF panel genes from TME signatures; use only unambiguous symbols.
 elig<-f[!ensembl_id %chin% panel$ensembl_id & !duplicated(toil_symbol) & !duplicated(toil_symbol,fromLast=TRUE)]
 keep<-lapply(sets,function(g)elig[toil_symbol %chin% g,ensembl_id]); coverage[[j]]<-data.table(project=j,signature=names(sets),n_source=lengths(sets),n_mapped=lengths(keep)); keep<-keep[lengths(keep)>=3]
 # Standard ssGSEA on expressed coding genes; disable global score normalization.
 ss<-GSVA::gsva(GSVA::ssgseaParam(z,keep,minSize=3,normalize=FALSE),verbose=FALSE)
 ranks<-apply(z,2,function(q)(rank(q,ties.method='average')-1)/(length(q)-1)-.5)
 families<-split(panel[family!='HSF',ensembl_id],panel[family!='HSF',family]); families<-lapply(families,intersect,rownames(ranks)); families<-families[lengths(families)>=2]
 ss<-rbind(ss,do.call(rbind,lapply(families,function(i)colMeans(ranks[i,,drop=FALSE])))); rownames(ss)[(nrow(ss)-length(families)+1):nrow(ss)]<-paste0('HSP_',names(families))
 y<-as.data.table(t(ss)); y[,sample_id:=colnames(ss)]; y<-merge(y,sm[project==j,.(sample_id,key=substr(sample_id,1,15),HSP_family_balanced)],by='sample_id'); y<-merge(y,cpe,by='key',all.x=TRUE); y[,project:=j]; sig[[j]]<-y
 cors[[j]]<-rbindlist(lapply(c(score,paste0('HSP_',names(families))),function(i)rbindlist(lapply(names(keep),function(k)rbindlist(lapply(c('raw','raw_CPE_subset','CPE_adjusted'),function(m){
  take<-if(m=='raw')rep(TRUE,nrow(y))else !is.na(y$CPE); n<-sum(take); rho<-p<-NA_real_; nc<-as.integer(m=='CPE_adjusted')
  if(n>=30){a<-rank(y[[i]][take]); b<-rank(y[[k]][take]); if(nc){r<-rank(y$CPE[take]); if(sd(r)>0){a<-resid(lm(a~r)); b<-resid(lm(b~r))}else a[]<-0}; if(sd(a)>0&&sd(b)>0){rho<-max(-.999999,min(.999999,cor(a,b))); p<-2*pt(-abs(rho)*sqrt((n-2-nc)/(1-rho^2)),n-2-nc)}}
  data.table(project=j,HSP=i,signature=k,model=m,n=n,rho=rho,P=p,k_cov=nc)
 }))))))
}
z<-rbindlist(cors); z[,q:=fdr(P),by=model]; write_tab(z,'HSP10_correlations_by_cancer'); write_tab(rbindlist(coverage),'HSP10_signature_coverage'); write_tab(rbindlist(sig,fill=TRUE),'HSP10_signature_scores')
po<-z[,meta(atanh(rho),1/(n-3-k_cov),3L),by=.(HSP,signature,model)]; if(nrow(po)){po[,`:=`(rho=tanh(estimate),rho_lo=tanh(lo),rho_hi=tanh(hi),q=fdr(P)),by=model]; write_tab(po,'HSP10_pooled_correlations'); p<-ggplot(po,aes(signature,HSP))+geom_tile(aes(fill=rho))+geom_point(data=po[q<.05],size=1)+heat('Pooled rho')+facet_wrap(~model,ncol=1)+theme(axis.text.x=element_text(angle=50,hjust=1))+labs(x=NULL,y=NULL,subtitle='Exploratory random effects; few cohorts'); fig('HSP10_pooled_heatmap',p,12,11)}
p<-ggplot(z[HSP==score],aes(signature,project))+geom_tile(aes(fill=rho))+geom_point(data=z[HSP==score & q<.05],size=1)+heat('Spearman rho')+facet_wrap(~model,ncol=1)+theme(axis.text.x=element_text(angle=50,hjust=1))+labs(x=NULL,y=NULL,subtitle='Bulk marker scores, not cell fractions or pathway activity'); fig('HSP10_cancer_heatmap',p,12,7)
write_tab(data.table(path=src,md5=unname(tools::md5sum(src))),'HSP10_signature_provenance'); log_session('HSP10')
