source('scripts/utils/hsp_followup.R')
g <- toil_input('toil_hsp_gene_contrasts')
p <- g[tested==TRUE & contrast=='tumor_vs_adjacent_paired_Toil',.(project,ensembl_id,symbol,paired_Toil=effect,q_paired_within=FDR_within,n_pair=n_group1)]
e <- g[tested==TRUE & contrast=='tumor_matched_subset_vs_GTEx',.(project,ensembl_id,external_Toil=effect,q_external_subset_within=FDR_within,n_tumor=n_group1,n_GTEx=n_group2)]
d <- merge(p,e,by=c('project','ensembl_id')); stopifnot(nrow(d)>0,all(d$n_pair==d$n_tumor))
d[,agree:=sign(paired_Toil)==sign(external_Toil)]; write_tab(d,'HSP06_lfc_by_control')
c <- d[,.(n_tested=.N,spearman=cor(paired_Toil,external_Toil,method='spearman'),fraction_same_sign=mean(agree),n_paired_BH=sum(q_paired_within<.05),n_external_BH=sum(q_external_subset_within<.05)),by=project]; write_tab(c,'HSP06_control_concordance')
p <- ggplot(d,aes(paired_Toil,external_Toil,colour=agree))+geom_hline(yintercept=0,colour='grey70')+zero+geom_point(size=1.1,alpha=.7)+facet_wrap(~project)+scale_colour_manual(values=c('TRUE'='#0072B2','FALSE'='#D55E00'),name='Same sign')+labs(x='Paired tumor − adjacent',y='Same tumors − GTEx',subtitle='Both axes: differences on the Toil log2(TPM + 0.001) scale')
fig('HSP06_control_scatter',p,11,8)
s <- paired_input('tcga_score_samples'); y <- dcast(s,project+case_id~condition,value.var=score)
k <- s[condition=='tumor',.(project,case_id,key=substr(sample_id,1,15))]; stopifnot(!anyDuplicated(k,by=c('project','case_id')))
y <- merge(y,merge(k,get_cpe(),by='key',all.x=TRUE),by=c('project','case_id')); y[,delta:=tumor-normal]
m <- y[,{
 high<-delta[!is.na(CPE)&CPE>=.8]; cp<-which(!is.na(CPE)); ok<-length(high)>=5L && sd(high)>0
 stat<-if(length(cp)>=10L && sd(CPE[cp])>0 && sd(tumor[cp])>0)cor.test(tumor[cp],CPE[cp],method='spearman',exact=FALSE) else NULL
 ti<-if(ok)t.test(high) else NULL
 .(n_all=.N,n_CPE=length(cp),n_tumor_highpur=length(high),delta_all=mean(delta),delta_CPE=if(length(cp))mean(delta[cp])else NA_real_,delta_high=if(ok)mean(high)else NA_real_,lo=if(ok)ti$conf.int[1]else NA_real_,hi=if(ok)ti$conf.int[2]else NA_real_,P=if(ok)ti$p.value else NA_real_,rho=if(is.null(stat))NA_real_ else unname(stat$estimate),P_rho=if(is.null(stat))NA_real_ else stat$p.value)
},by=project]; m[,`:=`(q=fdr(P),q_rho=fdr(P_rho),same_sign=sign(delta_high)==sign(delta_all))]; write_tab(m,'HSP06_purity_sensitivity')
stopifnot(sum(m$n_tumor_highpur)>0)
p <- ggplot(m,aes(delta_all,reorder(project,delta_all)))+zero+geom_point(colour='grey45')+geom_segment(data=m[!is.na(delta_high)],aes(x=lo,xend=hi,yend=project),colour='#0072B2')+geom_point(data=m[!is.na(delta_high)],aes(x=delta_high),colour='#0072B2')+labs(x='Paired HSP rank-score change',y=NULL,subtitle='Grey: all pairs; blue: CPE ≥ 0.8 (≥5 pairs), nominal 95% CI')
fig('HSP06_purity',p,9,7); log_session('HSP06')
