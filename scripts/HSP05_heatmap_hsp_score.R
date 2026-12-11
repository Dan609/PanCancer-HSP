source('scripts/utils/hsp_followup.R')
s <- paired_input('tcga_score_samples'); t <- paired_input('tcga_score_paired_tests')[score=='HSP_family_balanced'][order(mean_paired_delta)]
a <- s[,.(value=mean(HSP_family_balanced),n=.N),by=.(project,condition)]
a[,project:=factor(project,levels=as.character(t$project))]; t[,project:=factor(project,levels=as.character(project))]
w <- dcast(a,project~condition,value.var='value'); stopifnot(all(abs(w$tumor-w$normal-t$mean_paired_delta)<1e-10))
t[,mark:=ifelse(is.na(FDR_score_primary_pan),'expl.',ifelse(FDR_score_primary_pan<.05,'*',''))]; t[,row_text:=paste0(n_pairs,'/',n_pairs,' ',mark)]
p1 <- ggplot(a,aes(condition,project,fill=value))+geom_tile(colour='grey90')+heat('Mean rank score')+labs(x=NULL,y=NULL,title='A  Group means')
p2 <- ggplot(t,aes(mean_paired_delta,project))+zero+geom_col(width=.65,fill='#526E85')+geom_text(aes(x=Inf,label=row_text),hjust=1,size=3)+scale_x_continuous(expand=expansion(mult=c(.07,.48)))+labs(x='Mean paired change',y=NULL,title='Tumor − adjacent')+theme(axis.text.y=element_blank())
fig('HSP05_score',patchwork::wrap_plots(p1,p2,widths=c(1,1.45)),10,7)
d <- paired_input('tcga_de_HSP')[tested==TRUE & family!='HSF']; d[,sig:=!is.na(FDR_HSP_primary_pan)&FDR_HSP_primary_pan<.05]
b <- d[,.(median_log2FC=median(logFC),n_tested=.N,n_BH=sum(sig),n_up=sum(sig&logFC>0),n_down=sum(sig&logFC<0),tier=tier[1]),by=.(project,family)]
b[,dot:=tier=='primary'&n_BH/n_tested>=.5]; b[,project:=factor(project,levels=rev(levels(t$project)))]; t[,project:=factor(as.character(project),levels=levels(b$project))]
p3 <- ggplot(t,aes(project,mean_paired_delta))+geom_hline(yintercept=0,colour='grey50')+geom_col(fill='#526E85')+labs(x=NULL,y='Paired Δ')+theme(axis.text.x=element_blank())
p4 <- ggplot(b,aes(project,family))+geom_tile(aes(fill=median_log2FC),colour='grey91')+geom_point(data=b[dot==TRUE],size=1)+heat('Median log2FC')+scale_x_discrete(guide=guide_axis(angle=50))+labs(x=NULL,y=NULL,title='B  Family-level gene effects')
fig('HSP05_families',patchwork::wrap_plots(p3,p4,ncol=1,heights=c(1,3)),12,7)
write_tab(a,'HSP05_group_means'); write_tab(b,'HSP05_family_effects'); log_session('HSP05')
