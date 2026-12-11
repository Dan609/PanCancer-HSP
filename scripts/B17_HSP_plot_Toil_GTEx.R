#!/usr/bin/env Rscript
self <- sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE))
source(file.path(dirname(normalizePath(self,mustWork=TRUE)),'B15_HSP_plot_helpers.R'))
runs <- c('THCA/LIHC pilot'='HSP_GTEx_THCA_LIHC','Extension'='HSP_GTEx_Extension')
combine <- function(name) rbindlist(setNames(lapply(runs,load_tab,name=name),names(runs)),idcol='run')
external <- c('adjacent_vs_GTEx','tumor_vs_GTEx'); contrasts <- c('Adjacent − GTEx','Primary tumor − GTEx')
pretty_projects <- c(GBM_BA9='GBM / BA9',GBM_Cortex='GBM / Cortex',LGG_Cortex='LGG / Cortex',COAD_Sigmoid='COAD / sigmoid',COAD_Transverse='COAD / transverse')
project_name <- function(x) fifelse(x %in% names(pretty_projects),unname(pretty_projects[x]),x)
qc <- combine('toil_hsp_qc'); qc[,display:=project_name(project)]; project_levels <- sort(unique(qc$display)); stopifnot(nrow(qc)==14L)
no_dupes(qc,c('run','project'))
s <- combine('toil_hsp_score_contrasts'); g <- combine('toil_hsp_gene_contrasts'); samples <- combine('toil_hsp_scores_by_sample')
no_dupes(s,c('run','project','contrast','score')); no_dupes(g,c('run','project','contrast','ensembl_id')); no_dupes(samples,c('run','project','sample_id'))
qc[,axis_label:=factor(display,levels=rev(project_levels))]
counts <- melt(qc,id.vars=c('axis_label','run'),measure.vars=c('n_GTEx','n_adjacent','n_tumor','n_pairs'),variable.name='group',value.name='n')
counts[,group:=factor(group,levels=c('n_GTEx','n_adjacent','n_tumor','n_pairs'),labels=c('GTEx donors','TCGA adjacent','TCGA primary','TCGA pairs in Toil'))]
p <- ggplot(counts,aes(n,axis_label))+geom_col(fill='#0072B2',width=.65)+geom_text(aes(label=n),hjust=-.15,size=3)+facet_grid(run~group,scales='free',space='free_y')+scale_x_continuous(expand=expansion(mult=c(0,.22)))+labs(title='External reference availability after donor filtering',subtitle='Rows with alternative tissues reuse TCGA cases; pair counts are not extra samples',x='Donors, specimens, or pairs (panel-specific axis)',y=NULL)+base
save_fig('Fig06_Toil_control_inventory',p,12,7)

ext <- s[contrast %chin% external]; ext[,`:=`(score_label=score_factor(score),display=project_name(project),contrast_label=factor(contrast,levels=external,labels=contrasts),decision=fdr_class(FDR_external))]
stopifnot(nrow(ext[run=='Extension'])==66L,nrow(ext[run=='THCA/LIHC pilot'])==12L)
for (j in seq_along(runs)) {
  x <- ext[run==names(runs)[j]]; x[,axis_label:=factor(paste(display,contrast_label,sep=' : '),levels=rev(as.vector(rbind(paste(project_levels,contrasts[1],sep=' : '),paste(project_levels,contrasts[2],sep=' : ')))))]
  p <- ggplot(x,aes(effect,axis_label,colour=contrast_label))+zero+ci()+geom_point(aes(shape=decision),size=2)+shape_q+scale_colour_manual(values=c('#596D7D','#B25121'),name=NULL)+facet_wrap(~score_label,nrow=1)+labs(title=paste('External Toil score effects —',names(runs)[j]),x='Difference in mean rank score (TCGA − GTEx)',y=NULL)+base+theme(axis.text.y=element_text(size=8))
  save_fig(c('Fig07a_Toil_score_forest_pilot','Fig07b_Toil_score_forest_extension')[j],p,12,if (j==1) 4 else 9)
}

stopifnot(all(g$ensembl_id %in% panel_genes()$ensembl_id),all(g[, .N, .(run,project,contrast)]$N==nrow(panel_genes())))
g <- g[contrast %chin% external]; g[,`:=`(gene=gene_axis(ensembl_id),display=project_name(project),value=fifelse(tested==TRUE,effect,NA_real_),contrast_label=factor(contrast,levels=external,labels=contrasts))]
g[,axis_label:=factor(display,levels=rev(project_levels))]
p <- ggplot(g,aes(gene,axis_label))+geom_tile(aes(fill=value))+geom_vline(xintercept=family_breaks(),colour='grey50',linewidth=.25)+geom_point(data=g[!is.na(FDR_external)&FDR_external<.05],size=.32,colour='black')+facet_grid(contrast_label~.,scales='free_y',space='free_y')+heat_fill(2,'Mean log2 TPM-scale difference')+labs(title='HSP genes relative to GTEx controls',subtitle='Grey: not tested; dot: BH FDR < 0.05 in the corresponding Toil run',x=NULL,y=NULL)+base+heat_style
save_fig('Fig08_Toil_gene_heatmap',p,17,9)

sel <- c('GBM_Cortex','GBM_BA9','THCA','LIHC')
samples <- samples[unique_donor_group==1L]; verify <- melt(samples,id.vars=c('run','project','group'),measure.vars=score_ids,variable.name='score'); verify <- verify[,.(n=.N,m=mean(value)),by=.(run,project,group,score)]
w <- dcast(verify,run+project+score~group,value.var=c('n','m')); v <- merge(ext,w,by=c('run','project','score'))
stopifnot(nrow(v)==nrow(ext),all(v$n_group2==v$n_GTEx),all(v$n_group1==ifelse(v$contrast==external[1],v$n_TCGA_adjacent,v$n_TCGA_tumor)),all(abs(v$mean_group2-v$m_GTEx)<1e-10),all(abs(v$mean_group1-ifelse(v$contrast==external[1],v$m_TCGA_adjacent,v$m_TCGA_tumor))<1e-10))
l <- melt(samples[project %chin% sel],id.vars=c('project','sample_id','group'),measure.vars=score_ids,variable.name='score'); setorder(l,project,score,group,sample_id)
l[,`:=`(score_label=score_factor(score),cohort=factor(project,levels=sel,labels=project_name(sel)),group_label=factor(group,levels=c('GTEx','TCGA_adjacent','TCGA_tumor'),labels=c('GTEx','Adjacent','Primary')))]
p <- ggplot(l,aes(group_label,value))+geom_boxplot(aes(fill=group_label),width=.55,alpha=.4,outlier.shape=NA)+geom_point(aes(colour=group_label),position=position_jitter(width=.16,height=0,seed=21),alpha=.48,size=.65)+scale_fill_manual(values=c('#0072B2','#009E73','#D55E00'),guide='none')+scale_colour_manual(values=c('#0072B2','#009E73','#D55E00'),guide='none')+facet_wrap(~cohort+score_label,ncol=3,scales='free_y')+labs(title='Sample-level Toil scores: GBM, THCA and LIHC',subtitle='Compare groups only within each panel; GBM tumor and adjacent samples recur across the two references',x=NULL,y='Rank score')+base
save_fig('Fig09_Toil_selected_sample_scores',p,11,10)

sex <- load_tab('HSP_GTEx_THCA_LIHC','toil_score_sex_sensitivity'); no_dupes(sex,c('project','contrast','score'))
a <- ext[run=='THCA/LIHC pilot',.(project,contrast,score,effect,CI95_low,CI95_high,FDR_external)]; a[,method:='Unadjusted']
b <- sex[,.(project,contrast,score,effect=effect_sex_standardized,CI95_low,CI95_high,FDR_external)]; b[,method:='Sex standardized']
stopifnot(nrow(merge(a,b,by=c('project','contrast','score')))==nrow(a),nrow(a)==nrow(b))
y <- rbind(a,b); y[,`:=`(score_label=score_factor(score),contrast_label=factor(contrast,levels=external,labels=contrasts),decision=fdr_class(FDR_external),axis_label=factor(method,levels=c('Sex standardized','Unadjusted')))];
p <- ggplot(y,aes(effect,axis_label,colour=method))+zero+ci()+geom_point(aes(shape=decision),size=2)+shape_q+scale_colour_manual(values=c('Unadjusted'='#596D7D','Sex standardized'='#0072B2'),guide='none')+facet_grid(project+contrast_label~score_label)+labs(title='THCA and LIHC: external scores after sex standardization',x='Difference in mean rank score (TCGA − GTEx)',y=NULL)+base
save_fig('Fig10_Toil_sex_sensitivity',p,12,6)

secondary <- c('tumor_vs_adjacent_paired_Toil','tumor_matched_subset_vs_GTEx')
z <- s[contrast %chin% secondary]; stopifnot(nrow(z)>0L,all(is.na(z$FDR_external)))
bridge_qc <- merge(z,qc[,.(run,project,n_pairs,n_GTEx)],by=c('run','project'))
stopifnot(nrow(bridge_qc)==nrow(z),all(bridge_qc$n_group1==bridge_qc$n_pairs),all(bridge_qc$n_group2==ifelse(bridge_qc$contrast==secondary[1],bridge_qc$n_pairs,bridge_qc$n_GTEx)))
z[,`:=`(score_label=score_factor(score),display=project_name(project),which=factor(contrast,levels=secondary,labels=c('Paired Toil: tumor − adjacent','Matched primary subset − GTEx')))]; z[,axis_label:=factor(display,levels=rev(project_levels))]
p <- ggplot(z,aes(effect,axis_label))+zero+ci()+geom_point(size=1.9,colour='#0072B2')+facet_grid(which~score_label)+labs(title='Secondary Toil contrasts on the matched TCGA subset',subtitle='Nominal 95% intervals; no external-family FDR classification for these contrasts',x='Mean rank-score difference',y=NULL)+base
save_fig('Fig11_Toil_matched_subset',p,11,8)
