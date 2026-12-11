#!/usr/bin/env Rscript
# Run from the repository root, or pass PROJECT_ROOT [FIGURE_OUT_DIR].
self <- sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE))
source(file.path(dirname(normalizePath(self,mustWork=TRUE)),'B15_HSP_plot_helpers.R'))
f <- 'HSP_Paired_TCGA'
inv <- load_tab(f,'tcga_paired_cohort_inventory'); qc <- load_tab(f,'tcga_run_qc')
tests <- load_tab(f,'tcga_score_paired_tests'); genes <- load_tab(f,'tcga_de_HSP')
stopifnot(sum(inv$candidate_pairs)==715,sum(inv$ambiguous_pairs)==16,sum(qc[tier=='primary',n_pairs])==668,sum(qc[tier=='exploratory',n_pairs])==17)
stopifnot(all(inv$unambiguous_pairs+inv$ambiguous_pairs==inv$candidate_pairs))
no_dupes(tests,c('project','score')); no_dupes(genes,c('project','ensembl_id'))
stopifnot(all(genes$ensembl_id %in% panel_genes()$ensembl_id),all(genes[, .N, project]$N==nrow(panel_genes())))
order_projects <- inv[order(-unambiguous_pairs,project),project]
inv[,obs_order:=revfactor(order_projects)[match(project,order_projects)]]
inv[,included:=fifelse(project %in% qc[tier=='primary',project],unambiguous_pairs,0L)]
inv[,exploratory:=fifelse(project %in% qc[tier=='exploratory',project],unambiguous_pairs,0L)]
inv[,below_threshold:=unambiguous_pairs-included-exploratory]
counts <- melt(inv,id.vars='obs_order',measure.vars=c('included','exploratory','below_threshold','ambiguous_pairs'),variable.name='status',value.name='cases')
counts[,status:=factor(status,levels=c('included','exploratory','below_threshold','ambiguous_pairs'),labels=c('Primary','Exploratory','Below threshold','Ambiguous files'))]
p <- ggplot(counts,aes(cases,obs_order,fill=status))+geom_col(position=position_stack(reverse=TRUE))+scale_fill_manual(values=c('#0072B2','#E69F00','#999999','#CC79A7'),name=NULL)+labs(title='TCGA matched tumor–normal case inventory',x='Cases with both tissue types',y=NULL)+base
save_fig('Fig01_TCGA_pair_inventory',p,8,8)

tests[,`:=`(score_label=score_factor(score),axis_label=factor(project,levels=rev(order_projects)),decision=fdr_class(FDR_score_primary_pan))]
p <- ggplot(tests,aes(mean_paired_delta,axis_label))+zero+ci()+geom_point(aes(shape=decision),size=2)+shape_q+facet_wrap(~score_label,nrow=1)+labs(title='Paired TCGA score effects',x='Mean paired rank-score difference (tumor − adjacent)',y=NULL)+base
save_fig('Fig02_TCGA_score_forest',p,11,6)

genes[,`:=`(gene=gene_axis(ensembl_id),axis_label=factor(project,levels=rev(order_projects)),value=fifelse(tested==TRUE,logFC,NA_real_))]
p <- ggplot(genes,aes(gene,axis_label))+geom_tile(aes(fill=value))+geom_vline(xintercept=family_breaks(),colour='grey50',linewidth=.25)+geom_point(data=genes[!is.na(FDR_HSP_primary_pan)&FDR_HSP_primary_pan<.05],size=.34,colour='black')+heat_fill(2,'log2FC')+labs(title='Paired TCGA HSP expression changes',subtitle='Grey: not tested; dot: primary pan-cancer BH FDR < 0.05',x=NULL,y=NULL)+base+heat_style
save_fig('Fig03_TCGA_gene_heatmap',p,16,6)

s <- load_tab(f,'tcga_score_samples'); no_dupes(s,c('project','case_id','condition'))
stopifnot(setequal(s$condition,c('normal','tumor')),all(s[,.N,by=.(project,case_id)]$N==2L))
ss <- melt(s,id.vars=c('project','case_id','condition'),measure.vars=score_ids,variable.name='score')
d <- dcast(ss,project+case_id+score~condition,value.var='value'); d[,delta:=tumor-normal]
verify <- merge(d[,.(delta_check=mean(delta),n_check=.N),by=.(project,score)],tests,by=c('project','score'))
stopifnot(nrow(verify)==nrow(tests),all(verify$n_check==verify$n_pairs),all(abs(verify$delta_check-verify$mean_paired_delta)<1e-10))
d[,`:=`(score_label=score_factor(score),axis_label=factor(project,levels=rev(order_projects)))]; setorder(d,project,score,case_id)
p <- ggplot(d,aes(delta,axis_label))+zero+geom_boxplot(outlier.shape=NA,width=.54,fill='grey93',colour='grey35',linewidth=.35)+geom_point(aes(colour=score_label),position=position_jitter(width=0,height=.17,seed=21),size=.85,alpha=.55)+scale_colour_manual(values=score_cols,guide='none')+facet_wrap(~score_label,nrow=1)+labs(title='Patient-level TCGA paired changes',x='Within-patient rank-score difference (tumor − adjacent)',y=NULL)+base
save_fig('Fig04_TCGA_patient_deltas',p,12,6)

sens <- load_tab(f,'tcga_score_sensitivity'); no_dupes(sens,c('project','score'))
sens[,`:=`(score_label=score_factor(score),axis_label=factor(project,levels=rev(order_projects)),decision=fdr_class(wilcoxon_q_primary_pan),stable=factor(fifelse(LOO_sign_stable==TRUE,'Same sign','Sign not stable'),levels=c('Same sign','Sign not stable'))) ]
p <- ggplot(sens,aes(mean_delta,axis_label))+zero+geom_segment(aes(x=LOO_min_mean,xend=LOO_max_mean,yend=axis_label,colour=stable),linewidth=.65)+geom_point(aes(shape=decision),size=1.8)+shape_q+scale_colour_manual(values=c('Same sign'='#0072B2','Sign not stable'='#D55E00'),name='Leave-one-pair-out')+facet_wrap(~score_label,nrow=1)+labs(title='Paired score sensitivity to individual patients',subtitle='Segments are leave-one-pair-out ranges, not confidence intervals; shape reflects signed-rank BH',x='Rank-score difference (tumor − adjacent)',y=NULL)+base
save_fig('Fig05_TCGA_score_sensitivity',p,11,6)
