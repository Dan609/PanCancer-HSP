# HSP14_pca_hsp.R
# Вход: checksum-verified GDC STAR counts via B10 manifest, data/panels/panel_HSP.tsv,
#       scripts/utils/hsp_paired_input.R
# Выход: results/HSP14/*.tsv, HSP14_*.pdf/png
# Установка: install.packages(c('vegan','permute','ggplot2','ggrepel','dplyr','tidyr','readr','circlize','here'));
#            BiocManager::install('ComplexHeatmap')

source('scripts/utils/hsp_paired_input.R')
full <- Sys.getenv('HSP14_FULL','0')=='1'
qc0 <- if(full) data.table::fread('results/hsp_network/tables/HSP11_QC.tsv') else NULL
cfg<-list(projects=hsp_projects(if(full)qc0$project else c('TCGA-BRCA','TCGA-KIRC','TCGA-LUAD')),dir_res=Sys.getenv('HSP14_OUT',if(full)'results/HSP14_full' else 'results/HSP14'))
suppressPackageStartupMessages({
  library(vegan); library(permute); library(ggplot2); library(ggrepel)
  library(readr); library(dplyr); library(tidyr); library(ComplexHeatmap); library(circlize)
})

par <- list(min_pairs = if(full)25 else 10, n_perm = hsp_envint('HSP_N_PERM',if(full)999L else 199L),
            n_boot = hsp_envint('HSP_N_BOOT',if(full)999L else 199L), n_pc = 5, top_load = 8,
            exclude_family_regex = '^HSF', min_cohorts_pan = 3, seed = 42)
set.seed(par$seed)
dir_out <- cfg$dir_res; dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

panel <- read_tsv('data/panels/panel_HSP.tsv', show_col_types = FALSE) %>%
  filter(!grepl(par$exclude_family_regex, family))
cpe_l<-list(); boot_l<-list()
boot_summary <- function(T,A,ix){
  X <- rbind(T[ix,,drop=FALSE],A[ix,,drop=FALSE]); v <- apply(X,2,sd); k <- v>0
  X <- scale(X[,k,drop=FALSE]); n <- length(ix)
  d <- X[seq_len(n),,drop=FALSE]-X[n+seq_len(n),,drop=FALSE]
  r2 <- n*sum(colMeans(d)^2)/(2*sum(X^2))
  ss <- svd(scale(T[ix,,drop=FALSE]-A[ix,,drop=FALSE],scale=FALSE),nu=0,nv=0)$d^2
  c(tissue_R2=r2,dPC1_fraction=ss[1]/sum(ss))
}

var_l <- list(); shift_l <- list(); perm_l <- list(); score_l <- list(); dvar_l <- list()
mean_delta <- list(); dload <- list(); fam_all <- character()

for (p in cfg$projects) {
  tryCatch({
    x <- hsp_load_paired(p, cfg, min_pairs = par$min_pairs); if (is.null(x)) next
    rk <- hsp_rank_matrix(x)
    gp <- panel[panel$ensembl_id %in% rownames(rk$u), ]; gp <- gp[order(gp$family, gp$symbol), ]
    UT <- rk$u[gp$ensembl_id, x$pairs$tumor, drop = FALSE]
    UA <- rk$u[gp$ensembl_id, x$pairs$adjacent, drop = FALSE]
    rownames(UT) <- rownames(UA) <- gp$symbol
    fam <- setNames(gp$family, gp$symbol)
    n <- ncol(UT)
    if(full) stopifnot(n==qc0[project==p,n])
    
    # гены без вариации внутри когорты не несут информации для PCA
    keepg <- apply(cbind(UT, UA), 1, sd) > 0
    UT <- UT[keepg, , drop = FALSE]; UA <- UA[keepg, , drop = FALSE]
    fam_all[names(fam)[keepg]] <- fam[keepg]
    U <- cbind(UT, UA)
    meta <- data.frame(sample = colnames(U), patient = factor(rep(x$pairs$patient, 2)),
                       cond = factor(rep(c('tumor', 'adjacent'), each = n), levels = c('adjacent', 'tumor')))
    message(p, ': ', n, ' пар, ', nrow(U), ' генов')
    
    ## (1) PCA панели по всем образцам когорты
    # БИОЛОГИЧЕСКИЙ СМЫСЛ: стандартизация по гену даёт каждому гену панели равный вклад, независимо от размера семейства
    X <- scale(t(U))
    pc <- prcomp(X, center = FALSE, scale. = FALSE)
    # Orient each axis by the loading with largest absolute magnitude for deterministic reporting.
    ss<-apply(pc$rotation,2,function(v)if(v[which.max(abs(v))]<0)-1 else 1)
    pc$x<-sweep(pc$x,2,ss,'*');pc$rotation<-sweep(pc$rotation,2,ss,'*')
    ve <- pc$sdev^2 / sum(pc$sdev^2); npc <- min(par$n_pc, length(ve))
    var_l[[p]] <- data.frame(project = p, pc = paste0('PC', seq_len(npc)), var_explained = ve[seq_len(npc)])
    sc <- cbind(meta, as.data.frame(pc$x[, seq_len(npc), drop = FALSE]))
    score_l[[p]] <- cbind(project = p, sc)
    
    ## (2) парный сдвиг по компонентам: опухоль минус норма того же пациента
    shift_l[[p]] <- bind_rows(lapply(seq_len(npc), function(k) {
      v <- pc$x[, k]
      d <- v[meta$cond == 'tumor'] - v[meta$cond == 'adjacent']
      obs <- mean(d)
      null <- replicate(par$n_perm, mean(d * sample(c(-1, 1), length(d), replace = TRUE)))
      data.frame(project = p, pc = paste0('PC', k), n = length(d), mean_shift = obs, d_std = obs / sd(d),
                 p_t = t.test(d)$p.value, p_wilcox = suppressWarnings(wilcox.test(d)$p.value),
                 p_perm = (1 + sum(abs(null) >= abs(obs))) / (par$n_perm + 1))
    }))
    
    ## PERMANOVA: перестановки меток только внутри пациента.
    ## Расстояния в пространстве стандартизованных rank features; эффект не отделяет
    ## сдвиг центра группы от различий дисперсии и не тестирует сетевые рёбра.
    dd <- dist(X)
    # Euclidean PERMANOVA after the paired blocking term: signed mean difference
    # determines tissue SS, while within-pair SS and total SS are invariant to swaps.
    dx <- X[seq_len(n),,drop=FALSE]-X[n+seq_len(n),,drop=FALSE]
    signs <- matrix(sample(c(-1,1),n*par$n_perm,replace=TRUE),nrow=par$n_perm)
    ss <- n*sum(colMeans(dx)^2)/2
    null_ss <- rowSums((signs %*% dx)^2)/(2*n)
    rem <- sum(dx^2)/2-ss
    r2 <- ss/sum(X^2); Fobs <- ss/(rem/(n-1))
    # Independently verify observed R2 and pseudo-F using vegan.
    ad <- adonis2(dd ~ patient + cond, data=meta, permutations=0, by='terms')
    stopifnot(isTRUE(all.equal(as.numeric(ad['cond','R2']),r2,tolerance=1e-9)),isTRUE(all.equal(as.numeric(ad['cond','F']),Fobs,tolerance=1e-9)))
    perm_l[[p]] <- data.frame(project=p,n_pairs=n,n_genes=ncol(X),R2=r2,F=Fobs,p=(1+sum(null_ss>=ss-1e-12))/(par$n_perm+1))
    if(full){
      t0 <- t(UT); a0 <- t(UA)
      stat <- boot_summary(t0,a0,seq_len(n)); stopifnot(abs(stat[1]-r2)<1e-10)
      reps <- replicate(par$n_boot,boot_summary(t0,a0,sample.int(n,replace=TRUE)))
      stopifnot(all(is.finite(reps)))
      ci <- t(apply(reps,1,quantile,c(.025,.975)))
      boot_l[[p]] <- data.frame(project=p,metric=names(stat),n_pairs=n,n_boot=par$n_boot,estimate=as.numeric(stat),ci_low=ci[,1],ci_high=ci[,2])
    }
    
    ## (3) PCA разностей: направление и неоднородность ответа между пациентами
    cpe<-hsp_cpe(x$pairs$tumor); ok<-is.finite(cpe)
    if(sum(ok)>=(if(full)15 else par$min_pairs) && sd(cpe[ok])>0){
      t0<-UT[,ok,drop=FALSE];a0<-UA[,ok,drop=FALSE]
      # Descriptive sensitivity of centered paired differences, using the same pairs and genes.
      # CPE is a tumor-derived pair-level proxy; this does not estimate adjacent purity
      # or provide a CPE-adjusted PERMANOVA. Tissue-wise slopes preserve mean shifts.
      raw<-t(t0-a0); adj<-t(hsp_residualize(t0,cpe[ok])-hsp_residualize(a0,cpe[ok]))
      stopifnot(max(abs(colMeans(raw)-colMeans(adj)))<1e-10)
      cpe_l[[p]]<-bind_rows(lapply(list(complete=raw,CPE_adjusted=adj),function(M){s<-svd(scale(M,scale=FALSE),nu=0,nv=0)$d^2;data.frame(project=p,n_pairs=nrow(M),n_genes=ncol(M),pc1_fraction=s[1]/sum(s),pc2_fraction=s[2]/sum(s),total_variance=sum(s)/(nrow(M)-1))}),.id='model')
    }
    D <- t(UT - UA)                                  # patients x genes
    md <- colMeans(D); mean_delta[[p]] <- md
    pd <- prcomp(D, center = TRUE, scale. = FALSE)
    vd <- pd$sdev^2 / sum(pd$sdev^2); nd <- min(3, length(vd))
    dvar_l[[p]] <- data.frame(project = p, pc = paste0('dPC', seq_len(nd)), var_explained = vd[seq_len(nd)])
    rot <- pd$rotation[, seq_len(nd), drop = FALSE]
    for (k in seq_len(nd)) if (isTRUE(cor(rot[, k], md) < 0)) rot[, k] <- -rot[, k]   # знак компоненты произволен
    dload[[p]] <- rot
  }, error = function(e) stop(p, ': ', conditionMessage(e),call.=FALSE))
}

if (length(score_l) == 0) stop('Нет результатов: проверьте data/raw и cfg$projects')

var_all <- bind_rows(var_l); shift_all <- bind_rows(shift_l); perm_all <- bind_rows(perm_l)
dvar_all <- bind_rows(dvar_l); sc_all <- bind_rows(score_l)
shift_all <- shift_all %>% group_by(pc) %>% mutate(fdr_perm = p.adjust(p_perm, 'BH')) %>% ungroup()
perm_all <- perm_all %>% mutate(fdr = p.adjust(p, 'BH'))
write_tsv(var_all, file.path(dir_out, 'HSP14_pca_variance.tsv'))
write_tsv(shift_all, file.path(dir_out, 'HSP14_pc_paired_shift.tsv'))
write_tsv(perm_all, file.path(dir_out, 'HSP14_permanova.tsv'))
write_tsv(dvar_all, file.path(dir_out, 'HSP14_delta_pca_variance.tsv'))
write_tsv(bind_rows(cpe_l),file.path(dir_out,'HSP14_cpe_sensitivity.tsv'))
stopifnot(identical(as.character(shift_all$project),rep(cfg$projects,each=par$n_pc)),identical(shift_all$pc,rep(paste0('PC',seq_len(par$n_pc)),length(cfg$projects))))
if(full) write_tsv(bind_rows(boot_l),file.path(dir_out,'HSP14_paired_bootstrap.tsv'))
writeLines(c(paste('Permutations:',par$n_perm),paste('Bootstrap:',if(full)par$n_boot else 0L),paste('Seed:',par$seed),paste('Projects:',paste(cfg$projects,collapse=','))),file.path(dir_out,'HSP14_run_parameters.txt'))

## ---- рисунки по когортам ----
sc_all <- sc_all %>% mutate(cancer = sub('^TCGA-', '', project)) %>% arrange(project, patient, cond)
g1 <- ggplot(sc_all, aes(PC1, PC2)) +
  geom_path(aes(group = interaction(project,patient)), colour = 'grey62', linewidth = 0.26, arrow = arrow(length = unit(1.25, 'mm'))) +
  geom_point(aes(colour = cond), size = 0.9) + facet_wrap(~ cancer, scales = 'free') +
  scale_colour_manual(values = c(adjacent = '#2166AC', tumor = '#B2182B'), name = NULL) +
  labs(title = 'PCA of the HSP panel (arrows: adjacent to tumor, same patient)') + theme_bw(base_size = 8)
ggsave(file.path(dir_out, 'HSP14_pca_paired_arrows.pdf'), g1, width = 12, height = 9)
ggsave(file.path(dir_out, 'HSP14_pca_paired_arrows.png'), g1, width = 12, height = 9, dpi = 300)

vv <- bind_rows(var_all %>% mutate(type = 'PCA, all samples'), dvar_all %>% mutate(type = 'PCA of tumor - adjacent')) %>%
  mutate(cancer = sub('^TCGA-', '', project))
g2 <- ggplot(vv, aes(pc, var_explained, fill = type)) + geom_col(position = 'dodge') + facet_wrap(~ cancer) +
  labs(x = NULL, y = 'Variance explained') + theme_bw(base_size = 8)
ggsave(file.path(dir_out, 'HSP14_scree.pdf'), g2, width = 12, height = 8)

## ---- (4) сравнение когорт: средний вектор сдвига генов ----
if (length(mean_delta) >= par$min_cohorts_pan) {
  common <- Reduce(intersect, lapply(mean_delta, names))
  M <- t(sapply(mean_delta, function(v) v[common]))             # когорты x гены
  cosine <- function(A) { nA <- sqrt(rowSums(A^2)); (A %*% t(A)) / (nA %o% nA) }
  short <- sub('^TCGA-', '', rownames(M))
  CS <- cosine(M); dimnames(CS) <- list(short, short)
  SP <- cor(t(M), method = 'spearman'); dimnames(SP) <- list(short, short)
  write_tsv(as.data.frame(CS) %>% tibble::rownames_to_column('cohort'), file.path(dir_out, 'HSP14_cohort_cosine.tsv'))
  write_tsv(as.data.frame(SP) %>% tibble::rownames_to_column('cohort'), file.path(dir_out, 'HSP14_cohort_spearman.tsv'))
  
  # PCA когорт: без центрирования PC1 отражает общий для когорт сдвиг; с центрированием - различия между когортами
  pcM <- prcomp(M, center = TRUE, scale. = FALSE)
  veM <- pcM$sdev^2 / sum(pcM$sdev^2)
  sv <- svd(M); ve_unc <- sv$d^2 / sum(sv$d^2)
  write_tsv(data.frame(pc = paste0('PC', seq_along(veM)), centered = veM,
                       uncentered = ve_unc[seq_along(veM)]), file.path(dir_out, 'HSP14_pan_pca_variance.tsv'))
  
  sM <- as.data.frame(pcM$x[, 1:2, drop = FALSE]); sM$cancer <- short
  lo <- as.data.frame(pcM$rotation[, 1:2, drop = FALSE]); lo$gene <- rownames(lo); lo$family <- fam_all[lo$gene]
  lo$mag <- sqrt(lo$PC1^2 + lo$PC2^2)
  top <- lo[order(-lo$mag), ][seq_len(min(par$top_load, nrow(lo))), ]
  mult <- 0.8 * max(abs(sM[, 1:2])) / max(abs(top[, c('PC1', 'PC2')]))
  g3 <- ggplot() +
    geom_segment(data = top, aes(x = 0, y = 0, xend = PC1 * mult, yend = PC2 * mult, colour = family),
                 arrow = arrow(length = unit(1.5, 'mm'))) +
    geom_text_repel(data = top, aes(PC1 * mult, PC2 * mult, label = gene, colour = family), size = 2.8) +
    geom_point(data = sM, aes(PC1, PC2), size = 2) +
    geom_text_repel(data = sM, aes(PC1, PC2, label = cancer), size = 3.2) +
    labs(x = sprintf('PC1 (%.0f%%)', 100 * veM[1]), y = sprintf('PC2 (%.0f%%)', 100 * veM[2]),
         title = 'Cohorts by mean paired shift of HSP genes (rank units)') + theme_bw(base_size = 10)
  ggsave(file.path(dir_out, 'HSP14_pan_cancer_biplot.pdf'), g3, width = 8, height = 6.5)
  ggsave(file.path(dir_out, 'HSP14_pan_cancer_biplot.png'), g3, width = 8, height = 6.5, dpi = 300)
  
  col_c <- colorRamp2(c(-1, 0, 1), c('#2166AC', 'white', '#B2182B'))
  pdf(file.path(dir_out, 'HSP14_cohort_similarity.pdf'), width = 6, height = 5.5)
  draw(Heatmap(CS, name = 'cosine', col = col_c, column_title = 'Cosine similarity of mean shift vectors'))
  dev.off()
  
  # нагрузки dPC1 по когортам (знак выровнен по среднему сдвигу)
  L1 <- sapply(dload, function(r) r[common, 1]); colnames(L1) <- sub('^TCGA-', '', colnames(L1))
  fv <- factor(fam_all[common], levels = unique(fam_all[common]))
  lim <- max(abs(L1), na.rm = TRUE)
  pdf(file.path(dir_out, 'HSP14_delta_pc1_loadings.pdf'), width = 7, height = 12)
  draw(Heatmap(L1, name = 'dPC1 loading', col = colorRamp2(c(-lim, 0, lim), c('#2166AC', 'white', '#B2182B')),
               row_split = fv, cluster_rows = FALSE, row_names_gp = grid::gpar(fontsize = 5),
               row_title_gp = grid::gpar(fontsize = 8)))
  dev.off()
  write_tsv(as.data.frame(L1) %>% tibble::rownames_to_column('gene'), file.path(dir_out, 'HSP14_delta_pc1_loadings.tsv'))
} else message('Меньше ', par$min_cohorts_pan, ' когорт: сравнение когорт пропущено')

writeLines(capture.output(sessionInfo()), file.path(dir_out, 'sessionInfo_HSP14.txt'))
message('HSP14 завершён')