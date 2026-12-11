# HSP08_survival.R
# Вход: results/HSP_score_per_sample.tsv (HSP04); GDC clinical (интернет, кэш); для генов — data/raw/<project>_se.rds (HSP02)
# Выход: results/HSP08_cox_score.tsv, HSP08_pooled.tsv, HSP08_cox_critical_genes.tsv,
#        results/figures/HSP08_KM_by_cancer.pdf, HSP08_forest.{pdf,png}, HSP08_gene_hr_heatmap.{pdf,png}
# Установка: BiocManager::install(c('TCGAbiolinks','SummarizedExperiment'));
#            install.packages(c('survival','survminer','metafor','readr','dplyr','tidyr','ggplot2','here'))

source(here::here('00_config.R'))
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(survival); library(ggplot2)
})
have_surviver <- requireNamespace('survminer', quietly = TRUE)
have_metafor  <- requireNamespace('metafor', quietly = TRUE)

par <- list(
  min_events   = 20,
  os_cap_years = 10,
  min_cov_frac = 0.7,       # минимальная полнота ковариаты для включения в модель
  run_genes    = TRUE,
  cache_dir    = here::here('data', 'clinical'),
  critical = c('HSF1','CDC37','STIP1','BAG3','HSP90AA1','HSP90AB1','HSP90B1','TRAP1',
               'HSPA1A','HSPA1B','HSPA5','HSPA8','HSPA2','HSPA6','HSPB1','CRYAB',
               'HSPD1','HSPH1','CCT6A','DNAJB1','DNAJC9')
)
f_crit <- file.path(cfg$dir_panels, 'panel_HSP_critical.tsv')
if (file.exists(f_crit)) par$critical <- unique(read_tsv(f_crit, show_col_types = FALSE)$symbol)
dir.create(par$cache_dir, recursive = TRUE, showWarnings = FALSE)
dir_fig <- file.path(cfg$dir_res, 'figures'); dir.create(dir_fig, recursive = TRUE, showWarnings = FALSE)

f_score <- file.path(cfg$dir_res, 'HSP_score_per_sample.tsv')
stopifnot(file.exists(f_score))
scores <- read_tsv(f_score, show_col_types = FALSE) %>% filter(group == 'Tumor')

# ---- 1. Клиника --------------------------------------------------------
get_clin <- function(p) {
  out <- file.path(par$cache_dir, paste0(p, '_clinical.rds'))
  if (file.exists(out)) return(readRDS(out))
  cl <- TCGAbiolinks::GDCquery_clinic(project = p, type = 'clinical')
  saveRDS(cl, out); cl
}
prep_clin <- function(cl) {
  g <- function(n) if (n %in% names(cl)) cl[[n]] else rep(NA, nrow(cl))
  id <- if ('submitter_id' %in% names(cl)) cl$submitter_id else g('bcr_patient_barcode')
  cap <- par$os_cap_years * 365.25
  data.frame(patient = id, vital = as.character(g('vital_status')),
             d_death = suppressWarnings(as.numeric(g('days_to_death'))),
             d_fu = suppressWarnings(as.numeric(g('days_to_last_follow_up'))),
             age = suppressWarnings(as.numeric(g('age_at_diagnosis'))) / 365.25,
             gender = as.character(g('gender')), stage_raw = as.character(g('ajcc_pathologic_stage')),
             stringsAsFactors = FALSE) %>%
    mutate(event = as.integer(tolower(vital) == 'dead'),
           time = ifelse(event == 1, d_death, d_fu),
           event = ifelse(!is.na(time) & time > cap, 0L, event),
           time = pmin(time, cap),
           stage = sub('^Stage ([IV]+).*$', '\\1', stage_raw),
           stage = ifelse(stage %in% c('I', 'II', 'III', 'IV'), stage, NA)) %>%
    distinct(patient, .keep_all = TRUE)
}

# ---- 2. Cox по одному предиктору --------------------------------------
cox_one <- function(d, x) {
  d$x_sd <- as.numeric(scale(d[[x]]))
  f1 <- coxph(Surv(time, event) ~ x_sd, data = d)
  s1 <- summary(f1)
  covs <- c()
  if (mean(!is.na(d$age)) >= par$min_cov_frac) covs <- c(covs, 'age')
  if (mean(!is.na(d$stage)) >= par$min_cov_frac && n_distinct(na.omit(d$stage)) > 1) covs <- c(covs, 'factor(stage)')
  if (n_distinct(na.omit(d$gender)) > 1) covs <- c(covs, 'factor(gender)')
  res_adj <- c(NA, NA, NA, NA, NA)
  if (length(covs) > 0) {
    vars <- c('time', 'event', 'x_sd', intersect(c('age', 'stage', 'gender'), gsub('factor\\(|\\)', '', covs)))
    dcc <- d[complete.cases(d[, vars]), ]
    if (sum(dcc$event) >= par$min_events) {
      f2 <- tryCatch(coxph(as.formula(paste('Surv(time, event) ~ x_sd +', paste(covs, collapse = ' + '))), data = dcc), error = function(e) NULL)
      if (!is.null(f2)) {
        s2 <- summary(f2)
        ph <- tryCatch(cox.zph(f2)$table['x_sd', 'p'], error = function(e) NA_real_)
        res_adj <- c(s2$conf.int['x_sd', 1], s2$conf.int['x_sd', 3], s2$conf.int['x_sd', 4], s2$coefficients['x_sd', 5], ph)
      }
    }
  }
  data.frame(n = nrow(d), events = sum(d$event),
             HR = s1$conf.int[1, 1], lo = s1$conf.int[1, 3], hi = s1$conf.int[1, 4],
             se_logHR = s1$coefficients[1, 3], p = s1$coefficients[1, 5],
             HR_adj = res_adj[1], lo_adj = res_adj[2], hi_adj = res_adj[3], p_adj = res_adj[4], p_PH_adj = res_adj[5])
}

# ---- 3. Цикл по типам рака: HSP-score + KM ----------------------------
# БИОЛОГИЧЕСКИЙ СМЫСЛ: HR на 1 SD сопоставим между типами рака; KM по медиане
# нужен только для визуализации, статистические выводы - по непрерывному Cox.
res <- list(); clin_cache <- list(); km_plots <- list()
for (p in sort(unique(scores$project))) {
  tryCatch({
    clin <- prep_clin(get_clin(p)); clin_cache[[p]] <- clin
    st <- scores %>% filter(project == p) %>% mutate(patient = substr(sample, 1, 12)) %>%
      arrange(sample) %>% distinct(patient, .keep_all = TRUE)
    d <- inner_join(st, clin, by = 'patient') %>% filter(!is.na(time), time > 0, !is.na(event))
    if (sum(d$event) < par$min_events) { message('мало событий: ', p, ' (', sum(d$event), ')'); next }
    res[[p]] <- cbind(project = p, cox_one(d, 'hsp_z'))
    d$grp <- factor(ifelse(d$hsp_z >= median(d$hsp_z), 'High', 'Low'), levels = c('Low', 'High'))
    if (have_surviver) {
      fit <- survfit(Surv(time / 365.25, event) ~ grp, data = d)
      km_plots[[p]] <- survminer::ggsurvplot(fit, data = d, pval = TRUE, risk.table = TRUE, title = p,
                                             xlab = 'Years', legend.title = 'HSP score')
    }
  }, error = function(e) message('FAIL ', p, ': ', conditionMessage(e)))
}
cox_tab <- bind_rows(res)
if (nrow(cox_tab) == 0) stop('Нет типов рака с достаточным числом событий')
cox_tab <- cox_tab %>% mutate(fdr = p.adjust(p, 'BH'), fdr_adj = p.adjust(p_adj, 'BH')) %>% arrange(desc(HR))
write_tsv(cox_tab, file.path(cfg$dir_res, 'HSP08_cox_score.tsv'))

if (length(km_plots) > 0) {
  pdf(file.path(dir_fig, 'HSP08_KM_by_cancer.pdf'), width = 7, height = 7)
  for (k in km_plots) print(k)
  dev.off()
}


# ---- 4. Мета-анализ и forest plots ------------------------------------
# SE логарифма HR восстанавливаем из 95% ДИ: se = (log(hi) - log(lo)) / (2 * 1.96)
meta_fit <- function(tab, hr, lo, hi) {
  ok <- is.finite(tab[[hr]]) & is.finite(tab[[lo]]) & is.finite(tab[[hi]]) & tab[[hr]] > 0 & tab[[lo]] > 0
  t <- tab[ok, , drop = FALSE]
  if (nrow(t) < 3) return(NULL)
  yi <- log(t[[hr]]); sei <- (log(t[[hi]]) - log(t[[lo]])) / (2 * qnorm(0.975))
  list(t = t, m = metafor::rma(yi, sei, method = 'REML'))
}
draw_meta <- function(fit, slab, title) {
  m <- fit$m
  metafor::forest(m, slab = slab, order = order(m$yi), atransf = exp, refline = 0, cex = 0.8,
                  xlab = 'HR per 1 SD of HSP score', header = c('Cancer', 'HR [95% CI]'),
                  mlab = sprintf('RE model (I2 = %.0f%%, tau2 = %.3f)', m$I2, m$tau2))
  mtext(title, side = 3, line = 1, font = 2)
}
save_dev <- function(stub, w, h, fun) {
  pdf(file.path(dir_fig, paste0(stub, '.pdf')), width = w, height = h); fun(); dev.off()
  png(file.path(dir_fig, paste0(stub, '.png')), width = w, height = h, units = 'in', res = 300); fun(); dev.off()
}
pooled_row <- function(fit, label) {
  m <- fit$m
  egger <- if (m$k >= 10) tryCatch(metafor::regtest(m)$pval, error = function(e) NA_real_) else NA_real_
  data.frame(model = label, k = m$k, HR = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub),
             p = m$pval, I2 = m$I2, tau2 = m$tau2, Q_p = m$QEp, egger_p = egger)
}

pooled <- NULL; pooled_tab <- NULL
if (have_metafor) {
  specs <- list(univariate = c('HR', 'lo', 'hi'), adjusted = c('HR_adj', 'lo_adj', 'hi_adj'))
  rows <- list()
  for (nm in names(specs)) {
    fit <- meta_fit(cox_tab, specs[[nm]][1], specs[[nm]][2], specs[[nm]][3])
    if (is.null(fit)) { message('Мета-анализ ', nm, ': меньше 3 типов рака'); next }
    t <- fit$t
    slab <- paste0(sub('^TCGA-', '', t$project), ' (n=', t$n, ', e=', t$events, ')')
    h <- 0.28 * nrow(t) + 3.5
    save_dev(paste0('HSP08_meta_forest_', nm), 8, h, function() draw_meta(fit, slab, paste('HSP score and OS:', nm)))
    # БИОЛОГИЧЕСКИЙ СМЫСЛ: leave-one-out показывает, держится ли общий вывод на одном типе рака
    l1 <- as.data.frame(metafor::leave1out(fit$m))
    l1$cancer <- sub('^TCGA-', '', t$project)
    l1 <- l1 %>% mutate(HR = exp(estimate), lo = exp(ci.lb), hi = exp(ci.ub)) %>% arrange(HR)
    l1$cancer <- factor(l1$cancer, levels = rev(l1$cancer))
    gl <- ggplot(l1, aes(HR, cancer)) + geom_vline(xintercept = exp(fit$m$b[1]), linetype = 2) +
      geom_pointrange(aes(xmin = lo, xmax = hi)) + scale_x_log10() +
      labs(x = 'Pooled HR without the indicated cancer', y = NULL, title = paste('Leave-one-out:', nm)) + theme_bw(base_size = 11)
    ggsave(file.path(dir_fig, paste0('HSP08_meta_leave1out_', nm, '.pdf')), gl, width = 7, height = 0.3 * nrow(l1) + 2)
    ggsave(file.path(dir_fig, paste0('HSP08_meta_leave1out_', nm, '.png')), gl, width = 7, height = 0.3 * nrow(l1) + 2, dpi = 300)
    rows[[nm]] <- pooled_row(fit, nm)
  }
  pooled_tab <- bind_rows(rows)
  if (nrow(pooled_tab) > 0) { write_tsv(pooled_tab, file.path(cfg$dir_res, 'HSP08_pooled.tsv')); pooled <- pooled_tab[1, ] }
} else message('metafor не установлен: мета-анализ пропущен')

fp <- cox_tab %>% mutate(cancer = sub('^TCGA-', '', project), sig = ifelse(fdr < cfg$fdr, 'FDR<0.05', 'ns'))
fp$cancer <- factor(fp$cancer, levels = rev(fp$cancer))
gf <- ggplot(fp, aes(HR, cancer, colour = sig)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = lo, xmax = hi)) +
  scale_x_log10() + scale_colour_manual(values = c('FDR<0.05' = '#B2182B', ns = 'grey50')) +
  labs(x = 'HR per 1 SD of HSP score (OS, univariate)', y = NULL, colour = NULL,
       caption = if (!is.null(pooled)) sprintf('Pooled HR %.2f (%.2f-%.2f), I2 = %.0f%%', pooled$HR, pooled$lo, pooled$hi, pooled$I2) else '') +
  theme_bw(base_size = 11)
ggsave(file.path(dir_fig, 'HSP08_forest.pdf'), gf, width = 7, height = 0.3 * nrow(fp) + 2)
ggsave(file.path(dir_fig, 'HSP08_forest.png'), gf, width = 7, height = 0.3 * nrow(fp) + 2, dpi = 300)

# ---- 5. Критические гены: Cox по log2CPM ------------------------------
if (par$run_genes) {
  suppressPackageStartupMessages(library(SummarizedExperiment))
  panel <- read_tsv(file.path(cfg$dir_panels, 'panel_HSP_checked.tsv'), show_col_types = FALSE) %>%
    filter(valid_symbol, symbol %in% par$critical)
  gres <- list()
  for (p in names(clin_cache)) {
    f <- file.path(cfg$dir_raw, paste0(p, '_se.rds'))
    if (!file.exists(f)) next
    tryCatch({
      se <- readRDS(f); se <- se[, se$sample_type == 'Primary Tumor']
      m <- assay(se, 'unstranded'); rownames(m) <- sub('[.].*', '', rownames(m))
      m <- m[!duplicated(rownames(m)), ]
      lcpm <- log2(t(t(m) / colSums(m)) * 1e6 + 1)
      g <- intersect(panel$ensembl_id, rownames(lcpm))
      ex <- as.data.frame(t(lcpm[g, , drop = FALSE])); colnames(ex) <- panel$symbol[match(g, panel$ensembl_id)]
      ex$sample <- rownames(ex); ex$patient <- substr(ex$sample, 1, 12)
      ex <- ex %>% arrange(sample) %>% distinct(patient, .keep_all = TRUE)
      d <- inner_join(ex, clin_cache[[p]], by = 'patient') %>% filter(!is.na(time), time > 0, !is.na(event))
      if (sum(d$event) < par$min_events) next
      for (s in setdiff(colnames(ex), c('sample', 'patient'))) {
        if (sd(d[[s]]) == 0) next
        gres[[paste(p, s)]] <- cbind(project = p, symbol = s, cox_one(d, s))
      }
      rm(se, m, lcpm); gc()
    }, error = function(e) message('FAIL genes ', p, ': ', conditionMessage(e)))
  }
  gt <- bind_rows(gres)
  if (nrow(gt) > 0) {
    gt <- gt %>% mutate(fdr = p.adjust(p, 'BH'))
    write_tsv(gt, file.path(cfg$dir_res, 'HSP08_cox_critical_genes.tsv'))
    gt$cancer <- sub('^TCGA-', '', gt$project)
    gt$star <- ifelse(gt$fdr < 0.001, '***', ifelse(gt$fdr < 0.01, '**', ifelse(gt$fdr < 0.05, '*', '')))
    lim <- max(abs(log(gt$HR)), na.rm = TRUE)
    gh <- ggplot(gt, aes(cancer, symbol, fill = log(HR))) + geom_tile(colour = 'white') +
      geom_text(aes(label = star), size = 3) +
      scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B', limits = c(-lim, lim), name = 'log(HR)/SD') +
      labs(x = NULL, y = NULL) + theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    ggsave(file.path(dir_fig, 'HSP08_gene_hr_heatmap.pdf'), gh, width = 9, height = 6)
    ggsave(file.path(dir_fig, 'HSP08_gene_hr_heatmap.png'), gh, width = 9, height = 6, dpi = 300)
  }
}
writeLines(capture.output(sessionInfo()), file.path(cfg$dir_res, 'sessionInfo_HSP08.txt'))
message('HSP08 завершён')