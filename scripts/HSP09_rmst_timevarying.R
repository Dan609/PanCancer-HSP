# HSP09_rmst_timevarying.R
# Вход: results/HSP_score_per_sample.tsv (HSP04); клиника GDC (кэш data/clinical из HSP08 или загрузка)
# Выход: results/HSP09_rmst_by_cancer.tsv, HSP09_pooled.tsv,
#        results/figures/HSP09_schoenfeld.pdf, HSP09_meta_forest_rmst_{unadjusted,adjusted}.{pdf,png}
# Установка: install.packages(c('survRM2','metafor','survival','readr','dplyr','ggplot2','here'));
#            BiocManager::install('TCGAbiolinks')

source(here::here('00_config.R'))
suppressPackageStartupMessages({ library(readr); library(dplyr); library(survival) })
for (pk in c('survRM2', 'metafor')) if (!requireNamespace(pk, quietly = TRUE)) stop('Установите пакет: ', pk)

par <- list(min_events = 20, tau_years = 5, split_years = 2, os_cap_years = 10,
            min_cov_frac = 0.7, min_events_period = 10, cache_dir = here::here('data', 'clinical'))
dir.create(par$cache_dir, recursive = TRUE, showWarnings = FALSE)
dir_fig <- file.path(cfg$dir_res, 'figures'); dir.create(dir_fig, recursive = TRUE, showWarnings = FALSE)

f_score <- file.path(cfg$dir_res, 'HSP_score_per_sample.tsv'); stopifnot(file.exists(f_score))
scores <- read_tsv(f_score, show_col_types = FALSE) %>% filter(group == 'Tumor')

# ---- Клиника (та же подготовка, что в HSP08) ---------------------------
get_clin <- function(p) {
  out <- file.path(par$cache_dir, paste0(p, '_clinical.rds'))
  if (file.exists(out)) return(readRDS(out))
  cl <- TCGAbiolinks::GDCquery_clinic(project = p, type = 'clinical'); saveRDS(cl, out); cl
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
           event = ifelse(!is.na(time) & time > cap, 0L, event), time = pmin(time, cap),
           stage = sub('^Stage ([IV]+).*$', '\\1', stage_raw),
           stage = ifelse(stage %in% c('I', 'II', 'III', 'IV'), stage, NA)) %>%
    distinct(patient, .keep_all = TRUE)
}

# ---- Оценка по одному раку ---------------------------------------------
analyze <- function(d) {
  d$x_sd <- as.numeric(scale(d$hsp_z))
  # БИОЛОГИЧЕСКИЙ СМЫСЛ: High/Low по медиане внутри рака - сопоставимые группы для RMST
  d$arm <- as.integer(d$hsp_z >= median(d$hsp_z))
  fit <- coxph(Surv(time, event) ~ x_sd, data = d)
  zph <- tryCatch(cox.zph(fit), error = function(e) NULL)
  p_ph <- if (!is.null(zph)) zph$table['x_sd', 'p'] else NA_real_
  
  tau <- min(par$tau_years, min(tapply(d$time, d$arm, max)) / 365.25)
  r <- survRM2::rmst2(time = d$time / 365.25, status = d$event, arm = d$arm, tau = tau)
  u <- r$unadjusted.result[1, ]       # разность RMST (High - Low)
  ur <- r$unadjusted.result[2, ]      # отношение RMST (High / Low)
  out <- data.frame(n = nrow(d), events = sum(d$event), n_high = sum(d$arm == 1), n_low = sum(d$arm == 0),
                    tau_years = tau, HR_cont = exp(coef(fit)[['x_sd']]), p_PH = p_ph,
                    rmst_high = unname(r$RMST.arm1$rmst[1]), rmst_low = unname(r$RMST.arm0$rmst[1]),
                    d_rmst = u[[1]], d_lo = u[[2]], d_hi = u[[3]], p_rmst = u[[4]],
                    rmst_ratio = ur[[1]], ratio_lo = ur[[2]], ratio_hi = ur[[3]],
                    d_rmst_adj = NA_real_, adj_lo = NA_real_, adj_hi = NA_real_, p_rmst_adj = NA_real_,
                    HR_early = NA_real_, HR_late = NA_real_, p_early = NA_real_, p_late = NA_real_)
  
  ra <- NULL
  cov <- data.frame(row.names = seq_len(nrow(d)))
  if (mean(!is.na(d$age)) >= par$min_cov_frac) cov$age <- d$age
  if (mean(!is.na(d$stage)) >= par$min_cov_frac && n_distinct(na.omit(d$stage)) > 1) cov$stage <- factor(d$stage)
  if (n_distinct(na.omit(d$gender)) > 1) cov$gender <- factor(d$gender)
  if (ncol(cov) > 0) {
    cc <- complete.cases(cov)
    dc <- d[cc, ]
    if (sum(dc$event) >= par$min_events && n_distinct(dc$arm) == 2) {
      X <- model.matrix(~ ., data = cov[cc, , drop = FALSE])[, -1, drop = FALSE]
      tau2 <- min(par$tau_years, min(tapply(dc$time, dc$arm, max)) / 365.25)
      ra <- tryCatch(survRM2::rmst2(time = dc$time / 365.25, status = dc$event, arm = dc$arm, tau = tau2, covariates = X),
                     error = function(e) NULL)
      if (!is.null(ra)) {
        ar <- ra$adjusted.result; i <- which(rownames(ar) == 'arm'); if (length(i) == 0) i <- 2
        out$d_rmst_adj <- ar[i, 'coef']; out$adj_lo <- ar[i, 'lower .95']
        out$adj_hi <- ar[i, 'upper .95']; out$p_rmst_adj <- ar[i, 'p']
      }
    }
  }
  
  ds <- survSplit(Surv(time, event) ~ x_sd, data = d[, c('time', 'event', 'x_sd')],
                  cut = par$split_years * 365.25, episode = 'per')
  ev <- tapply(ds$event, ds$per, sum)
  if (length(ev) == 2 && all(ev >= par$min_events_period)) {
    f2 <- coxph(Surv(tstart, time, event) ~ x_sd:strata(per) + strata(per), data = ds)
    s2 <- summary(f2)
    out$HR_early <- s2$conf.int[1, 1]; out$HR_late <- s2$conf.int[2, 1]
    out$p_early <- s2$coefficients[1, 5]; out$p_late <- s2$coefficients[2, 5]
  }
  list(row = out, zph = zph, hr = exp(coef(fit)[['x_sd']]), rmst_obj = r, rmst_adj_obj = ra,
       data = d[, intersect(c('patient', 'hsp_z', 'arm', 'time', 'event', 'age', 'gender', 'stage'), names(d))])
}

res <- list(); zphs <- list()
for (p in sort(unique(scores$project))) {
  tryCatch({
    clin <- prep_clin(get_clin(p))
    st <- scores %>% filter(project == p) %>% mutate(patient = substr(sample, 1, 12)) %>%
      arrange(sample) %>% distinct(patient, .keep_all = TRUE)
    d <- inner_join(st, clin, by = 'patient') %>% filter(!is.na(time), time > 0, !is.na(event))
    if (sum(d$event) < par$min_events) { message('мало событий: ', p); next }
    a <- analyze(d)
    res[[p]] <- cbind(project = p, a$row); zphs[[p]] <- a
  }, error = function(e) message('FAIL ', p, ': ', conditionMessage(e)))
}
tab <- bind_rows(res)
if (nrow(tab) == 0) stop('Нет типов рака с достаточным числом событий')
tab <- tab %>% mutate(fdr_rmst = p.adjust(p_rmst, 'BH'), ph_violated = !is.na(p_PH) & p_PH < 0.05) %>% arrange(d_rmst)
write_tsv(tab, file.path(cfg$dir_res, 'HSP09_rmst_by_cancer.tsv'))

# ---- Сохранение результатов RMST --------------------------------------
# 1. Полные объекты rmst2 (для повторного анализа без пересчёта)
rmst_objs <- lapply(zphs, function(a) list(unadjusted = a$rmst_obj, adjusted = a$rmst_adj_obj))
saveRDS(rmst_objs, file.path(cfg$dir_res, 'HSP09_rmst_objects.rds'))

# 2. Данные на уровне пациента (позволяют менять разбиение без повторной подготовки клиники)
patient_data <- bind_rows(lapply(names(zphs), function(p) cbind(project = p, zphs[[p]]$data)))
write_tsv(patient_data, file.path(cfg$dir_res, 'HSP09_rmst_patient_data.tsv'))

# 3. Кривые KM с закрашенной площадью RMST (survRM2::plot.rmst2)
pdf(file.path(dir_fig, 'HSP09_rmst_curves.pdf'), width = 7, height = 5.5)
for (p in names(zphs)) {
  tryCatch({
    plot(zphs[[p]]$rmst_obj, xlab = 'Years', ylab = 'Overall survival', col = 'black',
         col.RMST = 'grey70', col.RMTL = 'orange', density = 40, angle = 85)
    title(main = sprintf('%s: dRMST = %.2f y (tau = %.1f y), p = %.3g', p,
                         tab$d_rmst[tab$project == p], tab$tau_years[tab$project == p], tab$p_rmst[tab$project == p]), cex.main = 0.9)
  }, error = function(e) message('нет графика RMST для ', p, ': ', conditionMessage(e)))
}
dev.off()

# 4. Сводный график dRMST по типам рака
library(ggplot2)
gd <- tab %>% mutate(cancer = sub('^TCGA-', '', project), sig = ifelse(fdr_rmst < cfg$fdr, 'FDR<0.05', 'ns'))
gd$cancer <- factor(gd$cancer, levels = gd$cancer[order(gd$d_rmst)])
pg <- ggplot(gd, aes(d_rmst, cancer, colour = sig)) +
  geom_vline(xintercept = 0, linetype = 2) + geom_pointrange(aes(xmin = d_lo, xmax = d_hi)) +
  scale_colour_manual(values = c('FDR<0.05' = '#B2182B', ns = 'grey50')) +
  labs(x = 'Delta RMST, years (High - Low HSP score)', y = NULL, colour = NULL,
       caption = paste0('tau = min(', par$tau_years, ' y, minimal max follow-up per arm)')) +
  theme_bw(base_size = 11)
ggsave(file.path(dir_fig, 'HSP09_delta_rmst_by_cancer.pdf'), pg, width = 7, height = 0.3 * nrow(gd) + 2)
ggsave(file.path(dir_fig, 'HSP09_delta_rmst_by_cancer.png'), pg, width = 7, height = 0.3 * nrow(gd) + 2, dpi = 300)

# ---- Диаграммы Шенфельда ----------------------------------------------
pdf(file.path(dir_fig, 'HSP09_schoenfeld.pdf'), width = 6, height = 5)
for (p in names(zphs)) if (!is.null(zphs[[p]]$zph)) {
  plot(zphs[[p]]$zph, main = paste0(p, ' (PH p=', signif(tab$p_PH[tab$project == p], 2), ')'))
  abline(h = log(zphs[[p]]$hr), lty = 2, col = 'red')
}
dev.off()

# ---- Мета-анализ ΔRMST -------------------------------------------------
meta_rmst <- function(est, lo, hi, project, n, ev, stub, title) {
  ok <- is.finite(est) & is.finite(lo) & is.finite(hi)
  if (sum(ok) < 3) { message('Мета-анализ ', stub, ': k < 3'); return(NULL) }
  sei <- (hi[ok] - lo[ok]) / (2 * qnorm(0.975))
  m <- metafor::rma(est[ok], sei, method = 'REML')
  slab <- paste0(sub('^TCGA-', '', project[ok]), ' (n=', n[ok], ', e=', ev[ok], ')')
  draw <- function() {
    metafor::forest(m, slab = slab, order = order(m$yi), refline = 0, cex = 0.8,
                    xlab = 'Delta RMST, years (High - Low HSP score)', header = c('Cancer', 'Delta RMST [95% CI]'),
                    mlab = sprintf('RE model (I2 = %.0f%%, tau2 = %.3f)', m$I2, m$tau2))
    mtext(title, side = 3, line = 1, font = 2)
  }
  h <- 0.28 * sum(ok) + 3.5
  pdf(file.path(dir_fig, paste0(stub, '.pdf')), width = 8, height = h); draw(); dev.off()
  png(file.path(dir_fig, paste0(stub, '.png')), width = 8, height = h, units = 'in', res = 300); draw(); dev.off()
  data.frame(model = stub, k = m$k, d_rmst = m$b[1], lo = m$ci.lb, hi = m$ci.ub, p = m$pval, I2 = m$I2, tau2 = m$tau2, Q_p = m$QEp)
}
pooled <- bind_rows(
  meta_rmst(tab$d_rmst, tab$d_lo, tab$d_hi, tab$project, tab$n, tab$events, 'HSP09_meta_forest_rmst_unadjusted', 'Delta RMST: unadjusted'),
  meta_rmst(tab$d_rmst_adj, tab$adj_lo, tab$adj_hi, tab$project, tab$n, tab$events, 'HSP09_meta_forest_rmst_adjusted', 'Delta RMST: adjusted')
)
if (nrow(pooled) > 0) write_tsv(pooled, file.path(cfg$dir_res, 'HSP09_pooled.tsv'))

writeLines(capture.output(sessionInfo()), file.path(cfg$dir_res, 'sessionInfo_HSP09.txt'))
message('HSP09 завершён: ', nrow(tab), ' типов рака; нарушение PH: ', sum(tab$ph_violated))