#!/usr/bin/env Rscript
# HSP23: градиент LGG→GBM, контраст с контролем, выживаемость, метаанализ, координация семейств
# Библиотеки: install.packages(c("here","data.table","survival","metafor"))
# Вход: results/cgga/cgga_score_samples.tsv, cgga_family_scores.tsv
# Выход: results/cgga/cgga_{grade_gradient,control_contrast,cox,cox_meta,family_coordination,pair_corr}.tsv
suppressPackageStartupMessages({library(here); library(data.table); library(survival)})
here::i_am("scripts/HSP23_cgga_contrasts_survival.R")
if (!requireNamespace("metafor", quietly = TRUE)) stop("install.packages('metafor')")
out <- Sys.getenv("CGGA_OUT_DIR", here("results", "cgga")); set.seed(20261213)
sc <- fread(file.path(out, "cgga_score_samples.tsv")); fam <- fread(file.path(out, "cgga_family_scores.tsv"))
tag <- Sys.getenv("CGGA_SCORE_SUFFIX", "")
scores <- paste0(c("HSP_family_balanced", "HSF1_curated", "ER_UPR_Hallmark"), tag)
tum <- sc[group != "control" & prs == "Primary"]   # рецидивы изменены терапией — вне основного анализа

# 1. Градиент GBM vs LGG внутри IDH-страт
grad <- rbindlist(lapply(unique(tum$cohort), function(co) rbindlist(lapply(c("Wildtype", "Mutant"), function(st) rbindlist(lapply(scores, function(s) {
  d <- tum[cohort == co & idh == st & !is.na(age) & !is.na(gender)]
  if (sum(d$grade4) < 10 || sum(!d$grade4) < 10) return(NULL)
  f <- lm(reformulate(c("grade4", "age", "gender"), s), data = d); ci <- confint(f)["grade4TRUE", ]
  data.table(cohort = co, idh = st, score = s, n_GBM = sum(d$grade4), n_LGG = sum(!d$grade4),
             beta = coef(f)[["grade4TRUE"]], lo = ci[1], hi = ci[2], p = summary(f)$coefficients["grade4TRUE", 4])
}))))))
# 2. Контраст с non-glioma контролем (смешан с батчем => только чувствительный анализ)
ctl <- rbindlist(lapply(unique(sc$cohort), function(co) rbindlist(lapply(c("GBM", "LGG"), function(g) rbindlist(lapply(scores, function(s) {
  a <- sc[cohort == co & group == g & prs == "Primary", get(s)]; b <- sc[cohort == co & group == "control", get(s)]
  w <- wilcox.test(a, b, conf.int = TRUE, exact = FALSE)
  data.table(cohort = co, tumor_group = g, score = s, n_tumor = length(a), n_control = length(b),
             hl_shift = unname(w$estimate), lo = w$conf.int[1], hi = w$conf.int[2], p = w$p.value, batch_confounded = TRUE)
}))))))
# 3. Cox на 1 SD скора (скорректирован по возрасту, полу, IDH, grade — клиническая модель)
cox <- rbindlist(lapply(unique(tum$cohort), function(co) rbindlist(lapply(c("all", "IDHwt_GBM"), function(sub) rbindlist(lapply(scores, function(s) {
  d <- tum[cohort == co & !is.na(os) & os > 0 & !is.na(censor) & !is.na(age) & !is.na(idh) & !is.na(gender)]
  if (sub == "IDHwt_GBM") d <- d[idh == "Wildtype" & grade4 & (is.na(codel) | codel != "Codel")]
  if (nrow(d) < 50 || sum(d$censor) < 20) return(NULL)
  d[, z := as.numeric(scale(get(s)))]
  rhs <- if (sub == "all") c("z", "age", "gender", "idh", "grade4") else c("z", "age", "gender")
  f <- tryCatch(coxph(reformulate(rhs, response = "Surv(os, censor)"), data = d), error = function(e) NULL)
  if (is.null(f)) return(NULL)
  k <- summary(f)$coefficients["z", ]
  data.table(cohort = co, subset = sub, score = s, n = nrow(d), events = sum(d$censor), logHR = k[["coef"]], se = k[["se(coef)"]],
             HR = exp(k[["coef"]]), lo = exp(k[["coef"]] - 1.96 * k[["se(coef)"]]), hi = exp(k[["coef"]] + 1.96 * k[["se(coef)"]]), p = k[["Pr(>|z|)"]])
}))))))
meta <- cox[, if (.N >= 2L) {
  r <- do.call(metafor::rma, list(yi = as.numeric(logHR), sei = as.numeric(se), method = "DL"))
  list(k = .N, HR = exp(r$b[1]), lo = exp(r$ci.lb), hi = exp(r$ci.ub), p = r$pval, I2 = r$I2) }, by = .(subset, score)]
# 4. Координация семейств: средний Фишер-z по 28 парам (аналог метрики рукописи, но только в опухолях)
fams <- setdiff(names(fam), c("cohort", "sample_id"))
zmean <- function(M) { R <- cor(M, method = "spearman"); mean(atanh(R[upper.tri(R)])) }
ft <- merge(fam, tum[, .(cohort, sample_id, idh, grade4, codel)], by = c("cohort", "sample_id"))
coord <- rbindlist(lapply(unique(ft$cohort), function(co) rbindlist(lapply(c("all", "IDHwt_GBM"), function(sub) {
  d <- ft[cohort == co]; if (sub == "IDHwt_GBM") d <- d[idh == "Wildtype" & grade4 & (is.na(codel) | codel != "Codel")]
  M <- as.matrix(d[, ..fams]); if (nrow(M) < 30) return(NULL)
  b <- replicate(1000, zmean(M[sample(nrow(M), replace = TRUE), ]))
  data.table(cohort = co, subset = sub, n = nrow(M), mean_fisher_z = zmean(M), lo = quantile(b, .025), hi = quantile(b, .975))
}))))
pairs <- rbindlist(lapply(unique(ft$cohort), function(co) { M <- as.matrix(ft[cohort == co, ..fams]); R <- cor(M, method = "spearman")
  ix <- which(upper.tri(R), arr.ind = TRUE)
  data.table(cohort = co, fam1 = fams[ix[, 1]], fam2 = fams[ix[, 2]], rho = R[ix], z = atanh(R[ix])) }))
for (n in c("grad", "ctl", "cox", "meta", "coord", "pairs")) message(n, ": ", nrow(get(n)), " строк")
nm <- c(grad = "grade_gradient", ctl = "control_contrast", cox = "cox", meta = "cox_meta", coord = "family_coordination", pairs = "pair_corr")
for (n in names(nm)) fwrite(get(n), file.path(out, paste0("cgga_", nm[[n]], tag, ".tsv")), sep = "\t")