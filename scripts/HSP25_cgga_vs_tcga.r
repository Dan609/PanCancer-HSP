#!/usr/bin/env Rscript
# HSP25: CGGA vs TCGA/Toil concordance table (SAP endpoints E1-E4)
# Run from the repository root after HSP22-HSP24:
#   Rscript --vanilla scripts/HSP25_cgga_vs_tcga.R
# Libraries: install.packages(c("here", "data.table"))
# Inputs (existing files):
#   results/cgga/cgga_{control_contrast,cox,cox_meta,family_coordination,pair_corr,rna_protein_concordance,
#                      hsp_phospho_rows,protein_score_samples}.tsv   (HSP22-HSP24)
#   results/hsp_followup/tables/HSP08_{cox_score,pooled}.tsv          (HSP08; override: HSP_FOLLOWUP_TABLES)
#   results/hsp_network/tables/HSP11_cohort_edges.tsv                 (HSP11; override: HSP_NET_TABLES)
#   **/toil_hsp_score_contrasts.tsv under results/                    (B12/B14; override root: HSP_TOIL_ROOT)
# Outputs:
#   manuscript/tables/cgga_vs_tcga_concordance.tsv   long table: one row per CGGA estimate x comparator
#   results/cgga/HSP25_provenance.txt                MD5 of inputs + sessionInfo
suppressPackageStartupMessages({library(here); library(data.table)})
here::i_am("scripts/HSP25_cgga_vs_tcga.R")
set.seed(20261213)

cgga_dir <- Sys.getenv("CGGA_OUT_DIR", here("results", "cgga"))
fu_dir   <- Sys.getenv("HSP_FOLLOWUP_TABLES", here("results", "hsp_followup", "tables"))
net_dir  <- Sys.getenv("HSP_NET_TABLES", here("results", "hsp_network", "tables"))
toil_root <- Sys.getenv("HSP_TOIL_ROOT", here("results"))
out_tab  <- here("manuscript", "tables", "cgga_vs_tcga_concordance.tsv")
dir.create(dirname(out_tab), recursive = TRUE, showWarnings = FALSE)

# 0. SAP должен быть закоммичен ДО просмотра результатов (предрегистрация)
sap_ok <- tryCatch(length(system2("git", c("log", "--oneline", "-1", "--", "manuscript/submission/CGGA_SAP.md"),
                                  stdout = TRUE, stderr = FALSE)) > 0, error = function(e) FALSE, warning = function(w) FALSE)
if (!sap_ok && Sys.getenv("CGGA_SKIP_SAP_CHECK") != "1")
  stop("manuscript/submission/CGGA_SAP.md не закоммичен. Закоммитьте SAP или задайте CGGA_SKIP_SAP_CHECK=1 и внесите запись в раздел 9 SAP.")

need <- function(f) { if (!file.exists(f)) stop("Нет файла: ", f, " (запустите предыдущие скрипты)"); f }
rd   <- function(f) fread(need(f))
opt  <- function(f) if (file.exists(f)) fread(f) else { message("Нет референса: ", f); NULL }
clip <- function(r) pmax(-.999999, pmin(.999999, r))
used <- character()
use  <- function(f) { used <<- c(used, f); f }

# Одна строка итоговой таблицы. lg=TRUE: знак сравнивается на логарифмической шкале (отношения рисков)
mkrow <- function(endpoint, cohort, subset, metric, comparator, scale, est, lo, hi, ref, rlo, rhi, note = "", lg = FALSE) {
  f <- if (lg) log else identity
  data.table(endpoint = endpoint, cgga_cohort = cohort, cgga_subset = subset, metric = metric, comparator = comparator,
             scale = scale, cgga_est = est, cgga_lo = lo, cgga_hi = hi, ref_est = ref, ref_lo = rlo, ref_hi = rhi,
             sign_concordant = if (is.finite(est) && is.finite(ref)) sign(f(est)) == sign(f(ref)) else NA,
             ci_overlap = if (all(is.finite(c(lo, hi, rlo, rhi)))) lo <= rhi && rlo <= hi else NA, note = note)
}
rows <- list()

# E1: контраст «опухоль - контроль без глиомы» против Toil (tumor_vs_GTEx). БИОЛОГИЧЕСКИЙ СМЫСЛ:
# проверяем направление, а не величину; контроль CGGA смешан с батчем, поэтому batch_confounded=TRUE
tf <- list.files(toil_root, pattern = "^toil_hsp_score_contrasts\\.tsv$", recursive = TRUE, full.names = TRUE)
toil <- if (length(tf)) rbindlist(lapply(tf, function(f) { x <- fread(use(f)); x[, toil_file := sub(paste0(here(), "/"), "", f, fixed = TRUE)]; x[contrast == "tumor_vs_GTEx"] }), fill = TRUE) else NULL
cc <- rd(use(file.path(cgga_dir, "cgga_control_contrast.tsv")))
if (is.null(toil) || !nrow(toil)) message("E1: нет Toil-контрастов tumor_vs_GTEx под ", toil_root)
for (i in seq_len(nrow(cc))) {
  r <- cc[i]; tm <- if (!is.null(toil)) toil[grepl(r$tumor_group, project) & score == r$score] else data.table()
  if (!nrow(tm)) { rows[[length(rows) + 1L]] <- mkrow("E1", r$cohort, r$tumor_group, r$score, "Toil: нет проекта", "rank units (HL shift)", r$hl_shift, r$lo, r$hi, NA_real_, NA_real_, NA_real_, "нет референса"); next }
  for (j in seq_len(nrow(tm)))
    rows[[length(rows) + 1L]] <- mkrow("E1", r$cohort, r$tumor_group, r$score, sprintf("Toil:%s (%d/%d)", tm$project[j], tm$n_group1[j], tm$n_group2[j]),
      "rank units (HL shift)", r$hl_shift, r$lo, r$hi, tm$effect[j], tm$CI95_low[j], tm$CI95_high[j], "CGGA: batch_confounded; разные universe", FALSE)
}

# E2: HR на 1 SD HSP_family_balanced против HSP08 (Adjusted)
cx <- rd(use(file.path(cgga_dir, "cgga_cox.tsv"))); cm <- rd(use(file.path(cgga_dir, "cgga_cox_meta.tsv")))
cs <- opt(use(file.path(fu_dir, "HSP08_cox_score.tsv"))); po <- opt(use(file.path(fu_dir, "HSP08_pooled.tsv")))
refs <- data.table(comparator = character(), ref = numeric(), rlo = numeric(), rhi = numeric())
if (!is.null(cs)) refs <- rbind(refs, cs[model == "Adjusted" & cancer %chin% c("GBM", "LGG"), .(comparator = paste0("TCGA-", cancer, " (n=", n, ", events=", events, ")"), ref = HR, rlo = lo, rhi = hi)])
if (!is.null(po)) refs <- rbind(refs, po[model == "Adjusted", .(comparator = paste0("TCGA pooled REML (k=", k, ")"), ref = HR, rlo = HR_lo, rhi = HR_hi)])
sv <- rbind(cx[score == "HSP_family_balanced", .(cohort, subset, HR, lo, hi)], cm[score == "HSP_family_balanced", .(cohort = "CGGA_pooled_DL", subset, HR, lo, hi)])
if (!nrow(refs)) message("E2: референсы HSP08 не найдены")
for (i in seq_len(nrow(sv))) for (j in seq_len(max(1L, nrow(refs)))) {
  rr <- if (nrow(refs)) refs[j] else data.table(comparator = "нет референса", ref = NA_real_, rlo = NA_real_, rhi = NA_real_)
  rows[[length(rows) + 1L]] <- mkrow("E2", sv$cohort[i], sv$subset[i], "HSP_family_balanced HR per 1 SD", rr$comparator, "HR", sv$HR[i], sv$lo[i], sv$hi[i], rr$ref, rr$rlo, rr$rhi, "adjusted Cox", TRUE)
}

# E3: координация семейств. Метрика рукописи (опухоль минус прилежащая) в CGGA не оценима => только tumor-only
ed <- opt(use(file.path(net_dir, "HSP11_cohort_edges.tsv")))
co <- rd(use(file.path(cgga_dir, "cgga_family_coordination.tsv"))); pc <- rd(use(file.path(cgga_dir, "cgga_pair_corr.tsv")))
if (!is.null(ed)) {
  pj <- ed[, .(zbar = mean(atanh(clip(rho_tumor)))), by = project]
  for (i in seq_len(nrow(co))) rows[[length(rows) + 1L]] <- mkrow("E3", co$cohort[i], co$subset[i], "mean Fisher z, 28 family pairs (tumor only)",
    sprintf("TCGA tumors: median of %d cohorts (range as interval)", nrow(pj)), "Fisher z", co$mean_fisher_z[i], co$lo[i], co$hi[i], median(pj$zbar), min(pj$zbar), max(pj$zbar),
    "не реплика разности опухоль-норма")
  ed[, key := paste(pmin(family1, family2), pmax(family1, family2), sep = "|")]
  tp <- ed[, .(tcga_rho = mean(rho_tumor)), by = key]
  for (co_i in unique(pc$cohort)) {
    p <- pc[cohort == co_i]; p[, key := paste(pmin(fam1, fam2), pmax(fam1, fam2), sep = "|")]; m <- merge(p, tp, by = "key")
    rows[[length(rows) + 1L]] <- mkrow("E3", co_i, "all", sprintf("Spearman agreement of %d pair correlations", nrow(m)), "TCGA mean tumor pair rho", "Spearman rho",
      cor(m$rho, m$tcga_rho, method = "spearman"), NA_real_, NA_real_, NA_real_, NA_real_, NA_real_, "структура связей между семействами")
  }
}

# E4: РНК-белок (описательно, без TCGA-референса)
cn <- rd(use(file.path(cgga_dir, "cgga_rna_protein_concordance.tsv"))); ph <- rd(use(file.path(cgga_dir, "cgga_hsp_phospho_rows.tsv")))
ps <- rd(use(file.path(cgga_dir, "cgga_protein_score_samples.tsv")))
rows[[length(rows) + 1L]] <- mkrow("E4", "CCell_4083", "all", sprintf("RNA-protein rho, %d panel genes (median; IQR)", nrow(cn)), "descriptive", "Spearman rho",
  median(cn$rho), quantile(cn$rho, .25), quantile(cn$rho, .75), NA_real_, NA_real_, NA_real_, sprintf("FDR<0.05: %d/%d", sum(cn$FDR < .05, na.rm = TRUE), nrow(cn)))
for (fm in unique(cn$family)) { z <- cn[family == fm]; rows[[length(rows) + 1L]] <- mkrow("E4", "CCell_4083", fm, sprintf("RNA-protein rho, family %s", fm), "descriptive", "Spearman rho",
  median(z$rho), min(z$rho), max(z$rho), NA_real_, NA_real_, NA_real_, sprintf("n genes=%d (interval = min-max)", nrow(z))) }
rows[[length(rows) + 1L]] <- mkrow("E4", "CCell_4083", "all", "RNA_HSP vs PROT_HSP score rho", "descriptive", "Spearman rho",
  suppressWarnings(cor(ps$RNA_HSP, ps$PROT_HSP, method = "spearman", use = "complete.obs")), NA_real_, NA_real_, NA_real_, NA_real_, NA_real_, sprintf("n=%d", nrow(ps)))
rows[[length(rows) + 1L]] <- mkrow("E4", "CCell_4083", "all", "HSF1 phospho rows in table", "descriptive", "count", sum(ph$hsf1_related), NA_real_, NA_real_, NA_real_, NA_real_, NA_real_, "наличие строк не означает активность HSF1")

res <- rbindlist(rows, fill = TRUE); stopifnot(nrow(res) > 0L)
fwrite(res, out_tab, sep = "\t", na = "NA")
sm <- res[!is.na(sign_concordant), .(comparisons = .N, sign_concordant = sum(sign_concordant), interval_consistent = sum(ci_overlap, na.rm = TRUE), interval_evaluable = sum(!is.na(ci_overlap))), by = endpoint]
print(sm)
writeLines(c(paste("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), paste(unname(tools::md5sum(unique(used))), basename(unique(used))), capture.output(sessionInfo())),
           file.path(cgga_dir, "HSP25_provenance.txt"))
message("Записано: ", out_tab, " (", nrow(res), " строк)")
