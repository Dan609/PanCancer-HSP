# HSP04: HSP-score (семейно-сбалансированный), HSF1-score (узкий набор) и ER/UPR-score - раздельно
# Вход: data/raw/<project>_se.rds (HSP02), panel_HSP_checked.tsv (HSP01), опционально panel_HSP.gmt
# Выход: results/HSP_score_per_sample.tsv; results/HSP_score_by_cancer.tsv (hsp_z, формат для HSP05);
#        results/HSP_scores_all_by_cancer.tsv (все оценки)
# Установка: BiocManager::install(c('GSVA','SummarizedExperiment')) (GSVA >= 1.50); install.packages('tidyr')
# ОГРАНИЧЕНИЕ: bulk RNA-seq score не доказывает активность HSF1 и опухолево-клеточное происхождение сигнала.
source(here::here('00_config.R'))
suppressPackageStartupMessages({library(SummarizedExperiment); library(GSVA); library(readr); library(dplyr)})
par <- list(
  exclude_family_regex = '^HSF',   # транскрипционные регуляторы не входят в шаперонный score
  hsf1_set = 'HSF1_narrow',        # имя набора в panel_HSP.gmt (проверьте по списку наборов в логе)
  upr_set  = 'UPR',
  upr_default = c('HSPA5','HSP90B1','HYOU1','DNAJB9','DNAJB11','DNAJC3','XBP1','ATF6','ERN1','EIF2AK3','DDIT3','ATF4'),
  min_genes = 3
)
panel <- read_tsv(file.path(cfg$dir_panels, 'panel_HSP_checked.tsv'), show_col_types = FALSE) %>% filter(valid_symbol)
chap <- panel %>% filter(!grepl(par$exclude_family_regex, family))
read_gmt <- function(f) { l <- strsplit(readLines(f), '\t'); setNames(lapply(l, function(x) x[-(1:2)]), vapply(l, `[`, '', 1)) }
gmt <- if (file.exists(cfg$gmt_file)) read_gmt(cfg$gmt_file) else list()
if (length(gmt) > 0) message('Наборы GMT: ', paste(names(gmt), collapse = ', '))
hsf1_syms <- gmt[[par$hsf1_set]]
if (is.null(hsf1_syms)) warning('Набор ', par$hsf1_set, ' не найден в GMT: hsf1_z будет NA')
upr_syms <- if (!is.null(gmt[[par$upr_set]])) gmt[[par$upr_set]] else par$upr_default
fam <- split(chap$ensembl_id, chap$family)

out <- list(); stats_all <- list()
for (p in cfg$projects) {
  f <- file.path(cfg$dir_raw, paste0(p, '_se.rds'))
  if (!file.exists(f)) next
  tryCatch({
    se <- readRDS(f)
    se <- se[, se$sample_type %in% c('Primary Tumor', 'Solid Tissue Normal')]
    m <- assay(se, 'unstranded')
    ens <- sub('[.].*', '', rownames(m)); sym <- rowData(se)$gene_name
    dup <- duplicated(ens); m <- m[!dup, ]; ens <- ens[!dup]; sym <- sym[!dup]; rownames(m) <- ens
    lcpm <- log2(t(t(m) / colSums(m)) * 1e6 + 1)
    to_ens <- function(s) { e <- ens[match(s, sym)]; unique(e[!is.na(e)]) }
    sets <- list(hsf1 = if (!is.null(hsf1_syms)) to_ens(hsf1_syms) else character(0), upr = to_ens(upr_syms))
    need <- unique(c(unlist(fam), unlist(sets)))
    g <- intersect(need, rownames(lcpm))
    g <- g[rowSums(lcpm[g, , drop = FALSE] > 0) > 0.2 * ncol(lcpm)]
    # БИОЛОГИЧЕСКИЙ СМЫСЛ: z-score по гену внутри когорты убирает базовую экспрессию; семейства усредняются отдельно,
    # затем семейства - с равными весами (48 из 108 генов панели - DNAJ, плоское среднее отражало бы в основном DNAJ)
    z <- t(scale(t(lcpm[g, , drop = FALSE])))
    mz <- function(e) { e <- intersect(e, rownames(z)); if (length(e) < par$min_genes) rep(NA_real_, ncol(z)) else colMeans(z[e, , drop = FALSE]) }
    fam_means <- sapply(fam, mz)
    hsp_z <- rowMeans(fam_means, na.rm = TRUE)
    expr_ok <- lcpm[rowSums(lcpm > 0) > 0.2 * ncol(lcpm), ]
    ss <- gsva(ssgseaParam(expr_ok, list(HSP_chaperome = chap$ensembl_id), minSize = par$min_genes))
    d <- data.frame(sample = colnames(lcpm), patient = substr(colnames(lcpm), 1, 12), project = p,
                    group = ifelse(se$sample_type == 'Primary Tumor', 'Tumor', 'Normal'),
                    hsp_z = as.numeric(hsp_z), hsp_z_flat = as.numeric(mz(chap$ensembl_id)),
                    hsf1_z = as.numeric(mz(sets$hsf1)), upr_z = as.numeric(mz(sets$upr)),
                    hsp_ssgsea = as.numeric(ss['HSP_chaperome', ]),
                    n_genes = length(intersect(chap$ensembl_id, rownames(z))), stringsAsFactors = FALSE)
    out[[p]] <- d
    comp <- function(v) {
      dd <- d[!is.na(d[[v]]), ]
      if (nrow(dd) == 0 || n_distinct(dd$group) < 2) return(NULL)
      first <- dd %>% arrange(sample) %>% group_by(patient, group) %>% slice(1) %>% ungroup()
      pr <- first %>% group_by(patient) %>% filter(n_distinct(group) == 2) %>% ungroup()
      npairs <- n_distinct(pr$patient)
      if (npairs >= cfg$min_pairs) {
        w <- tidyr::pivot_wider(pr[, c('patient', 'group', v)], names_from = group, values_from = dplyr::all_of(v))
        data.frame(project = p, score = v, design = 'paired', primary = TRUE, n = npairs,
                   delta = mean(w$Tumor - w$Normal), p = suppressWarnings(wilcox.test(w$Tumor, w$Normal, paired = TRUE)$p.value))
      } else if (min(table(dd$group)) >= cfg$min_normal) {
        data.frame(project = p, score = v, design = 'unpaired_secondary', primary = FALSE, n = nrow(dd),
                   delta = mean(dd[[v]][dd$group == 'Tumor']) - mean(dd[[v]][dd$group == 'Normal']),
                   p = suppressWarnings(wilcox.test(as.formula(paste(v, '~ group')), data = dd)$p.value))
      } else NULL
    }
    stats_all[[p]] <- bind_rows(lapply(c('hsp_z', 'hsp_z_flat', 'hsf1_z', 'upr_z', 'hsp_ssgsea'), comp))
    rm(se, m, lcpm, z, expr_ok); gc()
  }, error = function(e) message('FAIL ', p, ': ', conditionMessage(e)))
}
st <- bind_rows(stats_all) %>% group_by(score, design) %>% mutate(fdr = p.adjust(p, 'BH')) %>% ungroup()
main <- st %>% filter(score == 'hsp_z') %>%
  transmute(project, design, primary, n, delta_z = delta, p_wilcox = p, fdr) %>% arrange(desc(delta_z))
write_tsv(bind_rows(out), file.path(cfg$dir_res, 'HSP_score_per_sample.tsv'))
write_tsv(main, file.path(cfg$dir_res, 'HSP_score_by_cancer.tsv'))
write_tsv(st, file.path(cfg$dir_res, 'HSP_scores_all_by_cancer.tsv'))
