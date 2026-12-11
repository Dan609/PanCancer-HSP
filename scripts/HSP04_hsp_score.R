# HSP04: HSP-score (mean z-score и ssGSEA) и сравнение tumor vs normal
# Выход: results/HSP_score_per_sample.tsv, results/HSP_score_by_cancer.tsv
# Установка: BiocManager::install(c('GSVA','SummarizedExperiment')) (GSVA >= 1.50)
source(here::here('00_config.R'))
suppressPackageStartupMessages({library(SummarizedExperiment); library(GSVA); library(readr); library(dplyr)})
panel <- read_tsv(file.path(cfg$dir_panels, 'panel_HSP_checked.tsv'), show_col_types = FALSE) %>% filter(valid_symbol)
sets <- list(HSP_all = panel$ensembl_id)
out <- list(); stats <- list()
for (p in cfg$projects) {
  f <- file.path(cfg$dir_raw, paste0(p, '_se.rds'))
  if (!file.exists(f)) next
  tryCatch({
    se <- readRDS(f)
    se <- se[, se$sample_type %in% c('Primary Tumor', 'Solid Tissue Normal')]
    m <- assay(se, 'unstranded')
    rownames(m) <- sub('[.].*', '', rownames(m))
    m <- m[!duplicated(rownames(m)), ]
    lcpm <- log2(t(t(m) / colSums(m)) * 1e6 + 1)
    lcpm <- lcpm[rowSums(lcpm > 0) > 0.2 * ncol(lcpm), ]
    g <- intersect(panel$ensembl_id, rownames(lcpm))
    # БИОЛОГИЧЕСКИЙ СМЫСЛ: z-score по гену внутри когорты убирает вклад базовой экспрессии, остаётся относительный сдвиг
    z <- t(scale(t(lcpm[g, , drop = FALSE])))
    ss <- gsva(ssgseaParam(lcpm, sets))
    d <- data.frame(sample = colnames(lcpm), project = p, group = ifelse(se$sample_type == 'Primary Tumor', 'Tumor', 'Normal'), hsp_z = colMeans(z), hsp_ssgsea = as.numeric(ss['HSP_all', ]), n_genes = length(g))
    out[[p]] <- d
    if (length(unique(d$group)) == 2 && min(table(d$group)) >= cfg$min_normal) {
      stats[[p]] <- data.frame(project = p, delta_z = mean(d$hsp_z[d$group == 'Tumor']) - mean(d$hsp_z[d$group == 'Normal']), p_wilcox = wilcox.test(hsp_z ~ group, data = d)$p.value)
    }
  }, error = function(e) message('FAIL ', p, ': ', conditionMessage(e)))
}
st <- bind_rows(stats) %>% mutate(fdr = p.adjust(p_wilcox, 'BH')) %>% arrange(desc(delta_z))
write_tsv(bind_rows(out), file.path(cfg$dir_res, 'HSP_score_per_sample.tsv'))
write_tsv(st, file.path(cfg$dir_res, 'HSP_score_by_cancer.tsv'))
