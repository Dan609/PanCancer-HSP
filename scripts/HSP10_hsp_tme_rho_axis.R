# HSP10_hsp_tme_rho_axis.R
# Вход: results/HSP_score_per_sample.tsv (HSP04); data/panels/panel_HSP_checked.tsv (HSP01);
#       data/raw/<project>_se.rds (HSP02); опционально data/panels/tme_signatures.gmt (Track E)
# Выход: results/HSP10_signature_scores.tsv, HSP10_correlations_by_cancer.tsv, HSP10_pooled_correlations.tsv,
#        results/figures/HSP10_pooled_heatmap.{pdf,png}, HSP10_cancer_heatmap.{pdf,png}
# Установка: BiocManager::install(c('GSVA','SummarizedExperiment','TCGAbiolinks'));
#            install.packages(c('metafor','readr','dplyr','tidyr','ggplot2','here'))

source(here::here('00_config.R'))
suppressPackageStartupMessages({
  library(SummarizedExperiment); library(GSVA); library(readr); library(dplyr); library(tidyr); library(ggplot2)
})
if (!requireNamespace('metafor', quietly = TRUE)) stop('Установите пакет metafor')

par <- list(min_n = 30, use_purity = TRUE, min_cancers = 3)
dir_fig <- file.path(cfg$dir_res, 'figures'); dir.create(dir_fig, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Наборы генов ---------------------------------------------------
# ВНИМАНИЕ: рабочие маркерные наборы по умолчанию; заменить сигнатурами Track E через .gmt.
sigs <- list(
  CD8_T = c('CD8A','CD8B','GZMA','GZMB','PRF1','TBX21','IFNG'),
  T_exhaustion = c('PDCD1','CTLA4','LAG3','HAVCR2','TIGIT','TOX'),
  Treg = c('FOXP3','IL2RA','CTLA4','IKZF2'),
  NK = c('NKG7','KLRD1','KLRB1','NCR1','GNLY'),
  B_cell = c('CD19','MS4A1','CD79A','CD79B'),
  Macrophage_TAM = c('CD68','CD14','CSF1R','MRC1','CD163','MSR1'),
  Neutrophil = c('CEACAM8','FCGR3B','ELANE','S100A12','AZU1'),
  DC = c('ITGAX','CD1C','CLEC9A','XCR1','BATF3'),
  CAF = c('FAP','PDPN','THY1','SPARC','ACTA2','COL1A1','COL3A1'),
  myCAF = c('ACTA2','TAGLN','MYL9','TPM2','POSTN'),
  iCAF = c('IL6','CXCL12','CXCL1','CXCL2','CFD'),
  IFNg_response = c('IFNG','STAT1','IRF1','CXCL9','CXCL10','GBP1','IDO1'),
  PD_axis = c('CD274','PDCD1LG2','PDCD1'),
  Endothelial = c('PECAM1','VWF','CDH5','KDR'),
  Rho_GTPase_axis = c('RHOA','RHOB','RHOC','RAC1','CDC42','ROCK1','ROCK2','LIMK1','LIMK2','PAK1'),
  PP2A_core = c('PPP2CA','PPP2CB','PPP2R1A','PPP2R1B'),
  PP2A_regulatory = c('PPP2R2A','PPP2R2B','PPP2R5A','PPP2R5C','PPP2R5D','PPP2R5E')
)
f_gmt <- file.path(cfg$dir_panels, 'tme_signatures.gmt')
if (file.exists(f_gmt)) {
  l <- strsplit(readLines(f_gmt), '\t')
  sigs <- setNames(lapply(l, function(x) x[-(1:2)]), vapply(l, `[`, '', 1))
  message('Сигнатуры из GMT: ', length(sigs))
}

panel <- read_tsv(file.path(cfg$dir_panels, 'panel_HSP_checked.tsv'), show_col_types = FALSE) %>% filter(valid_symbol)
scores <- read_tsv(file.path(cfg$dir_res, 'HSP_score_per_sample.tsv'), show_col_types = FALSE) %>% filter(group == 'Tumor')

tp <- tryCatch(TCGAbiolinks::Tumor.purity, error = function(e) NULL)
if (par$use_purity && !is.null(tp)) {
  tp$cpe <- suppressWarnings(as.numeric(sub(',', '.', as.character(tp$CPE))))
  tp$key <- substr(tp$Sample.ID, 1, 15); tp <- distinct(tp[, c('key', 'cpe')], key, .keep_all = TRUE)
} else { tp <- NULL; message('Чистота недоступна: частичные корреляции не считаются') }

# ---- 2. Корреляции -----------------------------------------------------
pcor <- function(x, y, z) {
  ok <- complete.cases(x, y, z); n <- sum(ok)
  if (n < par$min_n) return(c(NA_real_, NA_real_, n))
  rx <- resid(lm(rank(x[ok]) ~ rank(z[ok]))); ry <- resid(lm(rank(y[ok]) ~ rank(z[ok])))
  r <- cor(rx, ry); t <- r * sqrt((n - 3) / (1 - r^2))
  c(r, 2 * pt(-abs(t), n - 3), n)
}

all_scores <- list(); all_cor <- list()
for (p in sort(unique(scores$project))) {
  f <- file.path(cfg$dir_raw, paste0(p, '_se.rds'))
  if (!file.exists(f)) next
  tryCatch({
    se <- readRDS(f); se <- se[, se$sample_type == 'Primary Tumor']
    m <- assay(se, 'unstranded'); rownames(m) <- sub('[.].*', '', rownames(m))
    sym <- rowData(se)$gene_name
    dup <- duplicated(rownames(m)); m <- m[!dup, ]; sym <- sym[!dup]
    lcpm <- log2(t(t(m) / colSums(m)) * 1e6 + 1)
    ord <- order(rowMeans(lcpm), decreasing = TRUE); lcpm <- lcpm[ord, ]; sym <- sym[ord]
    keep <- !is.na(sym) & !duplicated(sym) & rowSums(lcpm > 0) > 0.2 * ncol(lcpm)
    lcpm <- lcpm[keep, ]; rownames(lcpm) <- sym[keep]
    
    # БИОЛОГИЧЕСКИЙ СМЫСЛ: ssGSEA сигнатур TME и осей Rho/PP2A для каждой опухоли
    ss <- gsva(ssgseaParam(lcpm, sigs, minSize = 3))
    # Подскоры HSP по семействам: средний z-score генов семейства
    gz <- t(scale(t(lcpm[intersect(panel$symbol, rownames(lcpm)), , drop = FALSE])))
    fam <- split(panel$symbol[panel$symbol %in% rownames(gz)], panel$family[panel$symbol %in% rownames(gz)])
    fam_sc <- sapply(fam, function(g) colMeans(gz[g, , drop = FALSE]))
    colnames(fam_sc) <- paste0('HSP_', colnames(fam_sc))
    
    df <- data.frame(sample = colnames(lcpm), fam_sc, check.names = FALSE) %>%
      left_join(select(scores, sample, hsp_z), by = 'sample') %>% rename(HSP_total = hsp_z)
    df$cpe <- if (!is.null(tp)) tp$cpe[match(substr(df$sample, 1, 15), tp$key)] else NA_real_
    sg <- as.data.frame(t(ss)); sg$sample <- rownames(sg)
    all_scores[[p]] <- cbind(project = p, left_join(df, sg, by = 'sample'))
    
    hv <- grep('^HSP_', names(df), value = TRUE)
    res <- list()
    for (h in hv) for (s in rownames(ss)) {
      x <- df[[h]]; y <- as.numeric(ss[s, df$sample])
      ct <- suppressWarnings(cor.test(x, y, method = 'spearman', exact = FALSE))
      pc <- pcor(x, y, df$cpe)
      use_p <- !is.na(pc[1])
      res[[length(res) + 1]] <- data.frame(project = p, hsp_var = h, signature = s,
                                           n = sum(complete.cases(x, y)), rho_raw = unname(ct$estimate), p_raw = ct$p.value,
                                           rho_partial = pc[1], p_partial = pc[2], n_partial = pc[3],
                                           rho_use = if (use_p) pc[1] else unname(ct$estimate),
                                           p_use = if (use_p) pc[2] else ct$p.value,
                                           n_use = if (use_p) pc[3] else sum(complete.cases(x, y)), k_cov = as.integer(use_p))
    }
    all_cor[[p]] <- bind_rows(res)
    rm(se, m, lcpm, ss, gz); gc()
  }, error = function(e) message('FAIL ', p, ': ', conditionMessage(e)))
}
cors <- bind_rows(all_cor)
if (nrow(cors) == 0) stop('Нет результатов корреляций')
cors <- cors %>% mutate(fdr_use = p.adjust(p_use, 'BH'))
write_tsv(bind_rows(all_scores), file.path(cfg$dir_res, 'HSP10_signature_scores.tsv'))
write_tsv(cors, file.path(cfg$dir_res, 'HSP10_correlations_by_cancer.tsv'))

# ---- 3. Обобщение по раковым типам (Fisher z, random-effects) ---------
pooled <- cors %>% filter(!is.na(rho_use), abs(rho_use) < 1) %>%
  group_by(hsp_var, signature) %>% filter(n() >= par$min_cancers) %>%
  group_modify(~ {
    m <- metafor::rma(atanh(.x$rho_use), vi = 1 / (.x$n_use - 3 - .x$k_cov), method = 'REML')
    data.frame(k = m$k, rho = tanh(m$b[1]), lo = tanh(m$ci.lb), hi = tanh(m$ci.ub), p = m$pval, I2 = m$I2)
  }) %>% ungroup() %>% mutate(fdr = p.adjust(p, 'BH'))
write_tsv(pooled, file.path(cfg$dir_res, 'HSP10_pooled_correlations.tsv'))

star <- function(f) ifelse(f < 0.001, '***', ifelse(f < 0.01, '**', ifelse(f < 0.05, '*', '')))
pooled$star <- star(pooled$fdr)
g1 <- ggplot(pooled, aes(signature, hsp_var, fill = rho)) + geom_tile(colour = 'white') +
  geom_text(aes(label = star), size = 3) +
  scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B', limits = c(-0.6, 0.6), oob = scales::squish, name = 'pooled rho') +
  labs(x = NULL, y = NULL, caption = 'Partial Spearman (CPE-adjusted) where purity available; random-effects across cancers') +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(dir_fig, 'HSP10_pooled_heatmap.pdf'), g1, width = 9, height = 0.4 * n_distinct(pooled$hsp_var) + 3)
ggsave(file.path(dir_fig, 'HSP10_pooled_heatmap.png'), g1, width = 9, height = 0.4 * n_distinct(pooled$hsp_var) + 3, dpi = 300)

ct <- cors %>% filter(hsp_var == 'HSP_total') %>% mutate(cancer = sub('^TCGA-', '', project), star = star(fdr_use))
g2 <- ggplot(ct, aes(signature, cancer, fill = rho_use)) + geom_tile(colour = 'white') +
  geom_text(aes(label = star), size = 3) +
  scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B', limits = c(-0.8, 0.8), oob = scales::squish, name = 'rho') +
  labs(x = NULL, y = NULL, title = 'Total HSP score vs TME signatures') +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(dir_fig, 'HSP10_cancer_heatmap.pdf'), g2, width = 9, height = 0.3 * n_distinct(ct$cancer) + 3)
ggsave(file.path(dir_fig, 'HSP10_cancer_heatmap.png'), g2, width = 9, height = 0.3 * n_distinct(ct$cancer) + 3, dpi = 300)

writeLines(capture.output(sessionInfo()), file.path(cfg$dir_res, 'sessionInfo_HSP10.txt'))
message('HSP10 завершён: ', n_distinct(cors$project), ' типов рака, ', nrow(pooled), ' пар в мета-анализе')