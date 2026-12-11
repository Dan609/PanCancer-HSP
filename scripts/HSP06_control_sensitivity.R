# HSP06_control_sensitivity.R
# Вход: results/HSP_score_per_sample.tsv, results/HSP_score_by_cancer.tsv (HSP04),
#       data/panels/panel_HSP_checked.tsv (HSP01); recount3 (интернет) и TCGAbiolinks::Tumor.purity
# Выход: results/HSP06_lfc_by_control.tsv, HSP06_control_concordance.tsv,
#        HSP06_purity_sensitivity.tsv, results/figures/HSP06_control_scatter.{pdf,png}
# Установка: BiocManager::install(c('recount3','DESeq2','SummarizedExperiment','TCGAbiolinks'));
#            install.packages(c('readr','dplyr','ggplot2','here'))

source(here::here('00_config.R'))
suppressPackageStartupMessages({
  library(recount3); library(SummarizedExperiment); library(DESeq2)
  library(readr); library(dplyr); library(ggplot2)
})

# ---- Параметры (без хардкода в теле) ----
par <- list(
  purity_high = 0.8,
  cache_dir   = here::here('data', 'recount3'),
  # БИОЛОГИЧЕСКИЙ СМЫСЛ: тканевое соответствие опухоль -> нормальная ткань GTEx;
  # regex на gtex.smtsd отбирает подтип ткани (например, слизистая пищевода).
  map = data.frame(
    project    = c('BRCA','LUAD','LUSC','KIRC','KIRP','KICH','LIHC','THCA','PRAD','COAD','READ','STAD','BLCA','UCEC','ESCA','GBM'),
    gtex_proj  = c('BREAST','LUNG','LUNG','KIDNEY','KIDNEY','KIDNEY','LIVER','THYROID','PROSTATE','COLON','COLON','STOMACH','BLADDER','UTERUS','ESOPHAGUS','BRAIN'),
    gtex_regex = c('.','.','.','.','.','.','.','.','.','.','.','.','.','.','Mucosa','.'),
    stringsAsFactors = FALSE
  )
)
dir.create(par$cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(cfg$dir_res, 'figures'), recursive = TRUE, showWarnings = FALSE)

panel <- read_tsv(file.path(cfg$dir_panels, 'panel_HSP_checked.tsv'), show_col_types = FALSE) %>% filter(valid_symbol)

# =====================================================================
# Блок B: чувствительность к чистоте опухоли (HSP04 + CPE)
# =====================================================================
scores <- read_tsv(file.path(cfg$dir_res, 'HSP_score_per_sample.tsv'), show_col_types = FALSE)
tp <- tryCatch(TCGAbiolinks::Tumor.purity, error = function(e) NULL)
if (is.null(tp)) {
  warning('Tumor.purity недоступен: блок чистоты пропущен')
  purity_out <- NULL
} else {
  # CPE хранится строкой, возможна запятая как десятичный разделитель
  tp$cpe <- suppressWarnings(as.numeric(sub(',', '.', as.character(tp$CPE))))
  tp$key <- substr(tp$Sample.ID, 1, 15)
  scores$key <- substr(scores$sample, 1, 15)
  sc <- scores %>% left_join(distinct(tp[, c('key', 'cpe')], key, .keep_all = TRUE), by = 'key')
  purity_out <- sc %>% group_by(project) %>% group_modify(~ {
    t <- filter(.x, group == 'Tumor'); n <- filter(.x, group == 'Normal')
    th <- filter(t, !is.na(cpe), cpe >= par$purity_high)
    ok_cor <- sum(!is.na(t$cpe)) >= 10
    data.frame(
      n_tumor = nrow(t), n_normal = nrow(n), n_tumor_highpur = nrow(th),
      delta_z_all = if (nrow(n) > 0) mean(t$hsp_z) - mean(n$hsp_z) else NA_real_,
      delta_z_highpur = if (nrow(n) > 0 && nrow(th) >= 5) mean(th$hsp_z) - mean(n$hsp_z) else NA_real_,
      rho_purity = if (ok_cor) cor(t$hsp_z, t$cpe, method = 'spearman', use = 'complete.obs') else NA_real_
    )
  }) %>% ungroup()
  write_tsv(purity_out, file.path(cfg$dir_res, 'HSP06_purity_sensitivity.tsv'))
  message('Блок B готов: ', nrow(purity_out), ' типов рака')
}

# =====================================================================
# Блок A: контроль TCGA-normal vs GTEx (recount3)
# =====================================================================
ap <- available_projects()

load_rse <- function(src, proj) {
  out <- file.path(par$cache_dir, paste0(src, '_', proj, '.rds'))
  if (file.exists(out)) return(readRDS(out))
  info <- ap[ap$file_source == src & ap$project == proj & ap$project_type == 'data_sources', ]
  if (nrow(info) != 1) stop('проект не найден в recount3: ', src, '/', proj)
  rse <- create_rse(info)
  assay(rse, 'counts') <- compute_read_counts(rse)
  rse <- rse[, ]; assays(rse) <- assays(rse)['counts']
  rownames(rse) <- sub('[.].*', '', rownames(rse))
  rse <- rse[!duplicated(rownames(rse)), ]
  saveRDS(rse, out)
  rse
}

run_de <- function(counts, cond) {
  keep <- rowSums(counts >= 10) >= cfg$min_normal
  dds <- DESeqDataSetFromMatrix(counts[keep, ], data.frame(cond = cond, row.names = colnames(counts)), ~ cond)
  dds <- DESeq(dds, quiet = TRUE)
  r <- as.data.frame(results(dds, contrast = c('cond', 'Tumor', 'Normal')))
  r$ensembl_id <- rownames(r)
  r[r$ensembl_id %in% panel$ensembl_id, c('ensembl_id', 'log2FoldChange', 'padj')]
}

lfc_all <- list()
for (i in seq_len(nrow(par$map))) {
  p <- par$map$project[i]
  tryCatch({
    message('== ', p, ' ==')
    tc <- load_rse('tcga', p)
    st <- tc$tcga.cgc_sample_sample_type
    if (is.null(st)) stop('нет колонки tcga.cgc_sample_sample_type')
    tum <- tc[, st %in% 'Primary Tumor']
    nor <- tc[, st %in% 'Solid Tissue Normal']
    
    # A1: опухоль vs нормаль TCGA (один конвейер recount3)
    r_t <- NULL
    if (ncol(nor) >= cfg$min_normal) {
      cm <- cbind(assay(tum, 'counts'), assay(nor, 'counts'))
      r_t <- run_de(cm, factor(rep(c('Tumor', 'Normal'), c(ncol(tum), ncol(nor))), levels = c('Normal', 'Tumor')))
      names(r_t)[2:3] <- c('lfc_tcga_normal', 'padj_tcga_normal')
    } else message('TCGA-normal < ', cfg$min_normal, ': ', p)
    
    # A2: опухоль vs GTEx
    gt <- load_rse('gtex', par$map$gtex_proj[i])
    sub_ok <- grepl(par$map$gtex_regex[i], gt$gtex.smtsd)
    gt <- gt[, sub_ok]
    if (ncol(gt) < cfg$min_normal) stop('мало образцов GTEx после фильтра')
    g <- intersect(rownames(tum), rownames(gt))
    cm2 <- cbind(assay(tum, 'counts')[g, ], assay(gt, 'counts')[g, ])
    r_g <- run_de(cm2, factor(rep(c('Tumor', 'Normal'), c(ncol(tum), ncol(gt))), levels = c('Normal', 'Tumor')))
    names(r_g)[2:3] <- c('lfc_gtex', 'padj_gtex')
    
    m <- if (is.null(r_t)) r_g else full_join(r_t, r_g, by = 'ensembl_id')
    m$project <- p; m$n_tumor <- ncol(tum); m$n_tcga_normal <- ncol(nor); m$n_gtex <- ncol(gt)
    lfc_all[[p]] <- m
    rm(tc, tum, nor, gt, cm, cm2); gc()
  }, error = function(e) message('FAIL ', p, ': ', conditionMessage(e)))
}

lfc <- bind_rows(lfc_all) %>% left_join(panel[, c('ensembl_id', 'symbol', 'family')], by = 'ensembl_id')
if (nrow(lfc) == 0) stop('Нет результатов блока A')
if (!'lfc_tcga_normal' %in% names(lfc)) lfc$lfc_tcga_normal <- NA_real_
write_tsv(lfc, file.path(cfg$dir_res, 'HSP06_lfc_by_control.tsv'))

conc <- lfc %>% filter(!is.na(lfc_tcga_normal), !is.na(lfc_gtex)) %>% group_by(project) %>%
  summarise(n_genes = n(),
            spearman = cor(lfc_tcga_normal, lfc_gtex, method = 'spearman'),
            sign_concordance = mean(sign(lfc_tcga_normal) == sign(lfc_gtex)),
            n_sig_tcga = sum(padj_tcga_normal < cfg$fdr & abs(lfc_tcga_normal) >= cfg$lfc, na.rm = TRUE),
            n_sig_gtex = sum(padj_gtex < cfg$fdr & abs(lfc_gtex) >= cfg$lfc, na.rm = TRUE), .groups = 'drop')
write_tsv(conc, file.path(cfg$dir_res, 'HSP06_control_concordance.tsv'))

# ---- Рисунок: log2FC при двух контролях ----
pd <- filter(lfc, !is.na(lfc_tcga_normal), !is.na(lfc_gtex))
if (nrow(pd) > 0) {
  gg <- ggplot(pd, aes(lfc_tcga_normal, lfc_gtex, colour = family)) +
    geom_hline(yintercept = 0, colour = 'grey70') + geom_vline(xintercept = 0, colour = 'grey70') +
    geom_abline(slope = 1, intercept = 0, linetype = 2) + geom_point(size = 1.2, alpha = 0.8) +
    facet_wrap(~ project, scales = 'free') + theme_bw(base_size = 9) +
    labs(x = 'log2FC: tumor vs TCGA normal', y = 'log2FC: tumor vs GTEx', colour = 'family')
  ggsave(file.path(cfg$dir_res, 'figures', 'HSP06_control_scatter.pdf'), gg, width = 11, height = 8)
  ggsave(file.path(cfg$dir_res, 'figures', 'HSP06_control_scatter.png'), gg, width = 11, height = 8, dpi = 300)
}
writeLines(capture.output(sessionInfo()), file.path(cfg$dir_res, 'sessionInfo_HSP06.txt'))
message('HSP06 завершён')