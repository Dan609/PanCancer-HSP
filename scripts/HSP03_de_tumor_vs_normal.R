# HSP03: DESeq2 tumor vs normal по каждому типу рака
# Контроль: TCGA Solid Tissue Normal при n_normal >= cfg$min_normal; иначе тип помечается 'no control' (GTEx - отдельным скриптом)
# Выход: results/HSP_DE_all.tsv, results/HSP_control_table.tsv
# Установка: BiocManager::install(c('DESeq2','SummarizedExperiment'))
source(here::here('00_config.R'))
suppressPackageStartupMessages({library(SummarizedExperiment); library(DESeq2); library(readr); library(dplyr)})
panel <- read_tsv(file.path(cfg$dir_panels, 'panel_HSP_checked.tsv'), show_col_types = FALSE) %>% filter(valid_symbol)
res_all <- list(); ctrl <- list()
for (p in cfg$projects) {
  f <- file.path(cfg$dir_raw, paste0(p, '_se.rds'))
  if (!file.exists(f)) { message('нет данных: ', p); next }
  tryCatch({
    se <- readRDS(f)
    se <- se[, se$sample_type %in% c('Primary Tumor', 'Solid Tissue Normal')]
    cond <- factor(ifelse(se$sample_type == 'Primary Tumor', 'Tumor', 'Normal'), levels = c('Normal', 'Tumor'))
    n <- table(cond)
    ctrl[[p]] <- data.frame(project = p, n_tumor = as.integer(n['Tumor']), n_normal = as.integer(n['Normal']))
    if (n['Normal'] < cfg$min_normal) { message('no control: ', p); next }
    m <- assay(se, 'unstranded')
    rownames(m) <- sub('[.].*', '', rownames(m))
    m <- m[!duplicated(rownames(m)), ]
    dds <- DESeqDataSetFromMatrix(m, data.frame(cond = cond, row.names = colnames(m)), ~ cond)
    dds <- dds[rowSums(counts(dds) >= 10) >= cfg$min_normal, ]
    dds <- DESeq(dds)
    r <- as.data.frame(results(dds, contrast = c('cond', 'Tumor', 'Normal')))
    r$ensembl_id <- rownames(r)
    # БИОЛОГИЧЕСКИЙ СМЫСЛ: FDR считается по всему транскриптому, затем выбираем HSP-гены
    res_all[[p]] <- r %>% inner_join(panel[, c('symbol', 'family', 'ensembl_id')], by = 'ensembl_id') %>% mutate(project = p, sig = !is.na(padj) & padj < cfg$fdr & abs(log2FoldChange) >= cfg$lfc)
  }, error = function(e) message('FAIL ', p, ': ', conditionMessage(e)))
}
write_tsv(bind_rows(res_all), file.path(cfg$dir_res, 'HSP_DE_all.tsv'))
write_tsv(bind_rows(ctrl), file.path(cfg$dir_res, 'HSP_control_table.tsv'))
