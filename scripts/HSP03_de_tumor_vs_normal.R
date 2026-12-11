# HSP03: DESeq2 tumor vs normal по каждому типу рака
# ОСНОВНОЙ контраст: парный (первичная опухоль vs прилежащая норма ТОГО ЖЕ пациента), дизайн ~ patient + cond,
#   только если пар >= cfg$min_pairs. ВТОРИЧНЫЙ: непарный внутри когорты (дизайн ~ cond). GTEx - отдельный анализ (HSP06), не смешивается.
# БИОЛОГИЧЕСКИЙ СМЫСЛ: парный дизайн убирает межиндивидуальную вариабельность; прилежащая норма не равна здоровой ткани.
# Выход: results/HSP_DE_all.tsv (парный, основной), results/HSP_DE_unpaired.tsv (вторичный), results/HSP_control_table.tsv
# Установка: BiocManager::install(c('DESeq2','SummarizedExperiment'))
source(here::here('00_config.R'))
suppressPackageStartupMessages({library(SummarizedExperiment); library(DESeq2); library(readr); library(dplyr)})
par <- list(run_unpaired = TRUE)
panel <- read_tsv(file.path(cfg$dir_panels, 'panel_HSP_checked.tsv'), show_col_types = FALSE) %>% filter(valid_symbol)

run_de <- function(m, coldata, design) {
  dds <- DESeqDataSetFromMatrix(m, coldata, design)
  dds <- dds[rowSums(counts(dds) >= 10) >= cfg$min_normal, ]
  dds <- DESeq(dds, quiet = TRUE)
  r <- as.data.frame(results(dds, contrast = c('cond', 'Tumor', 'Normal')))
  r$ensembl_id <- rownames(r)
  r
}
# FDR считается по всему транскриптому, затем выбираем HSP-гены
annot <- function(r, p, analysis) {
  r %>% inner_join(panel[, c('symbol', 'family', 'ensembl_id')], by = 'ensembl_id') %>%
    mutate(project = p, analysis = analysis, sig = !is.na(padj) & padj < cfg$fdr & abs(log2FoldChange) >= cfg$lfc)
}

res_p <- list(); res_u <- list(); ctrl <- list()
for (p in cfg$projects) {
  f <- file.path(cfg$dir_raw, paste0(p, '_se.rds'))
  if (!file.exists(f)) { message('нет данных: ', p); next }
  tryCatch({
    se <- readRDS(f)
    se <- se[, se$sample_type %in% c('Primary Tumor', 'Solid Tissue Normal')]
    bc <- colnames(se)
    cond <- factor(ifelse(se$sample_type == 'Primary Tumor', 'Tumor', 'Normal'), levels = c('Normal', 'Tumor'))
    info <- data.frame(sample = bc, patient = substr(bc, 1, 12), cond = cond, stringsAsFactors = FALSE)
    m <- assay(se, 'unstranded')
    rownames(m) <- sub('[.].*', '', rownames(m))
    m <- m[!duplicated(rownames(m)), ]
    # один образец на пациента и тип ткани (первый по баркоду)
    first <- info %>% arrange(sample) %>% group_by(patient, cond) %>% slice(1) %>% ungroup()
    pair_ids <- first %>% group_by(patient) %>% filter(n_distinct(cond) == 2) %>% ungroup()
    n_pairs <- n_distinct(pair_ids$patient)
    n <- table(cond)
    ctrl[[p]] <- data.frame(project = p, n_tumor = as.integer(n['Tumor']), n_normal = as.integer(n['Normal']), n_pairs = n_pairs)
    if (n_pairs >= cfg$min_pairs) {
      cd <- data.frame(patient = factor(pair_ids$patient), cond = pair_ids$cond, row.names = pair_ids$sample)
      res_p[[p]] <- annot(run_de(m[, pair_ids$sample], cd, ~ patient + cond), p, 'paired_primary')
    } else message('пар < ', cfg$min_pairs, ': ', p, ' (', n_pairs, ')')
    if (par$run_unpaired && n['Normal'] >= cfg$min_normal) {
      cd <- data.frame(cond = cond, row.names = bc)
      res_u[[p]] <- annot(run_de(m, cd, ~ cond), p, 'unpaired_secondary')
    }
  }, error = function(e) message('FAIL ', p, ': ', conditionMessage(e)))
}
write_tsv(bind_rows(res_p), file.path(cfg$dir_res, 'HSP_DE_all.tsv'))
write_tsv(bind_rows(res_u), file.path(cfg$dir_res, 'HSP_DE_unpaired.tsv'))
write_tsv(bind_rows(ctrl), file.path(cfg$dir_res, 'HSP_control_table.tsv'))
message('Парный анализ: ', length(res_p), ' типов; непарный: ', length(res_u), ' типов')
