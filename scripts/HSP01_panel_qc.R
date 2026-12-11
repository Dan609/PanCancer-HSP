# HSP01: проверка панели HSP (символы HGNC -> Ensembl)
# Вход: cfg$panel_file (panel_HSP.tsv или черновик); обязательные колонки: symbol, family.
#       Если есть колонка ensembl_id (GENCODE v36 из B09), она сохраняется; иначе маппинг через org.Hs.eg.db.
# Выход: data/panels/panel_HSP_checked.tsv (+ valid_symbol)
# Установка: BiocManager::install(c('org.Hs.eg.db','AnnotationDbi')); install.packages(c('readr','dplyr','here'))
source(here::here('00_config.R'))
suppressPackageStartupMessages({library(readr); library(dplyr); library(org.Hs.eg.db)})
if (is.na(cfg$panel_file) || !file.exists(cfg$panel_file)) stop('Панель не найдена: положите panel_HSP.tsv в data/panels/')
panel <- read_tsv(cfg$panel_file, show_col_types = FALSE)
if (!all(c('symbol', 'family') %in% names(panel))) stop('В панели нужны колонки symbol и family; найдено: ', paste(names(panel), collapse = ', '))
panel <- distinct(panel, symbol, .keep_all = TRUE)
# БИОЛОГИЧЕСКИЙ СМЫСЛ: идентификатор должен совпадать с аннотацией матрицы TCGA (GENCODE v36), иначе гены молча выпадут
if (!'ensembl_id' %in% names(panel)) {
  panel$ensembl_id <- unname(AnnotationDbi::mapIds(org.Hs.eg.db, keys = panel$symbol, keytype = 'SYMBOL', column = 'ENSEMBL', multiVals = 'first'))
}
panel$ensembl_id <- sub('[.].*', '', panel$ensembl_id)
panel$valid_symbol <- !is.na(panel$ensembl_id) & nzchar(panel$ensembl_id)
message('Генов в панели: ', nrow(panel), '; без Ensembl ID: ', sum(!panel$valid_symbol))
print(table(panel$family))
write_tsv(panel, file.path(cfg$dir_panels, 'panel_HSP_checked.tsv'))
