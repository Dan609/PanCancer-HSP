# HSP01: проверка панели HSP (символы HGNC -> Ensembl)
# Вход: data/panels/panel_HSP_draft.tsv (symbol, family). Выход: panel_HSP_checked.tsv
# Установка: BiocManager::install(c('org.Hs.eg.db','AnnotationDbi')); install.packages(c('readr','dplyr','here'))
source(here::here('00_config.R'))
suppressPackageStartupMessages({library(readr); library(dplyr); library(org.Hs.eg.db)})
stopifnot(file.exists(cfg$panel_file))
panel <- read_tsv(cfg$panel_file, show_col_types = FALSE)
stopifnot(all(c('symbol', 'family') %in% names(panel)))
panel <- distinct(panel, symbol, .keep_all = TRUE)
# БИОЛОГИЧЕСКИЙ СМЫСЛ: устаревшие/неверные символы выпадут из анализа молча, поэтому проверяем явно
panel$ensembl_id <- unname(AnnotationDbi::mapIds(org.Hs.eg.db, keys = panel$symbol, keytype = 'SYMBOL', column = 'ENSEMBL', multiVals = 'first'))
panel$valid_symbol <- !is.na(panel$ensembl_id)
message('Генов в панели: ', nrow(panel), '; без Ensembl ID: ', sum(!panel$valid_symbol))
write_tsv(panel, file.path(cfg$dir_panels, 'panel_HSP_checked.tsv'))
