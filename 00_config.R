# 00_config.R - central configuration (no hardcoded paths in scripts)
library(here)
# Рабочая панель: panel_HSP.tsv (v0.1, 108 генов, собрана B09_build_HSP_panel.R в основном проекте); черновик - запасной вариант
panel_candidates <- c(here('data', 'panels', 'panel_HSP.tsv'), here('data', 'panels', 'panel_HSP_draft.tsv'))
cfg <- list(
  dir_panels = here('data', 'panels'),
  dir_raw    = here('data', 'raw'),
  dir_gdc    = here('data', 'gdc'),
  dir_res    = here('results'),
  panel_file = panel_candidates[file.exists(panel_candidates)][1],
  gmt_file   = here('data', 'panels', 'panel_HSP.gmt'),
  projects   = paste0('TCGA-', c('BRCA','LUAD','LUSC','KIRC','KIRP','KICH','LIHC','THCA','PRAD','COAD','READ','STAD','HNSC','BLCA','UCEC','ESCA','CHOL','GBM')),
  min_normal = 5,   # минимум нормальных образцов для непарного (вторичного) анализа
  min_pairs  = 10,  # минимум пар опухоль/прилежащая норма одного пациента для основного парного анализа
  fdr        = 0.05,
  lfc        = 1
)
dir.create(cfg$dir_res, showWarnings = FALSE, recursive = TRUE)
set.seed(42)
