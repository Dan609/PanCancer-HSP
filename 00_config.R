# 00_config.R - central configuration (no hardcoded paths in scripts)
library(here)
cfg <- list(
  dir_panels = here('data', 'panels'),
  dir_raw    = here('data', 'raw'),
  dir_gdc    = here('data', 'gdc'),
  dir_res    = here('results'),
  panel_file = here('data', 'panels', 'panel_HSP_draft.tsv'),
  projects   = paste0('TCGA-', c('BRCA','LUAD','LUSC','KIRC','KIRP','KICH','LIHC','THCA','PRAD','COAD','READ','STAD','HNSC','BLCA','UCEC','ESCA','CHOL','GBM')),
  min_normal = 5,
  fdr        = 0.05,
  lfc        = 1
)
dir.create(cfg$dir_res, showWarnings = FALSE, recursive = TRUE)
set.seed(42)
