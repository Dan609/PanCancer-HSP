# HSP02: загрузка TCGA RNA-seq (GDC, STAR - Counts)
# Выход: data/raw/<project>_se.rds (SummarizedExperiment, ~60k генов x n образцов)
# Установка: BiocManager::install('TCGAbiolinks')
source(here::here('00_config.R'))
suppressPackageStartupMessages(library(TCGAbiolinks))
dir.create(cfg$dir_raw, recursive = TRUE, showWarnings = FALSE)
for (p in cfg$projects) {
  out <- file.path(cfg$dir_raw, paste0(p, '_se.rds'))
  if (file.exists(out)) { message('skip ', p); next }
  tryCatch({
    message('download ', p)
    q <- GDCquery(project = p, data.category = 'Transcriptome Profiling', data.type = 'Gene Expression Quantification', workflow.type = 'STAR - Counts')
    GDCdownload(q, directory = cfg$dir_gdc)
    se <- GDCprepare(q, directory = cfg$dir_gdc)
    saveRDS(se, out)
  }, error = function(e) message('FAIL ', p, ': ', conditionMessage(e)))
}
writeLines(capture.output(sessionInfo()), file.path(cfg$dir_res, 'sessionInfo_HSP02.txt'))
