# HSP05_heatmap_hsp_score.R
# Вход (R, из HSP03/HSP04):
#   results/HSP_score_per_sample.tsv  (sample, project, group, hsp_z, hsp_ssgsea, n_genes)
#   results/HSP_score_by_cancer.tsv   (project, delta_z, p_wilcox, fdr)
#   results/HSP_control_table.tsv     (project, n_tumor, n_normal)
#   results/HSP_DE_all.tsv            (symbol, family, log2FoldChange, padj, sig, project)
# Выход: results/figures/HSP05_heatmap_score.{pdf,png}, HSP05_heatmap_family.{pdf,png}
# Установка: BiocManager::install(c('ComplexHeatmap','circlize'));
#            install.packages(c('readr','dplyr','tidyr','here'))

source(here::here('00_config.R'))
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr)
  library(ComplexHeatmap); library(circlize); library(grid)
})

# ---- 1. Проверка входов ------------------------------------------------
files <- list(
  score = file.path(cfg$dir_res, 'HSP_score_per_sample.tsv'),
  stats = file.path(cfg$dir_res, 'HSP_score_by_cancer.tsv'),
  ctrl  = file.path(cfg$dir_res, 'HSP_control_table.tsv'),
  de    = file.path(cfg$dir_res, 'HSP_DE_all.tsv')
)
missing <- names(files)[!vapply(files, file.exists, logical(1))]
if (length(missing) > 0) stop('Нет входных файлов: ', paste(missing, collapse = ', '))

scores <- read_tsv(files$score, show_col_types = FALSE)
stats  <- read_tsv(files$stats, show_col_types = FALSE)
ctrl   <- read_tsv(files$ctrl,  show_col_types = FALSE)
de     <- read_tsv(files$de,    show_col_types = FALSE)

fig_dir <- file.path(cfg$dir_res, 'figures')
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
short <- function(x) sub('^TCGA-', '', x)

save_ht <- function(ht, name, w, h) {
  for (dev in c('pdf', 'png')) {
    f <- file.path(fig_dir, paste0(name, '.', dev))
    if (dev == 'pdf') pdf(f, width = w, height = h) else png(f, width = w, height = h, units = 'in', res = 300)
    draw(ht, merge_legend = TRUE)
    dev.off()
  }
  message('Сохранено: ', name)
}

stars <- function(p) ifelse(is.na(p), '', ifelse(p < 0.001, '***', ifelse(p < 0.01, '**', ifelse(p < 0.05, '*', 'ns'))))

# ---- 2. Панель A: средний HSP-score, Normal vs Tumor -------------------
# БИОЛОГИЧЕСКИЙ СМЫСЛ: общая шкала для Normal и Tumor делает видимым сдвиг
# proteostasis-программы; сортировка по delta_z ранжирует типы рака.
means <- scores %>%
  group_by(project, group) %>%
  summarise(mean_z = mean(hsp_z, na.rm = TRUE), .groups = 'drop') %>%
  pivot_wider(names_from = group, values_from = mean_z)

dfA <- stats %>%
  inner_join(means, by = 'project') %>%
  inner_join(ctrl, by = 'project') %>%
  arrange(desc(delta_z))
if (nrow(dfA) == 0) stop('Нет типов рака с контролем: проверьте HSP04 и cfg$min_normal')

matA <- as.matrix(dfA[, c('Normal', 'Tumor')])
rownames(matA) <- short(dfA$project)
lim <- max(abs(matA), na.rm = TRUE)
colA <- colorRamp2(c(-lim, 0, lim), c('#2166AC', 'white', '#B2182B'))

raA <- rowAnnotation(
  delta_z = anno_barplot(dfA$delta_z, width = unit(3, 'cm'), gp = gpar(fill = '#636363'),
                         axis_param = list(side = 'bottom')),
  FDR = anno_text(stars(dfA$fdr), gp = gpar(fontsize = 9)),
  `n T/N` = anno_text(paste0(dfA$n_tumor, '/', dfA$n_normal), gp = gpar(fontsize = 8)),
  annotation_name_side = 'top', annotation_name_gp = gpar(fontsize = 9)
)

htA <- Heatmap(
  matA, name = 'mean HSP z', col = colA,
  cluster_rows = FALSE, cluster_columns = FALSE,
  row_names_side = 'left', column_names_rot = 0, column_names_centered = TRUE,
  rect_gp = gpar(col = 'white', lwd = 1),
  cell_fun = function(j, i, x, y, w, h, fill) grid.text(sprintf('%.2f', matA[i, j]), x, y, gp = gpar(fontsize = 8)),
  right_annotation = raA, width = unit(4, 'cm'),
  column_title = 'HSP score: tumor vs normal (TCGA)'
)
save_ht(htA, 'HSP05_heatmap_score', 7, max(4, 0.3 * nrow(matA) + 2))

# ---- 3. Панель B: семейства HSP x типы рака ----------------------------
# БИОЛОГИЧЕСКИЙ СМЫСЛ: показывает, какие семейства (HSPA, HSPB, DNAJ, CCT...)
# формируют общий сдвиг; точка = значимо изменены >=50% генов семейства.
famtbl <- de %>%
  filter(!is.na(log2FoldChange)) %>%
  group_by(project, family) %>%
  summarise(med_lfc = median(log2FoldChange), frac_sig = mean(sig, na.rm = TRUE), .groups = 'drop')

matB  <- famtbl %>% select(family, project, med_lfc) %>% pivot_wider(names_from = project, values_from = med_lfc)
fracB <- famtbl %>% select(family, project, frac_sig) %>% pivot_wider(names_from = project, values_from = frac_sig)
fam <- matB$family
matB  <- as.matrix(matB[, -1]);  rownames(matB)  <- fam
fracB <- as.matrix(fracB[, colnames(matB), drop = FALSE]); rownames(fracB) <- fam
if (anyNA(matB)) { warning('NA в матрице семейств заменены на 0'); matB[is.na(matB)] <- 0; fracB[is.na(fracB)] <- 0 }

dz <- stats$delta_z[match(colnames(matB), stats$project)]
dz[is.na(dz)] <- 0
colnames(matB) <- colnames(fracB) <- short(colnames(matB))

limB <- max(abs(matB), na.rm = TRUE)
colB <- colorRamp2(c(-limB, 0, limB), c('#2166AC', 'white', '#B2182B'))

haB <- HeatmapAnnotation(
  delta_z = anno_barplot(dz, height = unit(2, 'cm'), gp = gpar(fill = '#636363')),
  annotation_name_side = 'left', annotation_name_gp = gpar(fontsize = 9)
)

htB <- Heatmap(
  matB, name = 'median log2FC', col = colB,
  cluster_rows = nrow(matB) > 2, cluster_columns = ncol(matB) > 2,
  top_annotation = haB, column_names_rot = 45,
  rect_gp = gpar(col = 'white', lwd = 1),
  cell_fun = function(j, i, x, y, w, h, fill) {
    if (fracB[i, j] >= 0.5) grid.points(x, y, pch = 16, size = unit(1.5, 'mm'))
  },
  column_title = 'HSP families: median log2FC tumor vs normal (dot: >=50% genes significant)'
)
save_ht(htB, 'HSP05_heatmap_family', max(7, 0.4 * ncol(matB) + 3), max(4, 0.35 * nrow(matB) + 3))

writeLines(capture.output(sessionInfo()), file.path(cfg$dir_res, 'sessionInfo_HSP05.txt'))
message('HSP05 завершён')