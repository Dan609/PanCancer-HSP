# HSP07_volcano_tables.R
# Вход: results/HSP_DE_all.tsv (HSP03), results/HSP_control_table.tsv (HSP03),
#       опционально results/HSP06_lfc_by_control.tsv
# Выход: results/figures/volcano/*, results/tables/T1..T6 (.tsv) + HSP_tables.xlsx
# Установка: install.packages(c('readr','dplyr','tidyr','ggplot2','ggrepel','patchwork','openxlsx','here'))

source(here::here('00_config.R'))
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(ggrepel)
})

par <- list(
  top_n_single   = 12,
  top_n_facet    = 3,
  y_cap          = 50,
  universal_frac = 0.5,
  facet_crit_only_sig = TRUE,  # в фасете подписывать критические гены только если они значимы
  critical = c('HSF1','CDC37','STIP1','BAG3',
               'HSP90AA1','HSP90AB1','HSP90B1','TRAP1',
               'HSPA1A','HSPA1B','HSPA5','HSPA8','HSPA2','HSPA6',
               'HSPB1','CRYAB','HSPD1','HSPH1','CCT6A','DNAJB1','DNAJC9')
)
# Переопределение списка из файла (колонка symbol), если он есть
f_crit <- file.path(cfg$dir_panels, 'panel_HSP_critical.tsv')
if (file.exists(f_crit)) {
  par$critical <- unique(read_tsv(f_crit, show_col_types = FALSE)$symbol)
  message('Список критических генов из файла: ', length(par$critical))
}

# ---- 1. Входы ----------------------------------------------------------
f_de   <- file.path(cfg$dir_res, 'HSP_DE_all.tsv')
f_ctrl <- file.path(cfg$dir_res, 'HSP_control_table.tsv')
f_h6   <- file.path(cfg$dir_res, 'HSP06_lfc_by_control.tsv')
stopifnot(file.exists(f_de), file.exists(f_ctrl))

de   <- read_tsv(f_de, show_col_types = FALSE)
ctrl <- read_tsv(f_ctrl, show_col_types = FALSE)
need <- c('symbol', 'family', 'log2FoldChange', 'padj', 'baseMean', 'project')
if (!all(need %in% names(de))) stop('В HSP_DE_all.tsv нет колонок: ', paste(setdiff(need, names(de)), collapse = ', '))

dir_fig <- file.path(cfg$dir_res, 'figures', 'volcano'); dir_tab <- file.path(cfg$dir_res, 'tables')
dir.create(dir_fig, recursive = TRUE, showWarnings = FALSE); dir.create(dir_tab, recursive = TRUE, showWarnings = FALSE)

# БИОЛОГИЧЕСКИЙ СМЫСЛ: направление фиксируем по FDR и порогу |log2FC| из 00_config.R,
# чтобы все рисунки и таблицы опирались на одно определение "значимо изменён".
de <- de %>%
  filter(!is.na(padj)) %>%
  mutate(cancer = sub('^TCGA-', '', project),
         neglog = pmin(-log10(padj), par$y_cap),
         direction = case_when(padj < cfg$fdr & log2FoldChange >=  cfg$lfc ~ 'Up',
                               padj < cfg$fdr & log2FoldChange <= -cfg$lfc ~ 'Down',
                               TRUE ~ 'NS'))

miss_crit <- setdiff(par$critical, unique(de$symbol))
if (length(miss_crit) > 0) warning('Критические гены отсутствуют в DE-таблице: ', paste(miss_crit, collapse = ', '))
de$is_critical <- de$symbol %in% par$critical

fams <- sort(unique(de$family))
fam_cols <- setNames(grDevices::hcl.colors(length(fams), 'Dark 3'), fams)

# ---- 2. Вулкан-плот ----------------------------------------------------
volcano_plot <- function(d, title, n_lab, facet = FALSE) {
  crit <- d %>% filter(is_critical)
  if (facet && par$facet_crit_only_sig) crit <- filter(crit, direction != 'NS')
  # БИОЛОГИЧЕСКИЙ СМЫСЛ: топ-гены по эффекту подписываем отдельно от критических,
  # чтобы подписи не дублировались; критические всегда выделены кольцом и жирным шрифтом.
  lab <- d %>% filter(direction != 'NS', !is_critical) %>%
    mutate(score = abs(log2FoldChange) * neglog) %>%
    slice_max(score, n = n_lab, with_ties = FALSE)
  cnt <- d %>% count(direction)
  nu <- sum(cnt$n[cnt$direction == 'Up']); nd <- sum(cnt$n[cnt$direction == 'Down'])
  p <- ggplot(d, aes(log2FoldChange, neglog)) +
    geom_point(data = filter(d, direction == 'NS'), colour = 'grey78', size = 1) +
    geom_point(data = filter(d, direction != 'NS'), aes(colour = family, size = log10(baseMean + 1)), alpha = 0.85) +
    geom_vline(xintercept = c(-cfg$lfc, cfg$lfc), linetype = 2, colour = 'grey45') +
    geom_hline(yintercept = -log10(cfg$fdr), linetype = 2, colour = 'grey45') +
    geom_text_repel(data = lab, aes(label = symbol), size = if (facet) 2.3 else 3,
                    max.overlaps = Inf, min.segment.length = 0, box.padding = 0.35, segment.size = 0.2) +
    geom_point(data = crit, shape = 21, fill = NA, colour = 'black',
               stroke = 0.9, size = if (facet) 3 else 4.5) +
    geom_text_repel(data = crit, aes(label = symbol), fontface = 'bold', colour = 'black',
                    size = if (facet) 2.6 else 3.4, max.overlaps = Inf, min.segment.length = 0,
                    box.padding = 0.5, point.padding = 0.3, segment.colour = 'black', segment.size = 0.3) +
    scale_colour_manual(values = fam_cols, drop = FALSE) +
    scale_size_continuous(range = c(1.2, 4.5), name = 'log10(baseMean+1)') +
    labs(x = 'log2FC (tumor / normal)', y = expression(-log[10](padj)), colour = 'Family',
         caption = 'Ring + bold label: critical HSP genes') +
    theme_bw(base_size = if (facet) 9 else 11) + theme(panel.grid.minor = element_blank())
  if (facet) p + facet_wrap(~ cancer, scales = 'free_x') else
    p + ggtitle(title) +
    annotate('text', x = Inf, y = Inf, hjust = 1.05, vjust = 1.6, size = 3.5,
             label = paste0('Up: ', nu, '  |  Down: ', nd, '  |  n genes: ', nrow(d)))
}

cancers <- sort(unique(de$cancer))
pdf(file.path(dir_fig, 'HSP07_volcano_by_cancer.pdf'), width = 8, height = 6.5)
for (cn in cancers) {
  d <- filter(de, cancer == cn)
  nn <- ctrl[ctrl$project == paste0('TCGA-', cn), ]
  ttl <- paste0(cn, if (nrow(nn) == 1) paste0('  (T=', nn$n_tumor, ', N=', nn$n_normal, ')') else '')
  p <- volcano_plot(d, ttl, par$top_n_single)
  print(p)
  ggsave(file.path(dir_fig, paste0('HSP07_volcano_', cn, '.png')), p, width = 8, height = 6.5, dpi = 300)
}
dev.off()

pf <- volcano_plot(de, '', par$top_n_facet, facet = TRUE)
nr <- ceiling(length(cancers) / 4)
ggsave(file.path(dir_fig, 'HSP07_volcano_facet.pdf'), pf, width = 14, height = 3.2 * nr + 1)
ggsave(file.path(dir_fig, 'HSP07_volcano_facet.png'), pf, width = 14, height = 3.2 * nr + 1, dpi = 300)

# ---- 3. Таблицы --------------------------------------------------------
T1 <- de %>% select(project, symbol, family, baseMean, log2FoldChange, padj, direction) %>% arrange(project, padj)

T2 <- de %>% select(symbol, family, cancer, log2FoldChange) %>% pivot_wider(names_from = cancer, values_from = log2FoldChange)
T3 <- de %>% select(symbol, family, cancer, padj) %>% pivot_wider(names_from = cancer, values_from = padj)

T4 <- de %>% group_by(project) %>%
  summarise(n_tested = n(), n_up = sum(direction == 'Up'), n_down = sum(direction == 'Down'),
            pct_dysregulated = round(100 * (n_up + n_down) / n_tested, 1),
            median_lfc = median(log2FoldChange), .groups = 'drop') %>%
  left_join(ctrl, by = 'project') %>% arrange(desc(pct_dysregulated))

# БИОЛОГИЧЕСКИЙ СМЫСЛ: context_dependent = ген растёт в одних раках и падает в других
# (кандидаты на "двойную роль" HSP); universal_* = повторяющийся паттерн в >= universal_frac раков.
T5 <- de %>% group_by(symbol, family) %>%
  summarise(n_tested = n(), n_up = sum(direction == 'Up'), n_down = sum(direction == 'Down'),
            median_lfc = median(log2FoldChange), .groups = 'drop') %>%
  mutate(frac_up = n_up / n_tested, frac_down = n_down / n_tested,
         category = case_when(
           n_up > 0 & n_down > 0 ~ 'context_dependent',
           frac_up >= par$universal_frac ~ 'universal_up',
           frac_down >= par$universal_frac ~ 'universal_down',
           n_up + n_down == 0 ~ 'unchanged',
           TRUE ~ 'tissue_specific')) %>%
  arrange(desc(n_up - n_down))

T5$is_critical <- T5$symbol %in% par$critical

T5p <- T5 %>% mutate(net = n_up - n_down)
lab5 <- T5p %>% filter(abs(net) >= max(2, ceiling(0.4 * max(n_tested))) | is_critical)
pb <- ggplot(T5p, aes(median_lfc, net)) +
  geom_hline(yintercept = 0, colour = 'grey60') + geom_vline(xintercept = 0, colour = 'grey60') +
  geom_point(aes(size = n_tested, colour = family), alpha = 0.8) +
  geom_point(data = filter(T5p, is_critical), shape = 21, fill = NA, colour = 'black', stroke = 0.9, size = 5) +
  geom_text_repel(data = lab5, aes(label = symbol, fontface = ifelse(is_critical, 'bold', 'plain')),
                  size = 3, max.overlaps = Inf, min.segment.length = 0) +
  scale_colour_manual(values = fam_cols, drop = FALSE) + scale_size_continuous(range = c(2, 7), name = 'n cancers tested') +
  labs(x = 'Median log2FC across cancers', y = 'Net count (cancers Up minus Down)', colour = 'Family') +
  theme_bw(base_size = 11)

if (file.exists(f_h6)) {
  h6 <- read_tsv(f_h6, show_col_types = FALSE) %>% filter(!is.na(lfc_tcga_normal), !is.na(lfc_gtex)) %>%
    group_by(symbol) %>%
    summarise(frac_sign_concordant_controls = mean(sign(lfc_tcga_normal) == sign(lfc_gtex)), n_cancers_both_controls = n(), .groups = 'drop')
  T5 <- left_join(T5, h6, by = 'symbol')
} else message('HSP06 не найден: колонка согласия контролей пропущена')

T6 <- de %>% group_by(cancer, family) %>%
  summarise(n_genes = n(), n_up = sum(direction == 'Up'), n_down = sum(direction == 'Down'),
            median_lfc = median(log2FoldChange), .groups = 'drop')

tabs <- list(T1_HSP_DE_long = T1, T2_log2FC_wide = T2, T3_padj_wide = T3,
             T4_cancer_summary = T4, T5_gene_summary = T5, T6_family_by_cancer = T6)
for (nm in names(tabs)) write_tsv(tabs[[nm]], file.path(dir_tab, paste0(nm, '.tsv')))
if (requireNamespace('openxlsx', quietly = TRUE)) {
  openxlsx::write.xlsx(tabs, file.path(dir_tab, 'HSP_tables.xlsx'))
} else message('openxlsx не установлен: Excel-книга пропущена')

# ---- 4. Bubble-plot универсальности -----------------------------------
T5p <- T5 %>% mutate(net = n_up - n_down)
lab5 <- T5p %>% filter(abs(net) >= max(2, ceiling(0.4 * max(n_tested)))) 
pb <- ggplot(T5p, aes(median_lfc, net)) +
  geom_hline(yintercept = 0, colour = 'grey60') + geom_vline(xintercept = 0, colour = 'grey60') +
  geom_point(aes(size = n_tested, colour = family), alpha = 0.8) +
  geom_text_repel(data = lab5, aes(label = symbol), size = 3, max.overlaps = Inf, min.segment.length = 0) +
  scale_colour_manual(values = fam_cols, drop = FALSE) + scale_size_continuous(range = c(2, 7), name = 'n cancers tested') +
  labs(x = 'Median log2FC across cancers', y = 'Net count (cancers Up minus Down)', colour = 'Family') +
  theme_bw(base_size = 11)
ggsave(file.path(dir_fig, 'HSP07_universality_bubble.pdf'), pb, width = 9, height = 7)
ggsave(file.path(dir_fig, 'HSP07_universality_bubble.png'), pb, width = 9, height = 7, dpi = 300)

writeLines(capture.output(sessionInfo()), file.path(cfg$dir_res, 'sessionInfo_HSP07.txt'))
message('HSP07 завершён: ', length(cancers), ' типов рака, ', nrow(T5), ' генов')