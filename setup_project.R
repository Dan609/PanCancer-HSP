#!/usr/bin/env Rscript
# =====================================================================
# setup_project.R - разворачивает структуру проекта PanCancer-HSP
# Запуск из корня проекта: source('setup_project.R')  или  Rscript setup_project.R
# Вход: нет. Выход: папки, .gitkeep, .gitignore, PanCancer-HSP.Rproj, README.md, шаблоны
# Зависимости: только base R. Существующие файлы НЕ перезаписываются,
# кроме перечисленных в overwrite_files.
# =====================================================================

## ---- 0. Параметры ---------------------------------------------------
project_name    <- 'PanCancer-HSP'
root            <- normalizePath(getwd(), winslash = '/', mustWork = TRUE)
overwrite_files <- c('README.md', '.gitignore')   # эти файлы перезаписываются
force_wrong_dir <- FALSE                          # TRUE - разрешить запуск не из папки проекта
use_renv        <- FALSE                          # TRUE - инициализировать пустой renv
today           <- format(Sys.Date(), '%Y-%m-%d')

if (basename(root) != project_name && !force_wrong_dir) {
  stop('Запустите скрипт из папки ', project_name, ' (сейчас: ', root,
       '). Либо поставьте force_wrong_dir <- TRUE.')
}
message('Корень проекта: ', root)

## ---- 1. Структура папок --------------------------------------------
# БИОЛОГИЧЕСКИЙ СМЫСЛ: структура разделяет сырые данные (не в Git), обработанные
# результаты, код и рукопись - так анализ воспроизводим, а текст статьи версионируется.
dirs <- c(
  'data/raw', 'data/gdc', 'data/clinical', 'data/recount3', 'data/external',
  'data/processed', 'data/panels',
  'scripts', 'scripts/utils',
  'results/tables', 'results/objects', 'results/logs', 'results/qc',
  'results/figures/heatmaps', 'results/figures/volcano', 'results/figures/survival',
  'results/figures/tme', 'results/figures/qc',
  'reports',
  'docs/literature', 'docs/methods', 'docs/notes',
  'manuscript/drafts', 'manuscript/figures', 'manuscript/tables',
  'manuscript/supplement', 'manuscript/references', 'manuscript/submission'
)
for (d in dirs) {
  p <- file.path(root, d)
  ok <- dir.exists(p) || dir.create(p, recursive = TRUE, showWarnings = FALSE)
  if (!ok) warning('Не удалось создать: ', d)
  kp <- file.path(p, '.gitkeep')
  if (!file.exists(kp)) file.create(kp)
}
message('Папок создано/проверено: ', length(dirs))

## ---- 2. Вспомогательные функции -------------------------------------
write_file <- function(rel, lines, overwrite = FALSE) {
  f <- file.path(root, rel)
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(f) && !(overwrite || rel %in% overwrite_files)) {
    message('пропуск (уже есть): ', rel); return(invisible(FALSE))
  }
  tryCatch({
    writeLines(enc2utf8(lines), f, useBytes = TRUE)
    message('записано: ', rel); invisible(TRUE)
  }, error = function(e) { warning('Ошибка записи ', rel, ': ', conditionMessage(e)); invisible(FALSE) })
}

# Дерево файлов из списка путей (папки - с завершающим /), заметки - именованный вектор
render_tree <- function(paths, notes = character()) {
  dir_in <- sub('/$', '', paths[grepl('/$', paths)])
  p <- sub('/$', '', paths)
  anc <- unlist(lapply(p, function(x) {
    s <- strsplit(x, '/', fixed = TRUE)[[1]]
    if (length(s) < 2) character() else vapply(seq_len(length(s) - 1), function(i) paste(s[1:i], collapse = '/'), '')
  }))
  allp <- sort(unique(c(p, anc)), method = 'radix')
  dir_set <- unique(c(dir_in, anc))
  par_of <- ifelse(grepl('/', allp, fixed = TRUE), sub('/[^/]*$', '', allp), '')
  is_last <- setNames(vapply(seq_along(allp), function(i) {
    sib <- allp[par_of == par_of[i]]; allp[i] == tail(sib, 1)
  }, logical(1)), allp)
  out <- vapply(allp, function(x) {
    s <- strsplit(x, '/', fixed = TRUE)[[1]]
    pre <- ''
    if (length(s) > 1) for (i in seq_len(length(s) - 1)) {
      a <- paste(s[1:i], collapse = '/')
      pre <- paste0(pre, if (is_last[[a]]) '    ' else '\u2502   ')
    }
    nm <- paste0(s[length(s)], if (x %in% dir_set) '/' else '')
    note <- if (x %in% names(notes)) paste0('   # ', notes[[x]]) else ''
    paste0(pre, if (is_last[[x]]) '\u2514\u2500\u2500 ' else '\u251c\u2500\u2500 ', nm, note)
  }, character(1))
  c(paste0(project_name, '/'), unname(out))
}

## ---- 3. Спецификация дерева для README -------------------------------
tree_paths <- c(
  dirs,
  '.gitignore', 'PanCancer-HSP.Rproj', 'README.md', '00_config.R', 'setup_project.R',
  'data/panels/README.md', 'data/panels/panel_HSP.tsv', 'data/panels/panel_HSP.gmt',
  'scripts/HSP01_panel_qc.R', 'scripts/HSP02_tcga_download.R',
  'scripts/HSP03_de_tumor_vs_normal.R', 'scripts/HSP04_hsp_score.R',
  'scripts/HSP05_heatmap_hsp_score.R', 'scripts/HSP06_control_sensitivity.R',
  'scripts/HSP07_volcano_tables.R', 'scripts/HSP08_survival.R',
  'scripts/HSP09_rmst_timevarying.R', 'scripts/HSP10_hsp_tme_rho_axis.R',
  'docs/decisions_stage2.md', 'docs/stage2_results.md',
  'docs/literature_consensus.md', 'docs/manuscript_outline.md', 'docs/notes/lab_notebook.md',
  'manuscript/drafts/manuscript_skeleton.md', 'manuscript/references/references.bib'
)
tree_notes <- c(
  'data' = 'данные (содержимое не в Git, кроме panels)',
  'data/panels' = 'панели генов (в Git)',
  'data/panels/panel_HSP.tsv' = 'панель v0.1 из основного проекта (копировать)',
  'data/panels/panel_HSP.gmt' = 'наборы генов, 16 шт. (копировать)',
  'results' = 'результаты (не в Git)',
  'manuscript' = 'рукопись (в Git)',
  '00_config.R' = 'пути и параметры',
  'setup_project.R' = 'этот скрипт',
  'scripts/HSP03_de_tumor_vs_normal.R' = 'альтернативная реализация (DESeq2)',
  'scripts/HSP04_hsp_score.R' = 'альтернативная реализация (z-score)',
  'scripts/HSP05_heatmap_hsp_score.R' = 'planned',
  'scripts/HSP06_control_sensitivity.R' = 'planned',
  'scripts/HSP07_volcano_tables.R' = 'planned',
  'scripts/HSP08_survival.R' = 'planned',
  'scripts/HSP09_rmst_timevarying.R' = 'planned',
  'scripts/HSP10_hsp_tme_rho_axis.R' = 'planned'
)
tree_txt <- paste(render_tree(tree_paths, tree_notes), collapse = '\n')

## ---- 4. .gitignore -----------------------------------------------------
gitignore <- c(
  '# R / RStudio', '.Rproj.user/', '.Rhistory', '.RData', '.Ruserdata', '.Renviron',
  '.Rapp.history', '*.Rcheck/', '',
  '# macOS / редакторы', '.DS_Store', '~$*', '',
  '# Секреты', '*.token', '.env', '',
  '# Тяжёлые и воспроизводимые данные (структура сохраняется через .gitkeep)',
  'data/raw/*', 'data/gdc/*', 'data/clinical/*', 'data/recount3/*',
  'data/external/*', 'data/processed/*',
  'results/**', '!results/**/', '!results/**/.gitkeep',
  '*.rds', '*.RDS', '*.bam', '*.fastq.gz', '',
  '# LaTeX / временные файлы рукописи', '*.aux', '*.log', '*.out', '*.toc', '*.synctex.gz', '',
  '# Сохранять маркеры пустых папок', '!.gitkeep'
)
write_file('.gitignore', gitignore)

## ---- 5. PanCancer-HSP.Rproj ---------------------------------------------
rproj <- c(
  'Version: 1.0', '',
  'RestoreWorkspace: No', 'SaveWorkspace: No', 'AlwaysSaveHistory: No', '',
  'EnableCodeIndexing: Yes', 'UseSpacesForTab: Yes', 'NumSpacesForTab: 2',
  'Encoding: UTF-8', '',
  'RnwWeave: Sweave', 'LaTeX: pdfLaTeX'
)
write_file('PanCancer-HSP.Rproj', rproj)

## ---- 6. 00_config.R (только если отсутствует) --------------------------
config_lines <- c(
  '# 00_config.R - central configuration (no hardcoded paths in scripts)',
  'library(here)',
  "panel_candidates <- c(here('data', 'panels', 'panel_HSP.tsv'), here('data', 'panels', 'panel_HSP_draft.tsv'))",
  'cfg <- list(',
  "  dir_panels = here('data', 'panels'),",
  "  dir_raw    = here('data', 'raw'),",
  "  dir_gdc    = here('data', 'gdc'),",
  "  dir_res    = here('results'),",
  '  panel_file = panel_candidates[file.exists(panel_candidates)][1],',
  "  gmt_file   = here('data', 'panels', 'panel_HSP.gmt'),",
  "  projects   = paste0('TCGA-', c('BRCA','LUAD','LUSC','KIRC','KIRP','KICH','LIHC','THCA','PRAD','COAD','READ','STAD','HNSC','BLCA','UCEC','ESCA','CHOL','GBM')),",
  '  min_normal = 5,',
  '  min_pairs  = 10,',
  '  fdr        = 0.05,',
  '  lfc        = 1',
  ')',
  'dir.create(cfg$dir_res, showWarnings = FALSE, recursive = TRUE)',
  'set.seed(42)'
)
write_file('00_config.R', config_lines)

## ---- 7. README.md --------------------------------------------------------
readme <- r"---(# PanCancer-HSP

Pan-cancer анализ транскрипции белков теплового шока (БТШ / HSP) в TCGA: парное сравнение «первичная опухоль – прилежащая норма» одного пациента, три раздельных bulk-показателя (семейно-сбалансированный HSP-score, HSF1-response, ER/UPR) и подготовка статьи о сравнительных изменениях БТШ по типам рака. Часть проекта Pan-Cancer Network Rewiring.

## Статус (@@DATE@@)

- Панель HSP v0.1 (108 генов) собрана в основном проекте.
- Парный анализ TCGA выполнен в основном проекте (скрипты A04, B10, B11; результаты в `docs/stage2_results.md`).
- Скрипты `HSP03`/`HSP04` в этом репозитории — альтернативная реализация (DESeq2, z-score); не запускались и не сверены с результатами основного проекта.
- `HSP05`–`HSP10` — черновики, написанные до решений этапа 2; перед использованием адаптировать под парный дизайн и ранговые показатели.
- Не выполнено: внешнее сравнение с GTEx, анализ чувствительности к чистоте опухоли, составу ткани и ишемии, рисунки.

## Исследовательские вопросы

1. Как меняется экспрессия HSP-генов в опухоли относительно прилежащей нормы того же пациента по типам рака?
2. Согласуются ли между собой HSP-score, HSF1-response и ER/UPR или это разные сигнатуры?
3. Устойчивы ли выводы к выбору контроля (прилежащая норма TCGA и здоровая ткань GTEx), чистоте опухоли и составу микроокружения?
4. Связаны ли показатели с выживаемостью, иммунным микроокружением и осью Rho/PP2A?

## Методика

**Данные.** TCGA, GDC STAR-counts (unstranded), аннотация GENCODE v36; первичная опухоль (код 01) и солидная прилежащая норма (код 11) одного пациента. Пары с несколькими подходящими файлами на одной стороне исключаются. Основной анализ: когорты с ≥10 пар; разведочный: 5–9 пар; при <5 парах модели не строятся.

**Дифференциальная экспрессия.** Как выполнено в основном проекте (B10): фильтр edgeR::filterByExpr, нормализация TMM, limma-voom с робастным эмпирическим Байесом, модель `~ пациент + условие`, эффект = опухоль минус норма. FDR по Бенджамини–Хохбергу на трёх уровнях: транскриптом когорты, панель HSP в когорте, все тесты основных когорт × панель. Разведочные когорты в основное семейство не входят.

**Показатели (раздельно).** HSP-score — среднее восьми семейств с равным весом (шаперонные гены без HSF); HSF1-response — 10 генов, аннотированных в Reactome; ER/UPR — полный набор Hallmark Unfolded Protein Response. Значения — относительные сдвиги рангов внутри когорты, а не кратности; уровни между тканями не объединять. Парные t-тесты, BH по 45 сравнениям показатель × когорта.

**Устойчивость.** Знаковый ранговый критерий Уилкоксона; исключение по одной паре. Запланировано: исключение по одному семейству, чувствительность к чистоте опухоли (CPE) и составу ткани, внешнее сравнение с GTEx (сначала THCA и LIHC, единая обработка TCGA и GTEx), выживаемость (Cox, RMST, мета-анализ), связь с микроокружением и осью Rho/PP2A.

**Ограничения интерпретации.** Прилежащая норма не равна здоровой ткани. Bulk-показатели не доказывают активность HSF1, активацию конкретной ветви UPR или опухолево-клеточное происхождение сигнала.

## Файловая структура

```
@@TREE@@
```

## Скрипты

| Скрипт | Назначение | Статус |
|---|---|---|
| `HSP01_panel_qc.R` | Проверка панели, сопоставление Ensembl ID | в репозитории |
| `HSP02_tcga_download.R` | Загрузка STAR-counts из GDC | в репозитории |
| `HSP03_de_tumor_vs_normal.R` | Парная DE (DESeq2), альтернативная реализация | в репозитории, не запускался |
| `HSP04_hsp_score.R` | HSP-, HSF1-, ER/UPR-показатели (z-score), альтернативная реализация | в репозитории, не запускался |
| `HSP05_heatmap_hsp_score.R` | Heatmap показателей и семейств | planned |
| `HSP06_control_sensitivity.R` | GTEx и чистота опухоли | planned |
| `HSP07_volcano_tables.R` | Вулкан-плоты, сводные таблицы | planned |
| `HSP08_survival.R` | Cox, KM, мета-анализ | planned |
| `HSP09_rmst_timevarying.R` | RMST, зависящие от времени эффекты | planned |
| `HSP10_hsp_tme_rho_axis.R` | Связь с микроокружением и осью Rho/PP2A | planned |
| `A04`, `B10`, `B11` | Манифест, парная DE и показатели, чувствительность (основной проект PanCancerRPK) | вне репозитория; источник результатов этапа 2 |

## Схема пайплайна

```mermaid
flowchart TD
  A["GDC STAR counts<br/>TCGA"] --> B["Инвентаризация и парирование<br/>A04"]
  P["Панель HSP v0.1<br/>108 генов + GMT"] --> C
  B --> C["Парная DE, limma-voom<br/>B10"]
  B --> E["Три показателя<br/>HSP, HSF1, ER/UPR"]
  C --> D["Таблицы, heatmap, volcano"]
  E --> F["Чувствительность<br/>Wilcoxon, leave-one-pair-out<br/>B11"]
  F --> G["Планируется: чистота, состав ткани,<br/>исключение семейств"]
  B --> H["Планируется: GTEx<br/>THCA, LIHC"]
  D --> M["Рукопись<br/>manuscript/"]
  F --> M
  G --> M
  H --> M
```

Текстовый вариант: данные GDC → инвентаризация и пары → (парная DE и три показателя) → чувствительность → [чистота / состав / GTEx / выживаемость / микроокружение] → таблицы и рисунки → рукопись.

## Быстрый старт

```bash
git clone https://github.com/Dan609/PanCancer-HSP.git
cd PanCancer-HSP
Rscript setup_project.R      # создаёт структуру, если чего-то не хватает
```

Затем откройте `PanCancer-HSP.Rproj` в RStudio. Панель (`panel_HSP.tsv`, `panel_HSP.gmt`) скопируйте из основного проекта в `data/panels/`.

## Воспроизводимость

Зафиксировать версии R и пакетов (`sessionInfo()` пишется в `results/logs/`), релиз GDC и аннотацию GENCODE. Данные TCGA в репозиторий не включаются.
)---"
readme <- sub('@@DATE@@', today, readme, fixed = TRUE)
readme <- sub('@@TREE@@', tree_txt, readme, fixed = TRUE)
write_file('README.md', strsplit(readme, '\n', fixed = TRUE)[[1]])

## ---- 8. Шаблоны ---------------------------------------------------------
write_file('data/panels/README.md', c(
  '# Панели генов',
  '',
  'Скопируйте сюда из основного проекта (06_Data/panels):',
  '- `panel_HSP.tsv` - обязательные колонки `symbol`, `family`; желательно `ensembl_id` (GENCODE v36);',
  '- `panel_HSP.gmt` - наборы генов (полная панель, семейства, узкий набор HSF1, пересечения с MSigDB);',
  '- `panel_HSP_coverage.tsv`, `panel_HSP_provenance.tsv` - сверка и источники.',
  '',
  'Панель - каталог для анализа, а не сигнатура активности HSF1.'
))
write_file('manuscript/drafts/manuscript_skeleton.md', c(
  '# Рабочее название',
  '',
  '## Abstract', '', '## Introduction', '', '## Methods', '',
  '## Results', '', '## Discussion and limitations', '',
  '## Data and code availability', '',
  '<!-- Рисунки: manuscript/figures; таблицы: manuscript/tables; дополнительные материалы: manuscript/supplement -->'
))
write_file('manuscript/references/references.bib', c('% BibTeX-библиография проекта PanCancer-HSP'))
write_file('docs/notes/lab_notebook.md', c(
  '# Лабораторный журнал анализа', '',
  paste0('## ', today), '- Структура проекта развёрнута скриптом setup_project.R.'
))

## ---- 9. renv (по желанию) ------------------------------------------------
if (use_renv) {
  if (requireNamespace('renv', quietly = TRUE)) {
    tryCatch(renv::init(project = root, bare = TRUE, restart = FALSE),
             error = function(e) warning('renv не инициализирован: ', conditionMessage(e)))
  } else warning('Пакет renv не установлен: пропуск')
}

## ---- 10. Проверка результата ---------------------------------------------
must_dirs  <- file.path(root, dirs)
must_files <- file.path(root, c('.gitignore', 'PanCancer-HSP.Rproj', 'README.md', '00_config.R'))
missing_d <- must_dirs[!dir.exists(must_dirs)]
missing_f <- must_files[!file.exists(must_files) | file.size(must_files) == 0]
if (length(missing_d) + length(missing_f) > 0) {
  warning('Не создано: ', paste(c(basename(missing_d), basename(missing_f)), collapse = ', '))
} else {
  message('Готово: ', length(dirs), ' папок и 4 ключевых файла на месте.')
}
message('Дальше: открыть PanCancer-HSP.Rproj в RStudio; git add -A; git commit; git push.')
