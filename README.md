# PanCancer-HSP

Pan-cancer анализ транскрипции белков теплового шока (БТШ / HSP) в TCGA: парное сравнение «первичная опухоль – прилежащая норма» одного пациента, три раздельных bulk-показателя (семейно-сбалансированный HSP-score, HSF1-response, ER/UPR) и подготовка статьи о сравнительных изменениях БТШ по типам рака. Часть проекта Pan-Cancer Network Rewiring.

## Статус (2026-12-11)

- Панель HSP v0.1 (108 генов) находится в `data/panels/`.
- Скрипты и результаты парного TCGA и внешних сравнений Toil/GTEx перенесены в `scripts/` и `results/tables/`. См. [команды запуска из PanCancer-HSP](docs/reproduce_hsp_pipeline.md).
- Скрипты `HSP03`/`HSP04` в этом репозитории — альтернативная реализация (DESeq2, z-score); не запускались и не сверены с результатами основного проекта.
- `HSP05`–`HSP10` — черновики, написанные до решений этапа 2; перед использованием адаптировать под парный дизайн и ранговые показатели.
- Сравнения Toil/GTEx выполнены для THCA/LIHC и расширения (включая GBM). Рисунки и [легенды](manuscript/figures/HSP_Figure_and_Table_Legends.md) — в `manuscript/figures/`. Анализ чувствительности к чистоте опухоли, составу ткани и ишемии остаётся открытым.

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
PanCancer-HSP/
├── .gitignore
├── 00_config.R   # пути и параметры
├── PanCancer-HSP.Rproj
├── README.md
├── data/   # данные (содержимое не в Git, кроме panels)
│   ├── clinical
│   ├── external
│   ├── gdc
│   ├── panels/   # панели генов (в Git)
│   │   ├── README.md
│   │   ├── panel_HSP.gmt   # наборы генов, 16 шт. (копировать)
│   │   └── panel_HSP.tsv   # панель v0.1 из основного проекта (копировать)
│   ├── processed
│   ├── raw
│   └── recount3
├── docs/
│   ├── decisions_stage2.md
│   ├── literature
│   ├── literature_consensus.md
│   ├── manuscript_outline.md
│   ├── methods
│   ├── notes/
│   │   └── lab_notebook.md
│   └── stage2_results.md
├── manuscript/   # рукопись (в Git)
│   ├── drafts/
│   │   └── manuscript_skeleton.md
│   ├── figures
│   ├── references/
│   │   └── references.bib
│   ├── submission
│   ├── supplement
│   └── tables
├── reports
├── results/   # результаты (не в Git)
│   ├── figures/
│   │   ├── heatmaps
│   │   ├── qc
│   │   ├── survival
│   │   ├── tme
│   │   └── volcano
│   ├── logs
│   ├── objects
│   ├── qc
│   └── tables
├── scripts/
│   ├── HSP01_panel_qc.R
│   ├── HSP02_tcga_download.R
│   ├── HSP03_de_tumor_vs_normal.R   # альтернативная реализация (DESeq2)
│   ├── HSP04_hsp_score.R   # альтернативная реализация (z-score)
│   ├── HSP05_heatmap_hsp_score.R   # planned
│   ├── HSP06_control_sensitivity.R   # planned
│   ├── HSP07_volcano_tables.R   # planned
│   ├── HSP08_survival.R   # planned
│   ├── HSP09_rmst_timevarying.R   # planned
│   ├── HSP10_hsp_tme_rho_axis.R   # planned
│   └── utils
└── setup_project.R   # этот скрипт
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
| `A04`, `B09`–`B11` | Манифест, панель, парная DE, показатели и чувствительность | `scripts/`; STAR-counts читаются из общего хранилища |
| `A07`–`A08`, `B12`–`B14` | Извлечение и анализ Toil/GTEx | `scripts/`; сохранённые входы в `data/external/` |
| `B15`–`B17` | Визуализация парного TCGA и Toil/GTEx | `scripts/`; повторный экспорт в `results/figures/HSP/` |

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
