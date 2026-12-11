# Воспроизведение HSP-анализа из PanCancer-HSP

Запускайте команды из корня `PanCancer-HSP`. Готовые результаты — `results/tables/HSP_Paired_TCGA`, `results/tables/HSP_GTEx_THCA_LIHC` и `results/tables/HSP_GTEx_Extension`. Ниже приведены команды с отдельными каталогами для пересчёта, чтобы не заменять исходные результаты. Легенды: [HSP_Figure_and_Table_Legends.md](../manuscript/figures/HSP_Figure_and_Table_Legends.md).

## Графики

```sh
Rscript --vanilla scripts/B16_HSP_plot_paired_TCGA.R
Rscript --vanilla scripts/B17_HSP_plot_Toil_GTEx.R
```

По умолчанию создают `results/figures/HSP/`, не меняют `manuscript/figures/`. Можно указать корень проекта и иной выходной каталог двумя аргументами. Нужны `data.table`, `ggplot2`, `scales` и Cairo.

## Панель и парный TCGA

Исходные STAR-counts не дублированы: `HSP_STAR_ROOT` указывает на каталог, **содержащий** `06_Data/`, по умолчанию соседний `PanCancerRPK`. Исторические относительные ссылки в индексах не переписывались. `A04` принимает этот путь как `--star-root`; `B09` и `B10` читают переменную окружения. Локальная копия индекса — `data/gdc/tcga_file_index.tsv`; зафиксированные справочники — `data/external/HSP_reference_snapshots/` (датировка 2026-12-11). Для B09 нужны `here`, `readr`, `jsonlite`; для B10/B11 — `data.table`, `edgeR`, `limma`, `statmod`.

```sh
export HSP_STAR_ROOT="$(cd ../PanCancerRPK && pwd)"
HSP_PANEL_OUTPUT_DIR=results/rebuild/panel Rscript --vanilla scripts/B09_build_HSP_panel.R
python3 scripts/A04_HSP_TCGA_manifest.py --star-root "$HSP_STAR_ROOT" --out results/rebuild/paired --cache data/gdc/hsp_metadata_cache
Rscript --vanilla scripts/B10_HSP_paired_TCGA.R results/rebuild/paired results/tables/HSP_Paired_TCGA/HALLMARK_UNFOLDED_PROTEIN_RESPONSE.gmt results/rebuild/paired
Rscript --vanilla scripts/B11_HSP_score_sensitivity.R results/rebuild/paired
```

Для быстрого теста можно передать один проект последним аргументом B10 (например, `TCGA-CHOL`) и **не** запускать B11 на этом подмножестве: проверки B11 ожидают полные основные когорты. `A04` обращается к GDC при отсутствии кэшированных метаданных.

## Разведочные HSP13/HSP14

Оба скрипта запускаются из корня проекта, используют манифест пар B10 и сверяют MD5 исходных STAR-файлов. Ранги пересчитываются после фильтрации и TMM, а восстановленный family-balanced HSP-score проверяется по B10. Набор пилота: BRCA, KIRC, LUAD (`HSP_PROJECTS` позволяет указать другой набор). По умолчанию скрипты пилота сохраняют его трёхкогортный режим. Для полного расчёта заранее фиксируется [отдельный протокол](methods/hsp13_14_full_protocol.md): двенадцать когорт HSP11 с ≥25 парами (BRCA, COAD, HNSC, KICH, KIRC, KIRP, LIHC, LUAD, LUSC, PRAD, STAD, THCA). Запуски пишут в отдельные `results/HSP13_full/` и `results/HSP14_full/`, не изменяя пилотные файлы. Сначала нужны агрегированный `HSP11_QC.tsv` и локальные входы B10.

```sh
HSP_N_BOOT=999 HSP_N_PERM=999 HSP_CORES=4 Rscript --vanilla scripts/HSP13_full.R
HSP_N_BOOT=999 HSP_N_PERM=999 HSP14_FULL=1 Rscript --vanilla scripts/HSP14_pca_hsp.R
```

Полная ветвь HSP13 использует Louvain (не Walktrap, как пилот); сравнивать оценки модульности разных реализаций напрямую нельзя. В `HSP13_primary_modularity.tsv` приведены основная метрика, парные bootstrap CI и тест обменности; в `HSP13_louvain_seeds.tsv` — три отдельных результата. Полный HSP14 добавляет `HSP14_paired_bootstrap.tsv`. Версии пакетов сохраняются в выходном журнале или `sessionInfo_HSP*.txt`.

Команды для исходного пилота:

```sh
HSP_N_PERM=199 HSP_N_BOOT=199 Rscript --vanilla scripts/HSP13_gene_coexpression_topology.R
HSP_N_PERM=199 HSP_N_BOOT=199 HSP13_COMPLETE=1 Rscript --vanilla scripts/HSP13_gene_coexpression_topology.R
HSP_N_BOOT=199 HSP13_CPE=1 Rscript --vanilla scripts/HSP13_gene_coexpression_topology.R
HSP_N_PERM=199 Rscript --vanilla scripts/HSP14_pca_hsp.R
```

- **HSP13:** `results/HSP13/{all_pairs,CPE_complete,CPE_adjusted}/` (переопределяется `HSP13_OUT`). Обмен меток внутри пары задаёт нуль обменности тканей; статистики сравнивают структуру ранговых корреляций и производные от неё графовые метрики. Это не тест физической перепроводки сети и не тест только равенства ковариаций, устойчивый к различиям маргинальных распределений. В скорректированной ветви ранги отдельно по ткани остаточиваются по рангу опухолевого CPE; корреляции пересчитываются по рангам остатков. В этой ветви используются только парные bootstrap-интервалы с повторной подгонкой, без перестановочных P. Опухолевый CPE не измеряет состав прилежащей ткани. При 199 перестановках минимальное P равно 0.005; отсутствие обнаруженных рёбер после BH не означает отсутствия эффекта.
- **HSP14:** `results/HSP14/` (переопределяется `HSP14_OUT`). PCA по объединённым стандартизованным профилям и PCA центрированных парных разностей описывают разные источники вариации. PERMANOVA учитывает пациента при моделировании и ограничивает перестановки парами, но сама по себе не отделяет сдвиг центра группы от различий дисперсии. Оси отдельных когорт не являются общей шкалой. CPE-чувствительность сравнивает вариацию центрированных разностей на одном наборе полных пар до и после удаления тканеспецифичных наклонов; это не CPE-скорректированная PERMANOVA и не подтверждение HSP11/HSP13.

## Toil/GTEx из сохранённых входов

Нужны `data.table` и `matrixStats`; A08 требует Python 3. Матрицы, манифесты, описания признаков и provenance находятся в `data/external/HSP_Toil_THCA_LIHC/` и `data/external/HSP_Toil_Extension_v1/`.

```sh
Rscript --vanilla scripts/B12_HSP_Toil_GTEx.R data/external/HSP_Toil_THCA_LIHC results/rebuild/toil_pilot
Rscript --vanilla scripts/B13_HSP_GTEx_sex_sensitivity.R results/rebuild/toil_pilot
python3 scripts/A08_HSP_Toil_split.py data/external/HSP_Toil_Extension_v1 results/rebuild/toil_split
Rscript --vanilla scripts/B14_HSP_Toil_extension.R results/rebuild/toil_split results/rebuild/toil_models results/rebuild/toil_extension
```

Повторное извлечение Toil не требуется для запуска этих моделей. Для извлечения заново: `python3 scripts/A07_HSP_Toil_extract.py --help`. Передайте снимки `toil_pheno.gz` и `toil_probe.tsv` из `data/external/HSP_reference_snapshots/`, STAR-референс из общего хранилища (его имя указано в `toil_extraction_provenance.txt`), оригинальный манифест пар и Hallmark GMT из `results/tables/HSP_Paired_TCGA/`, панель из `data/panels/` и, для расширения, `--cohorts data/panels/HSP_GTEx_extension_cohorts.tsv`. Используйте новые каталоги `--out` и `--cache`; извлечение требует доступа к UCSC Xena.
