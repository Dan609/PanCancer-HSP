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

## Toil/GTEx из сохранённых входов

Нужны `data.table` и `matrixStats`; A08 требует Python 3. Матрицы, манифесты, описания признаков и provenance находятся в `data/external/HSP_Toil_THCA_LIHC/` и `data/external/HSP_Toil_Extension_v1/`.

```sh
Rscript --vanilla scripts/B12_HSP_Toil_GTEx.R data/external/HSP_Toil_THCA_LIHC results/rebuild/toil_pilot
Rscript --vanilla scripts/B13_HSP_GTEx_sex_sensitivity.R results/rebuild/toil_pilot
python3 scripts/A08_HSP_Toil_split.py data/external/HSP_Toil_Extension_v1 results/rebuild/toil_split
Rscript --vanilla scripts/B14_HSP_Toil_extension.R results/rebuild/toil_split results/rebuild/toil_models results/rebuild/toil_extension
```

Повторное извлечение Toil не требуется для запуска этих моделей. Для извлечения заново: `python3 scripts/A07_HSP_Toil_extract.py --help`. Передайте снимки `toil_pheno.gz` и `toil_probe.tsv` из `data/external/HSP_reference_snapshots/`, STAR-референс из общего хранилища (его имя указано в `toil_extraction_provenance.txt`), оригинальный манифест пар и Hallmark GMT из `results/tables/HSP_Paired_TCGA/`, панель из `data/panels/` и, для расширения, `--cohorts data/panels/HSP_GTEx_extension_cohorts.tsv`. Используйте новые каталоги `--out` и `--cache`; извлечение требует доступа к UCSC Xena.
