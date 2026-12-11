# HSP pan-cancer | Stage 2: paired TCGA

## Inputs and eligibility

- Local `06_Data/tcga_file_index.tsv`: 10,897 STAR-count files across **32** projects (TCGA-LAML unavailable in this index). One-to-one GDC file-UUID lookup; verify local filename, byte size, workflow, project and file-to-aliquot linkage. The analysis verifies the GDC MD5 for each modeled file. `01` = Primary Tumor; `11` = Solid Tissue Normal. Patient pairing is within project.
- 715 cases with both types. Exclude 16 cases with >1 eligible file in either arm, without choosing based on counts. Retain 699 unambiguous candidate pairs; model 668 pairs in 15 primary-reporting cohorts (≥10 pairs) and 17 pairs in two exploratory cohorts (5–9; CHOL and READ). No model below five pairs. These are reporting thresholds, not guarantees of power.
- `06_Data/panels/panel_HSP.tsv` v0.1; full Hallmark UPR GMT copied here. The HSF1 set is a Reactome transcriptional-response proxy, not an activity assay. The ER/UPR score uses full Hallmark (113 source genes), not the eight-gene HSP intersection.

## Methods and outputs

Raw GDC STAR unstranded counts, GENCODE v36. Filter low expression (`edgeR::filterByExpr`, grouped by tissue status), TMM normalization, limma-voom and robust empirical Bayes, design `~ patient + condition`; effect = tumor minus normal. Estimate the mean–variance relation on all retained genes, then extract the HSP panel by stable Ensembl ID. Preserve filtered panel entries as untested; report log2FC, 95% CI and distinct BH scopes (within-cohort transcriptome, within-cohort HSP, and across primary cohort × HSP tests). Exploratory rows are not part of the primary BH family.

Scores average centered normalized within-sample gene ranks, with a single filtered protein-coding universe per cohort. HSP score averages the eight family means equally; the HSF1 response score uses the ten curated genes; ER/UPR uses the full Hallmark input after symbol mapping and expression filtering. Paired t-tests report mean paired differences and 95% CIs. BH adjusts all 45 primary score × cohort tests together. Sensitivity checks use Wilcoxon signed-rank with the same primary BH family, and leave-one-pair-out direction checks. Positive/negative values are relative rank changes, not fold changes. Since the score universe is cohort-specific, do not pool score levels across tissues.

| File | Contents |
|---|---|
| `tcga_file_sample_manifest.tsv` | File → aliquot → sample → patient; selected pairs and expected MD5. |
| `tcga_paired_cohort_inventory.tsv` | Per-project sample and pair counts. |
| `tcga_de_HSP.tsv` | 108 panel rows per modeled project, including untested genes. |
| `tcga_score_samples.tsv` | Three scores per sample in modeled pairs. |
| `tcga_score_paired_tests.tsv` | Cohort-level contrasts for each score. |
| `tcga_score_sensitivity.tsv` | Signed-rank and leave-one-pair-out checks. |
| `tcga_run_qc.tsv` / `tcga_model_provenance.txt` | Coverage, library-size ranges, hashes, model and R session. |

## Reproduce

From the repository root, point `OUT` to a new directory and `META_CACHE` to a cache directory; do not overwrite the original run. Requires Python 3 and R with data.table, edgeR, limma and statmod.

```sh
python3 01_Scripts/TrackA_Data/A04_HSP_TCGA_manifest.py --root . --out "$OUT" --cache "$META_CACHE"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript --vanilla 01_Scripts/TrackB_Panels/B10_HSP_paired_TCGA.R "$OUT" 07_Results/HSP_Paired_TCGA/HALLMARK_UNFOLDED_PROTEIN_RESPONSE.gmt "$OUT"
Rscript --vanilla 01_Scripts/TrackB_Panels/B11_HSP_score_sensitivity.R "$OUT"
```

## Manuscript starting point

**Results.** In the 15 primary TCGA cohorts (668 matched tumor–normal pairs), 973 of 1,488 tested HSP gene–cohort combinations met a BH-adjusted P-value threshold of 0.05 across the primary test family (612 higher and 361 lower in tumors). The Hallmark unfolded protein response rank score was higher in tumors in 14 cohorts, whereas the Reactome-curated HSF1 response rank score was lower in 12 and higher in one (paired t-tests, BH-adjusted P < 0.05 across 45 score–cohort tests). The family-balanced HSP score increased in three and decreased in seven cohorts. These results indicate that the three bulk transcriptional scores are not interchangeable; they do not establish suppression of HSF1 activity or activation of a specific UPR branch in malignant cells.

**Figure plan.** A: cohort inclusion and pair counts; B: per-cohort HSP log2FC heatmap with filtered genes marked separately; C: three panels of paired score effects and CIs. Add purity/composition and GTEx comparisons as sensitivity/external panels only when available. Do not present a single pooled effect across tissues.

## External GTEx arm — not run

Use an externally harmonized TCGA + GTEx release (one common quantification pipeline; pin release, annotation, measurement unit and sample metadata). First pilot HNSC only if a defensible anatomic match exists, or prioritize clearer correspondences such as THCA ↔ Thyroid and LIHC ↔ Liver; review histology and donor/control exclusions. Work with three groups wherever available: TCGA tumor, TCGA adjacent normal, and GTEx healthy tissue. Use one fixed gene universe within each external tissue contrast, compare adjacent TCGA against healthy GTEx as a diagnostic benchmark, then report the cross-source tumor–GTEx effect separately rather than pooling normal sources. Source, postmortem ischemia and tissue processing may remain confounded even after common quantification. Use donor IDs to prevent pseudoreplication; do not attach GTEx controls to TCGA patient pairs. Do not relabel the old `A03_gtex_normal.R` data as GTEx v10 without source verification.

## Interpretation limits

No sample exclusions for tumor purity, cell composition, ischemia or collection method were applied beyond the eligibility rules above; technically valid paired libraries were not pruned based on observed effects. Pairing addresses patient-level differences but not tissue composition or handling. The 16 excluded QC-ambiguous candidate pairs require a separately specified aliquot selection rule if included in sensitivity analysis. The external arm, purity/handling sensitivity and figure rendering are not part of this run.
