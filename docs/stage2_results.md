# Stage 2 results: paired TCGA (reported 2026-12-11)

Source: report from the main project (PanCancerRPK/07_Results/HSP_Paired_TCGA, scripts A04, B10, B11). These numbers were not re-run in this repository.

## Cohorts
- 10,897 local STAR-count files across 32 projects (TCGA-LAML is absent from the local index; an earlier note said 33).
- 715 patients with a primary tumor and a solid adjacent normal; 16 excluded because more than one eligible file existed on one side; 699 unambiguous pairs remain.
- Primary analysis: 15 cohorts, 668 pairs (>= 10 pairs per cohort). Exploratory: CHOL (8 pairs) and READ (9 pairs). No model with fewer than 5 pairs. The remaining candidate pairs sit in cohorts below the modelling threshold.

## Method as run (main project)
- Raw GDC STAR unstranded counts, GENCODE v36; edgeR::filterByExpr, TMM, limma-voom with robust empirical Bayes; design ~ patient + condition; effect = tumor minus normal.
- BH reported at three scopes (within-cohort transcriptome, within-cohort HSP panel, across primary cohort x HSP tests); exploratory rows are outside the primary family.
- Scores: mean of centred within-sample normalized gene ranks, one protein-coding universe per cohort. HSP score = equal-weight mean of 8 family means; HSF1 response = 10 curated Reactome genes; ER/UPR = full Hallmark UPR input (113 source genes) after mapping and expression filtering. Paired t-tests, BH across 45 score x cohort tests.
- Score values are relative rank changes inside a cohort, not fold changes; do not pool score levels across tissues.

## Results
- 98-100 of 108 panel genes tested per cohort; 1,488 gene x cohort tests in the primary analysis; 973 with BH FDR < 0.05 (612 higher, 361 lower in tumor). Examples: PPIA higher in 15/15 cohorts, HSPB6 lower in 14/15.

| Score | Higher in tumor | Lower in tumor | Not significant (FDR < 0.05) |
|---|---|---|---|
| HSP, 8 families with equal weight | 3 | 7 | 5 |
| HSF1 response, 10 Reactome genes | 1 | 12 | 2 |
| ER/UPR, full Hallmark | 14 | 0 | 1 |

- Wilcoxon signed-rank kept 10/10, 12/13 and 14/14 of the originally significant comparisons.
- Leave-one-pair-out: direction of the mean effect kept in 14/15 cohorts for HSP and 15/15 for both stress scores.
- Reading: the three bulk scores are not interchangeable. This does not show HSF1 suppression or activation of a specific UPR branch in malignant cells.

## Differences from scripts in this repository
| Aspect | Run in main project (B10/B11) | This repo (HSP03/HSP04) |
|---|---|---|
| Differential expression | limma-voom, ~ patient + condition | DESeq2, ~ patient + cond |
| Scores | rank-based | z-score based |
| HSF1 set | 10 Reactome genes | GMT set HSF1_narrow (name unverified) |
| ER/UPR set | full Hallmark UPR | draft 12-gene list |

The results above come from B10/B11, not from HSP03/HSP04. Align or label HSP03/HSP04 as an alternative implementation before citing numbers from them.

## Not done
- GTEx external arm (plan: THCA vs Thyroid and LIHC vs Liver first, common quantification of TCGA and GTEx, three groups: tumor, adjacent normal, healthy GTEx).
- Sensitivity to purity, cell composition, ischemia and tissue handling.
- Figures.

## Suggested checks (recommendations, not results)
- Leave-one-family-out for the HSP score: equal family weights give the 2-gene HSPD/HSPE family the same weight as DNAJ (48 genes) and the heterogeneous co-chaperone/immunophilin block.
- Check whether PPIA (an immunophilin, 15/15 up) drives the co-chaperone family and thereby the HSP score.
