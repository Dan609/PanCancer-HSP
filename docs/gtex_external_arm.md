# External GTEx arm: THCA and LIHC (reported 2026-12-11)

Source: main project, 07_Results/HSP_GTEx_THCA_LIHC (README.md, toil_hsp_score_contrasts.tsv, toil_hsp_gene_contrasts.tsv, toil_score_sex_sensitivity.tsv). These numbers were not re-run in this repository.

## Data and design
- One matrix for both sides of every comparison: UCSC Xena / Toil, RSEM, log2(TPM + 0.001). Not mixed with GDC STAR counts.
- THCA: 59 TCGA adjacent normals, 504 primary tumors, 265 GTEx Thyroid donors. LIHC: 50 adjacent normals, 369 primary tumors, 108 GTEx Liver donors.
- Effect = difference of mean rank scores (TCGA minus GTEx), not log2FC. BH correction across 12 external score comparisons. Sex standardization as sensitivity analysis.

## Adjacent normal minus GTEx
| Cohort | HSP (equal family weights) | HSF1 response | ER/UPR |
|---|---|---|---|
| THCA | +0.0092 | +0.0408 | +0.0135 |
| LIHC | -0.0067 | -0.0147 | -0.0094 |

- THCA: all three higher in adjacent normal; differences persist after sex standardization.
- LIHC: all three lower before standardization; after it only ER/UPR keeps FDR < 0.05.

## Primary tumor minus GTEx
| Cohort | HSP (equal family weights) | HSF1 response | ER/UPR |
|---|---|---|---|
| THCA | -0.0114 | -0.0022 | +0.0066 |
| LIHC | +0.0006 | +0.0009 | +0.0032 |

- THCA: HSP lower, ER/UPR higher, no convincing HSF1 difference from GTEx. The ER/UPR increase holds in the full tumor cohort and after sex standardization; restricted to tumors of the paired subset the 95% CI includes zero.
- LIHC: none of the three scores reaches FDR < 0.05 against GTEx. At gene level 86 of 100 tested panel genes pass FDR in tumor vs GTEx (64 higher, 22 lower), so equal scores do not mean equivalence.
- Paired control in the same Toil matrix: THCA HSF1 response tumor minus adjacent normal = -0.0421 (59 pairs); LIHC all three scores higher in tumor than adjacent normal (50 pairs).

## Reading
Tumor-minus-adjacent is roughly tumor-minus-GTEx minus adjacent-minus-GTEx. For THCA HSF1: -0.0022 - 0.0408 = about -0.043, close to the reported -0.0421. The paired decrease therefore mostly reflects an adjacent normal that is elevated relative to healthy thyroid, while the tumor sits near GTEx. For LIHC the tumor is near GTEx and the adjacent normal is below it, which produces the positive paired differences. This is arithmetic on reported values (same matrix and gene universe assumed), not a separate analysis.

## Consequence for the manuscript
- The paired TCGA contrast stays the primary analysis. GTEx shows how much the conclusion depends on the normal reference; it does not explain why the references differ.
- Do not pool TCGA and GTEx normals. Statements such as score lower in tumor must name the reference.
- Common processing and sex standardization do not remove differences in ischemia, tissue handling, background pathology and cell composition.
- Only THCA and LIHC were run; no generalization to other cohorts.
