# GTEx extension: 10 more tumor types (reported 2026-12-11)

Source: main project, 07_Results/HSP_GTEx_Extension (README.md, toil_hsp_qc.tsv, toil_hsp_score_contrasts.tsv, toil_hsp_gene_contrasts.tsv). These numbers were not re-run in this repository. Follows docs/gtex_external_arm.md (THCA, LIHC).

## Design
- Same UCSC Xena / Toil matrix (RSEM, log2(TPM + 0.001)) for both sides of each comparison.
- 12 tumor cohort vs GTEx tissue pairings: GBM (Cortex and Frontal Cortex BA9 separately), LGG (Cortex), LUAD and LUSC (Lung), KIRC and KIRP (Kidney Cortex), COAD (Transverse and Sigmoid separately), PRAD (Prostate), STAD (Stomach), PAAD (Pancreas).
- Adjacent normal vs GTEx was computed only where at least 5 adjacent normals exist (not for LGG with 0, nor PAAD with 4). Then primary tumor vs GTEx.
- Effect = difference of mean rank scores (TCGA minus GTEx), not log2FC. Significance marking: BH FDR < 0.05 across 66 external score comparisons in this extension.

## GBM, brain regions kept separate
Samples: 153 primary GBM, 5 adjacent normals (no pairs with tumors; exploratory only), 100 GTEx Cortex donors, 98 GTEx BA9 donors after removing ambiguous repeats within region.

| Contrast | HSP (equal family weights) | HSF1 response | ER/UPR |
|---|---|---|---|
| Adjacent normal GBM minus Cortex | +0.0059 | -0.0085 | +0.0194 |
| Adjacent normal GBM minus BA9 | -0.0061 | -0.0117 | +0.0129 |
| Primary GBM minus Cortex | -0.0078 | -0.0223 | +0.0640 |
| Primary GBM minus BA9 | -0.0198 | -0.0255 | +0.0575 |

- Primary GBM: ER/UPR higher, HSP and HSF1 response lower against both references; magnitudes differ by region, directions do not.
- Adjacent normal (n = 5): HSP changes sign between Cortex and BA9; exploratory only.
- Robustness to choice of cortical reference is not independent replication: same tumor sample, and GTEx donors may overlap between regions.

## Other cohorts, primary tumor vs GTEx
Arrows refer to the tumor vs GTEx contrast only; a dash means FDR >= 0.05.

| Cohort | GTEx control (donors) | TCGA adjacent normals | HSP / HSF1 / ER/UPR |
|---|---|---|---|
| LGG | Cortex, 100 | 0 (contrast not computed) | down / down / up |
| LUAD | Lung, 252 | 59 | down / down / up |
| LUSC | Lung, 252 | 50 | - / down / up |
| KIRC | Kidney Cortex, 28 | 72 | - / - / up |
| KIRP | Kidney Cortex, 28 | 32 | - / - / - |
| COAD | Transverse, 165; Sigmoid, 137 | 41 | down / down / up with both references |
| PRAD | Prostate, 100 | 52 | up / down / up |
| STAD | Stomach, 170 | 36 | down / down / up |
| PAAD | Pancreas, 163 | 4 (contrast not computed) | - / up / down |

- COAD: directions identical for both colon regions; the size of the HSF1 decrease depended noticeably on region.
- PAAD: HSF1 and ER/UPR directions are opposite to GBM and several other cohorts. Four adjacent normals did not allow the control comparison by the same rule.

## Reading (author's tally from the table above, not a separate analysis)
Across the 12 tumor cohorts with GTEx contrasts (these 10 plus THCA and LIHC from docs/gtex_external_arm.md): ER/UPR higher in tumor in 9, no difference in 2 (LIHC, KIRP), lower in 1 (PAAD); HSF1 response lower in 7, no difference in 4 (THCA, LIHC, KIRC, KIRP), higher in 1 (PAAD). Directions broadly match the paired TCGA pattern (ER/UPR higher, HSF1 response lower, HSP mixed). Cohorts are not independent: LUAD and LUSC share GTEx Lung donors, KIRC and KIRP share Kidney Cortex, GBM and LGG share Cortex, and COAD and GBM use two regions each.

## Limits
- No contrast separates tumor programme from differences in cell composition, gray/white matter, ischemia and tissue handling.
- GTEx Pancreas and Kidney Cortex are poor matches for ductal/stromal PDAC and for papillary tumors; read PAAD, KIRC and KIRP cautiously (only 28 Kidney Cortex donors).
- Bulk scores do not show HSF1 or UPR-branch activity in malignant cells.

## GBM project audit (from the separate GBM project)
- script/TCGA_plus_GTEx.R already contains the Cortex/BA9 idea; used as a design hint, not ported (it mixes a recount2 branch with an attempt to download GTEx via GDCquery).
- from_old_TCGA-GBM holds differential coexpression CSVs, GraphML networks and immune scores; usable to compare HSP modules with the earlier network analysis after sample reconciliation.
- The figure of 936 BA9 normals from an old note was not carried over: no manifest confirming that composition was found.
- Not yet done: Rembrandt/GSE108474 phenotype check for non-oncologic controls; CGGA for signature vs subtype within gliomas (not as a healthy normal); GLASS.
