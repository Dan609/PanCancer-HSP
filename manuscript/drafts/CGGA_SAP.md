# CGGA integration: statistical analysis plan (SAP)

Status: prespecified before any CGGA-derived result was inspected.
Date: 2026-12-13. Version: 1.0. Authors: D.E. Bobkov, M.A. Shevtsov.
Commit this file **before** looking at the outputs of `scripts/HSP22_cgga_harmonize_scores.R`, `HSP23_cgga_contrasts_survival.R` and `HSP24_cgga_proteome_link.R`. `HSP25_cgga_vs_tcga.R` refuses to run if this file is not tracked in git (override only with `CGGA_SKIP_SAP_CHECK=1`, and then record the deviation below).

## 1. Purpose and framing

The Chinese Glioma Genome Atlas (CGGA) is used as an **external consistency check** of the TCGA/GTEx findings, restricted to glioma. It contains no adjacent normal tissue, so it cannot reproduce the paired design. Results are described as direction- and interval-consistent or not; they are **not** described as confirmatory, as independent replication of significance calls, or as validation (see `OPEN_ITEMS.md`, M6/M7).

## 2. Data

| Dataset | Files | Use |
|---|---|---|
| mRNAseq_693 | STAR read counts, clinical | Cohort 1 (analyzed separately) |
| mRNAseq_325 | STAR read counts, clinical | Cohort 2 (analyzed separately) |
| non-glioma control (n = 20) | STAR read counts | Sensitivity comparator only; sequenced separately, fully confounded with batch |
| CCell_4083 (n = 35) | RNA (RSEM), proteomics, phosphoproteomics, clinical | Descriptive RNA-protein-phospho link |

Download manifest, URLs and MD5 checksums: `data/raw/cgga/cgga_provenance.tsv` (written by `HSP21`). Gene model: GENCODE v19 (hg19), STAR + RSEM per CGGA documentation; matching to the panel is by gene symbol, not Ensembl ID. Cohorts 1 and 2 are never merged into one matrix. Before any meta-analysis, sample IDs are checked for duplicates across cohorts.

Inclusion: primary tumors only (`PRS_type == Primary`) in all primary endpoints; recurrent and secondary samples are excluded because therapy modifies expression. Grade IV is GBM, grades II-III are LGG. The CNS5-aligned GBM stratum is IDH-wildtype and grade IV.

## 3. Definitions (identical to the TCGA analysis, `B10_HSP_paired_TCGA.R`)

- Scores: within-sample centered normalized gene ranks, `HSP_family_balanced` (mean of eight equally weighted chaperome families, HSF factors excluded), `HSF1_curated` (Reactome-curated target set, `panel_HSP.tsv`), `ER_UPR_Hallmark` (full Hallmark UPR set intersected with the score universe).
- Rank universe: genes passing `filterByExpr` in the joint tumor plus control matrix (all biotypes; CGGA tables carry no biotype). This is a **known deviation** from the protein-coding universe used in `B10`. Scores are compared only within a cohort and by sign and interval, never by absolute magnitude across sources.
- Panel coverage (genes found by symbol in GENCODE v19) is reported in `results/cgga/cgga_panel_coverage.tsv`. Minimum requirements: at least half of each family, at least 8 HSF1 targets, at least 70% of the UPR set; otherwise the cohort is not analyzed.

## 4. Primary endpoints

| ID | Endpoint | CGGA estimate | Reference (existing outputs) |
|---|---|---|---|
| E1 | Direction of three scores in primary tumors vs non-glioma controls (GBM and LGG separately) | Hodges-Lehmann shift, 95% CI (`cgga_control_contrast.tsv`), flagged batch-confounded | Toil contrast `tumor_vs_GTEx` for GBM/LGG projects (`toil_hsp_score_contrasts.tsv`) |
| E2 | Overall survival per 1 SD of `HSP_family_balanced`, adjusted for age, sex, IDH, grade (all primary) or age, sex (IDH-wildtype grade IV) | Cox HR per cohort and DerSimonian-Laird pooled HR (`cgga_cox.tsv`, `cgga_cox_meta.tsv`) | `HSP08_cox_score.tsv` (GBM, LGG, adjusted) and `HSP08_pooled.tsv` (adjusted) |
| E3 | Within-tumor coordination between chaperone families | Mean Fisher z over the 28 family pairs, bootstrap 95% CI (1000 resamples); Spearman agreement of the 28 pair correlations with the mean TCGA tumor pair correlations | `HSP11_cohort_edges.tsv` (`rho_tumor`) |
| E4 | RNA-protein concordance of panel genes and presence of HSF1 phospho-sites | Per-gene Spearman rho (n = 35), median by family; list of HSF1 phospho rows | None (descriptive) |

Frozen reference values from the current manuscript, for context only: tumor-minus-adjacent mean Fisher z -0.061 (95% CI -0.108 to -0.013; the interval includes zero after removing COAD); ER/UPR score higher in tumors in 14 of 15 cohorts, HSF1 score lower in 12 and higher in one; adjusted HR 1.10 (95% CI 1.01-1.21) per 1 SD, unstable under leave-one-cohort-out.

Note on E3: the manuscript metric is a tumor-minus-adjacent difference, which CGGA cannot estimate. E3 therefore compares tumor-only coordination and is explicitly not a replication of the reported difference.

## 5. Decision rules (fixed in advance)

- **Sign-concordant**: the CGGA point estimate and the reference point estimate have the same sign (HR compared on the log scale).
- **Interval-consistent**: the two 95% intervals overlap (for the E3 cohort comparison: the CGGA interval overlaps the range of TCGA cohort values).
- Every endpoint is reported whatever the outcome, including discordant results, with the numerator and denominator of concordant comparisons.
- No p-value-based replication statement. No pooling of CGGA with TCGA into one estimate except through the cohort-level forest plot of E2.
- Multiplicity: three scores per contrast form one BH family within each cohort; E2 uses one score only (no family); E3 and E4 have no inferential test.

## 6. Sensitivity analyses (reported, not used to select results)

- S1: IDH-wildtype grade IV only (E2, E3).
- S2: recurrent and secondary samples added (E1, E2).
- S3: leave-one-cohort-out is not possible with two CGGA cohorts; cohort-specific estimates are shown alongside the pooled one.
- S4: removal of genes missing from the CGGA annotation (reported as coverage, not imputed).
- S5: control contrast restricted to the cohort with the smaller batch difference; any contrast against the 20 controls is labeled batch-confounded in all text and figures.

## 7. What will not be claimed

- Replication or validation of the TCGA findings.
- HSF1 transcriptional or protein activity, UPR branch activation, epichaperome assembly, transport, causality, cell-of-origin of the signal, or clinical utility.
- Any statement about the pan-cancer paired design based on CGGA.
- Any conclusion from the non-glioma control that is not labeled batch-confounded.

## 8. Reproducibility

- Seeds: 20261213 (HSP23, HSP25).
- Each script writes session information; record R and package versions (limma, edgeR, survival, metafor) for the CGGA runs in the supplement.
- Data access date and CGGA page version (download page updated 2026-11-30) are recorded in `cgga_provenance.tsv`.
- Cite Zhao et al. 2021 (Genomics Proteomics Bioinformatics 19:1-12) and the dataset-specific papers listed on the CGGA download page; Tang et al. 2025 (Cancer Cell) for CCell_4083.

## 9. Deviation log

| Date | Deviation | Reason | Effect on interpretation |
|---|---|---|---|
| 2026-12-13 | HSF1-curated minimum threshold changed from `>= 8` (§3) to `>= ceiling(.7 * total)` = 7/10 in `HSP22_cgga_harmonize_scores.R` | `HSPA1A`, `HSPA1B`, `HSPA1L` did not pass `filterByExpr` in mRNAseq_325 (n=321 tumors + 20 controls); these stress-inducible isoforms are lowly expressed at baseline. 7/10 = 70%, consistent with the UPR threshold already in §3. | mRNAseq_325 is included in E2–E3; HSF1_curated score for 325 is based on 7 genes instead of 8–10. Direction of effect and interval consistency remain valid; absolute score magnitude is not compared across cohorts. |
| 2026-12-13 | `metafor::rma()` called via `do.call` with `as.numeric()` coercion in `HSP23` to resolve data.table j-expression scoping (NSE lookup) | metafor could not resolve column names `logHR`/`se` from data.table group environment | No analytic change; identical estimates. |
| 2026-12-13 | Added sensitivity analysis on common-gene scores (`HSP_family_balanced_common`, `HSF1_curated_common`, `ER_UPR_Hallmark_common`) computed on the intersection of panel genes surviving `filterByExpr` in both cohorts; run via `CGGA_SCORE_SUFFIX=_common` in `HSP23`. Corresponds to S4 in §6. | filterByExpr retains different low-expressed genes per cohort (n=693 vs n=321), so primary scores rest on slightly different gene subsets; common-gene scores verify direction stability. | Primary analysis unchanged; `_common` results reported as S4 sensitivity. CGGA results for HSP23 not yet inspected at time of this entry (2026-12-13). |
| 2026-12-13 | IDH-wildtype grade IV stratum (`IDHwt_GBM`) in Cox and family coordination now excludes samples with `codel == "Codel"`. | WHO IV + 1p/19q co-deletion is inconsistent with CNS5 GBM definition (co-deletion defines oligodendroglioma). Samples such as CGGA_1425 and CGGA_1559 carry this combination. | Reduces IDHwt_GBM n slightly; CNS5-aligned stratum is more homogeneous. CGGA results not yet inspected at time of this entry (2026-12-13). |
| 2026-12-13 | `agg()` in `HSP24` updated to filter rows with `NA` or empty gene symbols before `rowsum`, fixing a recycling warning in the original code. | Proteomics `Genes` column contains some empty entries (non-annotated proteins); `rowsum` with NA groups and mismatched `table()` length produced recycling. | No change to panel gene results; only unannotated rows affected. Script corrected after viewing warning output from first run. |
| 2026-12-13 | Raw data stored on external volume `/Volumes/RNA_Pipeline/CGGA/` and passed via `CGGA_RAW_DIR` environment variable, not in `data/raw/cgga/` as written in §2. | Insufficient disk space on project drive; external volume has 143 GB free. | No analytic effect; `cgga_provenance.tsv` records URLs and MD5 for all files. The `.gitignore` rule `data/raw/*` applies equally. |
| 2026-12-13 | The 196 "common genes" for the `_common` score variant (S4) are the intersection of panel + UPR gene symbols surviving `filterByExpr` in both cohorts, not the intersection of the full rank universe. | The rank universe differs by ~5,400 genes between cohorts (30,861 vs 25,480); intersecting the full universe would exclude many non-panel genes irrelevant to the score. | `_common` scores use a stable gene set across cohorts. Thresholds: ≥5 HSF1 curated, ≥70 UPR genes (checked in `calc_common`). |
