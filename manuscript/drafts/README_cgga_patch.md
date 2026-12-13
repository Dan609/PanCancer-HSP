# README patch: CGGA external consistency check (apply to README.md)

Apply the blocks below at the indicated places. Nothing here changes existing numbers of the TCGA/GTEx analysis.

---------------------------------------------------------------------------
## [1] Table of contents: add after "Mathematics"
---------------------------------------------------------------------------
Replace the list with (new item 6; later numbers shift by one):

1. [Mission](#mission)
2. [Research questions](#research-questions)
3. [Headline results](#headline-results)
4. [Study design](#study-design)
5. [Mathematics](#mathematics)
6. [External consistency check in glioma (CGGA)](#external-consistency-check-in-glioma-cgga)
7. [Technology stack](#technology-stack)
8. [Repository structure](#repository-structure)
9. [Scripts](#scripts)
10. [Quick start](#quick-start)
11. [Data provenance and availability](#data-provenance-and-availability)
12. [Interpretation limits](#interpretation-limits)
13. [Status and roadmap](#status-and-roadmap)
14. [Citation, license, contact](#citation-license-contact)

---------------------------------------------------------------------------
## [2] Headline results: add one row at the end of the table
---------------------------------------------------------------------------
| External consistency (CGGA; non-confirmatory) | Two glioma RNA-seq cohorts, n = 651 primary tumors (422 and 229), analyzed separately under a plan fixed before analysis (`manuscript/submission/CGGA_SAP.md`, initial commit b95fea9). Contrast direction vs Toil: 11 of 12 estimates sign-concordant (non-glioma control confounded with batch). Adjusted HR per SD of the HSP score: 1.042 and 0.885 (pooled 0.969; all 95% CIs include 1); IDH-wildtype grade IV: 1.04-1.05 (pooled 1.047, 0.892-1.230). Family coordination differs between the two cohorts more than between CGGA and TCGA (IDH-wildtype grade IV: mean Fisher z 0.107 and 0.335). RNA vs protein score in 35 tumors: Spearman -0.013. Neither confirms nor contradicts the TCGA results. |

Also change the sentence above the table to: "...subject to change until submission. The CGGA row is a non-confirmatory consistency check, not a replication."

---------------------------------------------------------------------------
## [3] Study design (Mermaid): add before the closing of the flowchart
---------------------------------------------------------------------------
  R["CGGA glioma cohorts + CCell_4083<br/>HSP21, HSP22"] --> S2["Contrasts, Cox, coordination, RNA-protein<br/>HSP23, HSP24"]
  E --> S2
  S2 --> T2["Concordance with TCGA/Toil (E1-E4)<br/>HSP25, HSP26"]
  T2 --> M

---------------------------------------------------------------------------
## [4] New section: insert after "Mathematics" (before "Technology stack")
---------------------------------------------------------------------------
## External consistency check in glioma (CGGA)

The Chinese Glioma Genome Atlas (CGGA) is used as an **external consistency check** of the TCGA/GTEx findings, restricted to glioma. CGGA has no paired adjacent normal tissue, so it cannot repeat the paired design; the analysis asks only whether directions and intervals are compatible with the TCGA/Toil results. It is non-confirmatory: no statement of replication or validation is made.

### Data

| Dataset | Content | Use |
|---|---|---|
| mRNAseq_693 | STAR read counts + clinical (GENCODE v19 annotation) | Cohort 1, primary tumors n = 422 |
| mRNAseq_325 | STAR read counts + clinical | Cohort 2, primary tumors n = 229 |
| non-glioma control (n = 20) | STAR read counts | Sensitivity comparator only; confounded with batch |
| CCell_4083 (n = 35) | RNA (RSEM), proteomics, phosphoproteomics | Descriptive RNA-protein-phospho link |

The two RNA-seq cohorts are analyzed separately and never merged. The CNS5-aligned sensitivity stratum is IDH-wildtype grade IV without 1p/19q codeletion.

### Endpoints (prespecified in `manuscript/submission/CGGA_SAP.md`)

| ID | Endpoint | Reference |
|---|---|---|
| E1 | Direction of tumor-minus-control shifts of the three scores | Toil `tumor_vs_GTEx` contrasts |
| E2 | Adjusted Cox HR per 1 SD of the HSP score; primary stratum = all primary tumors, sensitivity S1 = IDH-wildtype grade IV | `HSP08_cox_score.tsv`, `HSP08_pooled.tsv` |
| E3 | Mean Fisher z over the 28 family pairs and agreement of pair correlations with TCGA | `HSP11_cohort_edges.tsv` |
| E4 | RNA-protein concordance and detection of HSF1 phosphosites | none (descriptive) |

Estimates are called sign-concordant when point estimates (HR on the log scale) have the same sign, and interval-consistent when 95% intervals overlap. Significance is never compared across sources.

### Mathematics (CGGA additions)

**Control contrast (E1).** Hodges-Lehmann shift of a rank score between tumors and the non-glioma control, with the Wilcoxon 95% interval.

**Survival and pooling (E2).** For cohort $k$, the Cox log hazard ratio $\hat\theta_k$ per 1 SD is adjusted for age and sex, and for IDH status and grade IV in the primary stratum. The two cohorts are pooled with a DerSimonian-Laird random-effects model:

$$
\hat\mu=\frac{\sum_k w_k\hat\theta_k}{\sum_k w_k},\qquad w_k=\frac1{v_k+\hat\tau^2},\qquad
\hat\tau^2=\max\!\left(0,\frac{Q-(K-1)}{\sum_k w^{\mathrm{FE}}_k-\sum_k (w^{\mathrm{FE}}_k)^2/\sum_k w^{\mathrm{FE}}_k}\right),\qquad Q=\sum_k w^{\mathrm{FE}}_k(\hat\theta_k-\hat\mu^{\mathrm{FE}})^2 .
$$

The heterogeneity test is $Q\sim\chi^2_{K-1}$ (with $K=2$ it has little power); the p-value of the pooled effect and the p-value of heterogeneity are different quantities and are reported separately.

**Coordination (E3).** Within tumors, the Spearman correlation between family scores is computed for each of the 28 family pairs and Fisher-transformed; the mean over pairs is

$$
\bar z=\binom{F}{2}^{-1}\sum_{f<g}\tanh^{-1}\rho_{fg},\qquad F=8,
$$

with a bootstrap over patients (1,000 resamples). Agreement with TCGA is the Spearman correlation between the 28 CGGA pair correlations and the mean TCGA tumor correlation of the same pairs; because pairs share families, this is a descriptive agreement and not a formal test. The tumor-minus-adjacent difference reported for TCGA cannot be estimated in CGGA.

### How to run

```bash
CGGA_RAW_DIR=/path/to/CGGA CGGA_TIERS=P1,P2 Rscript --vanilla scripts/HSP21_cgga_download.R
Rscript --vanilla scripts/HSP22_cgga_harmonize_scores.R      # scores, common-gene (196) variant
Rscript --vanilla scripts/HSP23_cgga_contrasts_survival.R    # E1-E3 (run with CGGA_SCORE_SUFFIX=_common for the sensitivity run)
Rscript --vanilla scripts/HSP24_cgga_proteome_link.R         # E4
Rscript --vanilla scripts/HSP25_cgga_vs_tcga.R               # requires committed CGGA_SAP.md; CGGA_SKIP_SAP_CHECK=1 to bypass (log it in SAP section 9)
python3 scripts/HSP26_render_cgga_figure_S9.py               # supplementary figure; reads saved tables only
```

Outputs: `results/cgga/*.tsv`, `manuscript/tables/cgga_vs_tcga_concordance.tsv` (one row per CGGA estimate x comparator), `manuscript/tables/FigureS9_source_data.tsv`, `manuscript/data/FigureS9_CGGA.pdf`.

---------------------------------------------------------------------------
## [5] Technology stack: edit rows
---------------------------------------------------------------------------
| Survival and meta-analysis | `survival`, `survRM2`, `metafor` (REML + Knapp-Hartung for TCGA; DerSimonian-Laird for the two CGGA cohorts) |
| Project plumbing | `here`, `readr`, `dplyr`, `tidyr`, `data.table`, central `00_config.R`; `pandas`, `numpy`, `matplotlib` for figure scripts |

---------------------------------------------------------------------------
## [6] Repository structure
---------------------------------------------------------------------------
Regenerate the tree (the current one is dated 2026-12-12 19:35 and misses the CGGA files):

    Rscript scripts/HSP20_project_tree.R

New or changed paths to expect in the tree:
- scripts/HSP21_cgga_download.R ... scripts/HSP26_render_cgga_figure_S9.py (HSP25 is currently committed as `HSP25_cgga_vs_tcga.r`; rename it to `.R` with `git mv` so the documented commands work on case-sensitive systems)
- manuscript/submission/CGGA_SAP.md
- manuscript/tables/cgga_vs_tcga_concordance.tsv, FigureS9_source_data.tsv
- results/cgga/ (untracked outputs of HSP22-HSP25), data/raw/cgga/ (raw data; not tracked)

---------------------------------------------------------------------------
## [7] Scripts: add rows (adapt columns to the existing table)
---------------------------------------------------------------------------
| HSP21 | `HSP21_cgga_download.R` | Download of CGGA data with MD5 provenance | `data/raw/cgga/` |
| HSP22 | `HSP22_cgga_harmonize_scores.R` | Gene-symbol harmonization, three rank scores, common-gene variant | `results/cgga/cgga_score_samples.tsv` |
| HSP23 | `HSP23_cgga_contrasts_survival.R` | Control contrast, grade gradient, Cox, DL pooling, family coordination | `results/cgga/cgga_*.tsv` |
| HSP24 | `HSP24_cgga_proteome_link.R` | RNA-protein concordance, HSF1 phosphosites | `results/cgga/cgga_rna_protein_concordance.tsv` |
| HSP25 | `HSP25_cgga_vs_tcga.R` | Concordance table vs TCGA/Toil (E1-E4) | `manuscript/tables/cgga_vs_tcga_concordance.tsv` |
| HSP26 | `HSP26_render_cgga_figure_S9.py` | Supplementary CGGA figure from saved tables | `manuscript/data/FigureS9_CGGA.pdf` |

Note: supplementary figures S9 (`FigureS9_print.pdf`) and S10 (`FigureS10_tme_print.pdf`) already exist; rename the CGGA figure and script to the next free supplementary number (for example `FigureS11_CGGA.pdf`) or fix the numbering by first call-out in the manuscript.

---------------------------------------------------------------------------
## [8] Data provenance and availability: add paragraph
---------------------------------------------------------------------------
CGGA data are obtained from https://www.cgga.org.cn/ (download page version of 30 November 2026; accessed 13 December 2026) and are not redistributed in this repository. The download manifest with URLs and MD5 checksums is written by `HSP21` to `cgga_provenance.tsv`; please cite Zhao et al. 2021 (Genomics Proteomics Bioinformatics 19:1-12) and the dataset-specific papers listed on the CGGA download page (Zhang et al. 2022, Cancer Biol Med, for mRNAseq_693/325; Tang et al. 2025, Cancer Cell, for CCell_4083).

---------------------------------------------------------------------------
## [9] Interpretation limits: add bullets
---------------------------------------------------------------------------
- The CGGA analysis cannot repeat the paired design; the non-glioma control (n = 20) was sequenced separately and is confounded with batch.
- Rank-score magnitudes are not comparable across sources (different universes); only signs and intervals are compared.
- Two cohorts give little power to distinguish a hazard ratio near 1.1 from 1; heterogeneity in family coordination between the two cohorts is unexplained.
- Detection of HSF1 phosphosites does not measure HSF1 activity.

---------------------------------------------------------------------------
## [10] Status and roadmap
---------------------------------------------------------------------------
- Completed: CGGA external consistency check (non-confirmatory), plan and deviation log in `CGGA_SAP.md`.
- In progress: integration into the manuscript and theses; supplementary figure numbering; AI-use disclosure.
- Open items: see `manuscript/submission/OPEN_ITEMS.md`.

---------------------------------------------------------------------------
## [11] Citation: add references
---------------------------------------------------------------------------
- Zhao Z, Zhang KN, Wang Q, et al. Chinese Glioma Genome Atlas (CGGA): a comprehensive resource with functional genomic data from Chinese glioma patients. Genomics Proteomics Bioinformatics. 2021;19(1):1-12. doi:10.1016/j.gpb.2020.10.005
- Zhang K, Liu X, Li G, et al. Clinical management and survival outcomes of patients with different molecular subtypes of diffuse gliomas in China (2011-2017): a multicenter retrospective study from CGGA. Cancer Biol Med. 2022;19(10):1460-1476.
- Tang JH, Fan WH, Ruan YY, et al. Protein-based classification reveals an immune-hot subtype in IDH mutant astrocytoma with worse prognosis. Cancer Cell. 2025.
