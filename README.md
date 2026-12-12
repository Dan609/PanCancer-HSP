<div align="center">

# PanCancer-HSP

**Heat-shock, HSF1-response and ER/UPR transcription in paired human tumors: a reproducible pan-cancer atlas**

Official code and analysis repository for the manuscript *"Chaperone transcriptional coordination and proteostasis responses in paired human tumors"* (in preparation).

![Status](https://img.shields.io/badge/status-manuscript%20in%20preparation-orange)
![R](https://img.shields.io/badge/R-276DC3?logo=r&logoColor=white)
![Python](https://img.shields.io/badge/Python-3776AB?logo=python&logoColor=white)
![Bioconductor](https://img.shields.io/badge/Bioconductor-limma%20%7C%20edgeR-1f7a4d)
![Data: TCGA/GDC](https://img.shields.io/badge/data-TCGA%20%2F%20GDC-0b5394)
![Data: GTEx via Toil](https://img.shields.io/badge/reference-GTEx%20%7C%20UCSC%20Xena%20Toil-6a1b9a)
![LaTeX](https://img.shields.io/badge/manuscript-LaTeX-008080?logo=latex&logoColor=white)
![Reproducible](https://img.shields.io/badge/reproducibility-scripted%20pipeline-2e7d32)

</div>

---

## Table of contents

1. [Mission](#mission)
2. [Research questions](#research-questions)
3. [Headline results](#headline-results)
4. [Study design](#study-design)
5. [Mathematics](#mathematics)
6. [Technology stack](#technology-stack)
7. [Repository structure](#repository-structure)
8. [Scripts](#scripts)
9. [Quick start](#quick-start)
10. [Data provenance and availability](#data-provenance-and-availability)
11. [Interpretation limits](#interpretation-limits)
12. [Status and roadmap](#status-and-roadmap)
13. [Citation, license, contact](#citation-license-contact)

---

## Mission

Heat-shock proteins (HSPs), the HSF1 transcriptional response and the endoplasmic reticulum unfolded protein response (ER/UPR) are routinely used as interchangeable readouts of tumor proteotoxic stress. This project asks whether that assumption survives a rigorous, patient-matched, multi-reference analysis.

The mission of PanCancer-HSP is to provide:

- **A transparent, versioned reference** for HSP/chaperome transcription across cancers, built on patient-matched TCGA tumor-adjacent pairs, with every exclusion rule and statistical family declared in advance.
- **A reference-aware framework** that shows which conclusions depend on the choice of normal tissue (TCGA adjacent tissue versus GTEx donors, including two cortical references for glioblastoma) rather than hiding that dependence.
- **Three separated measures** (family-balanced HSP score, canonical HSF1-response score, ER/UPR score) that are never merged into a single "stress index".
- **A fully scripted pipeline** from GDC file manifests to manuscript figures and tables, so that any number in the paper can be traced to a script, an input checksum and a session record.
- **Honest scope**: bulk RNA-seq contrasts are reported as transcriptional contrasts, not as evidence of HSF1 activity, specific UPR-branch activation, epichaperome assembly, or malignant-cell origin of the signal.

This repository is the official companion of the article and is organized so that a reviewer can re-run, audit and extend each analysis step.

## Research questions

1. How does HSP-gene expression differ between a primary tumor and the adjacent tissue of the same patient across cancer types?
2. Do the HSP score, the HSF1-response score and the ER/UPR score move together, or are they distinct signatures?
3. How robust are these contrasts to the choice of control (TCGA adjacent tissue versus GTEx), tumor purity (CPE) and microenvironment composition?
4. Is transcriptional coordination between chaperone families altered in tumors, beyond changes in mean expression?
5. Are the measures associated with overall survival, restricted mean survival, or bulk microenvironment markers (exploratory)?

## Headline results

Values below are taken from the current manuscript draft and are subject to change until submission. Effects are mean differences on a rank scale or log<sub>2</sub> fold changes as stated; they are not absolute expression changes.

| Result | Value |
|---|---|
| Matched pairs, primary cohorts | 668 pairs in 15 TCGA cohorts (plus 17 pairs in 2 exploratory cohorts) |
| HSP panel | 108 genes (104 chaperome genes in 8 family blocks plus 4 HSF factors) |
| Gene-level tests (limma-voom) | 973 of 1,488 gene-cohort tests pass BH-FDR (612 higher, 361 lower in tumors) |
| ER/UPR score | higher in tumors in 14 of 15 cohorts |
| HSF1-response score | lower in 12 cohorts, higher in 1 (LIHC) |
| Family-balanced HSP score | higher in 3 cohorts, lower in 7 |
| External references | 12 tumor-GTEx comparisons, including GBM against two cortical references |
| Purity sensitivity | 11 of 12 evaluable cohorts keep the direction of the HSP shift at CPE >= 0.8 |
| Coordination network | lower mean cross-family connectivity in tumors (614 pairs, 12 cohorts); HSPA-HSPC and HSPA-HSPD/HSPE coordination increased |
| Survival (exploratory) | pooled adjusted HR per SD of HSP score 1.10 (95% CI 1.01-1.21; 9 cohorts), fragile to cohort exclusion |
| Gene-level topology and PCA (pilot, exploratory) | BRCA, KIRC, LUAD (109, 72, 52 pairs): paired-blocked PERMANOVA R2 of 0.167-0.251 (199 permutations, P at the resolution floor of 0.005); KIRC modularity shift at 10% edge density negative in all three analysis branches (-0.168, -0.168, -0.213). Descriptive only; full run pending |

## Study design

```mermaid
flowchart TD
  A["GDC STAR counts<br/>TCGA (GENCODE v36)"] --> B["File inventory and pairing<br/>A04"]
  P["HSP panel v0.1<br/>108 genes + GMT<br/>B09"] --> C
  B --> C["Paired DE, limma-voom<br/>B10"]
  B --> E["Three rank scores<br/>HSP, HSF1-response, ER/UPR"]
  C --> D["Tables, heatmaps, volcanoes<br/>HSP05, HSP07"]
  E --> F["Sensitivity<br/>Wilcoxon, leave-one-pair-out<br/>B11"]
  X["UCSC Xena Toil<br/>TCGA + GTEx<br/>A07, A08"] --> H["External references and bridge<br/>B12-B14"]
  H --> G["Control and purity sensitivity<br/>HSP06"]
  F --> G
  E --> N["Family coordination network<br/>HSP11"]
  E --> Q["Gene-level topology and PCA<br/>HSP13, HSP14 (pilot)"]
  H --> K["Survival, RMST, TME pilot<br/>HSP08-HSP10 (exploratory)"]
  D --> M["Manuscript assets<br/>HSP12, manuscript/"]
  F --> M
  G --> M
  H --> M
  N --> M
  Q --> M
  K --> M
```

---

## Mathematics

Notation: cohort $c$; patient $i=1,\dots,n$; sample $s$; gene $g$; tumor ($T$) and adjacent tissue ($A$). Equations are written for one cohort unless stated otherwise.

### 1. Pairing and eligibility

A patient enters the primary analysis if exactly one primary tumor (TCGA sample code 01) and exactly one solid tissue normal (code 11) file are eligible. Patients with several eligible files on either side are excluded, so that no aliquot is chosen on the basis of expression. Cohorts with $n\ge 10$ pairs form the primary tier, $5\le n\le 9$ the exploratory tier, and no model is fitted for $n<5$.

### 2. Gene-level paired model (limma-voom)

Raw unstranded counts are filtered with `edgeR::filterByExpr` and normalized by TMM. After `voom`, the $\log_2$-CPM value $y_{gs}$ follows

$$
y_{gs}=\alpha_{g,p(s)}+\beta_g t_s+\varepsilon_{gs},\qquad \mathrm{Var}(\varepsilon_{gs})=\frac{\sigma_g^2}{w_{gs}},
$$

where $p(s)$ is the patient of sample $s$ (patient fixed effects), $t_s=1$ for tumor and $0$ for adjacent tissue, $w_{gs}$ are voom precision weights and $\beta_g$ is the tumor-minus-adjacent $\log_2$ fold change. Robust empirical-Bayes moderation shrinks the gene-wise variance toward a prior:

$$
\tilde s_g^{2}=\frac{d_0 s_0^{2}+d_g s_g^{2}}{d_0+d_g},\qquad
\tilde t_g=\frac{\hat\beta_g}{\tilde s_g\sqrt{v_g}},\qquad \tilde t_g\sim t_{d_0+d_g},
$$

with nominal $95\%$ intervals $\hat\beta_g\pm t_{d_0+d_g,\,0.975}\,\tilde s_g\sqrt{v_g}$. The panel is extracted after fitting the full filtered transcriptome, and untested rows are retained as untested.

### 3. Within-sample rank scores

For each cohort a single filtered protein-coding universe of $m$ genes is fixed and shared by tumor and adjacent samples. In sample $s$, let $r_{gs}\in[1,m]$ be the (average-ties) rank of the normalized expression of gene $g$. The centered fractional rank is

$$
u_{gs}=\frac{r_{gs}-1}{m-1}-\frac12\;\in[-\tfrac12,\tfrac12].
$$

The score of a gene set $A$ with $N_A$ available genes is

$$
S_{A,s}=\frac1{N_A}\sum_{g\in A}u_{gs}.
$$

The **HSP score** gives equal weight to the $F=8$ family means (HSPA, HSPB, HSPC, HSPD/HSPE, HSPH, DNAJ, CCT, co-chaperones; HSF factors excluded), so that the 48-gene DNAJ family cannot dominate by size:

$$
S^{\mathrm{HSP}}_s=\frac1F\sum_{f=1}^{F}S_{f,s},\qquad w_g=\frac{1}{F\,N_f}.
$$

The **HSF1-response score** averages a ten-gene curated set (Reactome HSF1-dependent transcription plus an explicit HSPB1 addition). The **ER/UPR score** averages the expressed and mappable genes of the 113-gene MSigDB Hallmark Unfolded Protein Response set.

*Interpretation.* A score difference of $0.01$ equals one percentile point of mean rank relative to the rest of the sample's universe. Scores are relative and compositional: a lower rank can reflect other transcripts moving up. They are not fold changes, and score levels are never pooled across tissues because $m$ is cohort-specific.

### 4. Paired inference on scores

For patient $i$, $d_i=S_{i,T}-S_{i,A}$. With $\bar d=n^{-1}\sum d_i$ and sample standard deviation $s_d$,

$$
t=\frac{\bar d}{s_d/\sqrt n}\sim t_{n-1},\qquad
\mathrm{CI}_{0.95}=\bar d\pm t_{n-1,0.975}\frac{s_d}{\sqrt n}.
$$

The 45 primary score-by-cohort tests ($3$ scores $\times$ $15$ cohorts) form one Benjamini-Hochberg family: with ordered p-values $p_{(1)}\le\dots\le p_{(M)}$, all hypotheses up to the largest $k$ with $p_{(k)}\le kq/M$ are rejected at level $q=0.05$. Robustness is assessed with the Wilcoxon signed-rank test (separate BH family) and with leave-one-pair-out means

$$
\bar d_{(-i)}=\frac{n\bar d-d_i}{n-1},
$$

recording whether the sign of $\bar d$ is preserved for every $i$.

### 5. External references (Toil, GTEx) and the bridge

Tumors, adjacent tissue and GTEx donors are analyzed in one harmonized quantification (UCSC Xena Toil RSEM, $\log_2(\mathrm{TPM}+0.001)$) on a fixed coding universe per tumor type. Group comparisons use Welch's test:

$$
t=\frac{\bar x_1-\bar x_2}{\sqrt{s_1^2/n_1+s_2^2/n_2}},\qquad
\nu=\frac{\left(\frac{s_1^2}{n_1}+\frac{s_2^2}{n_2}\right)^2}{\frac{(s_1^2/n_1)^2}{n_1-1}+\frac{(s_2^2/n_2)^2}{n_2-1}}.
$$

For barcode-linked pairs the three contrasts satisfy, on means over the same tumors,

$$
\underbrace{\bar S_T-\bar S_A}_{\text{paired}}=\underbrace{(\bar S_T-\bar S_G)}_{\text{tumor vs GTEx}}-\underbrace{(\bar S_A-\bar S_G)}_{\text{adjacent vs GTEx}},
$$

which gives a descriptive decomposition of reference dependence. It does not correct ischemia, field effects or cell composition. Where sex-standardized effects are reported, sex-specific differences are weighted by the pooled sex distribution $w_k=n_k/\sum_j n_j$:

$$
\hat\Delta_{\mathrm{std}}=\sum_k w_k(\bar x_{1k}-\bar x_{2k}),\qquad
\widehat{\mathrm{Var}}=\sum_k w_k^2\left(\frac{s_{1k}^2}{n_{1k}}+\frac{s_{2k}^2}{n_{2k}}\right),
$$

with Welch-Satterthwaite intervals. BH is applied separately to genes and scores, and separately to the pilot (12 tests) and extension (66 tests) families. Shared TCGA tumors and GTEx donors make several contrasts statistically dependent.

### 6. Purity sensitivity

With the consensus purity estimate $\mathrm{CPE}_i$ of the tumor specimen, the high-purity paired shift is

$$
\bar d^{(0.8)}=\frac{1}{|\mathcal H|}\sum_{i\in\mathcal H}d_i,\qquad \mathcal H=\lbrace i:\mathrm{CPE}_i\ge 0.8\rbrace,
$$

evaluated only if $|\mathcal H|\ge5$, with each patient keeping their own adjacent control. In tumor-only analyses, Spearman's $\rho(\mathrm{CPE},S_T)$ is computed when at least ten values are available. This preserves the paired comparator but neither deconvolves the signal nor shows gene-level insensitivity to purity.

### 7. Family-level coordination network

For each condition $a\in\{T,A\}$ and each pair of families $f<g$ (28 edges for 8 families), the Spearman correlation across patients is computed on family scores, $\rho^{(a)}_{fg}$, and transformed by $z=\tanh^{-1}\rho$. The edge shift and the mean signed cross-family connectivity shift are

$$
\Delta z_{fg}=z^{(T)}_{fg}-z^{(A)}_{fg},\qquad
\Delta C=\binom{F}{2}^{-1}\sum_{f<g}\Delta z_{fg}.
$$

Uncertainty is estimated by a patient-paired bootstrap that resamples patients with both specimens jointly, so that pairing is preserved. Cohort results are combined with equal cohort weights, and sensitivity analyses include omission of single cohorts and residualization on CPE rank. This network describes coordination of transcript abundance across patients. It is not a physical interaction network and does not measure epichaperome assembly.

### 8. Survival and meta-analysis

For cohort $k$, the Cox model uses the cohort-standardized continuous HSP score $z$:

$$
h(t\mid z,\mathbf x)=h_0(t)\exp(\beta z+\boldsymbol\gamma^\top\mathbf x),
$$

with follow-up administratively censored at 10 years, at least 20 events, and covariates (age, sex, AJCC stage where available) subject to roughly ten events per fitted parameter. Proportional hazards is checked with scaled Schoenfeld residuals. Cohort log hazard ratios $\hat\theta_k$ are pooled by random effects with REML estimation of $\tau^2$:

$$
\hat\theta_k=\mu+u_k+e_k,\quad u_k\sim\mathcal N(0,\tau^2),\quad e_k\sim\mathcal N(0,v_k),\qquad
\hat\mu=\frac{\sum_k w_k\hat\theta_k}{\sum_k w_k},\quad w_k=\frac1{v_k+\hat\tau^2},
$$

with Knapp-Hartung inference:

$$
\mathrm{SE}_{\mathrm{KH}}(\hat\mu)=\sqrt{\frac{1}{K-1}\sum_k w_k\,\frac{(\hat\theta_k-\hat\mu)^2}{\sum_j w_j}},\qquad \hat\mu\pm t_{K-1,0.975}\,\mathrm{SE}_{\mathrm{KH}}.
$$

Five-year restricted mean survival time is

$$
\mathrm{RMST}(\tau)=\int_0^{\tau}\hat S(t)\,dt,\qquad \Delta_{\mathrm{RMST}}=\mathrm{RMST}_{\text{high}}(\tau)-\mathrm{RMST}_{\text{low}}(\tau),\quad \tau=5\text{ years},
$$

where "high" is strictly above the cohort median. Cox models are also fitted separately before and after 2 years of follow-up; separate period tests are not a formal test of a time interaction. Microenvironment correlations are pooled through Fisher's $z$ with variance approximately $1/(n-3-d)$ for $d$ covariates.

### 9. Multiplicity families

Every reported FDR statement names its BH family. The primary gene-level family is all tested panel gene-cohort combinations of primary cohorts. The primary score family is the 45 score-cohort tests. External pilot (12) and extension (66) score families, bridge tests, purity tests, survival, RMST and microenvironment models are corrected separately. Exploratory cohorts do not enter primary families.

### 10. Gene-level coexpression topology and ordination (HSP13, HSP14; pilot)

**Coexpression graphs.** For the panel genes, Spearman correlations across patients on the centered ranks $u_{gs}$ give a matrix $R^{(a)}$ for each condition $a\in\{T,A\}$. To remove dependence on the overall level of correlation, an unweighted graph keeps the strongest fraction $q$ of positive edges (default $q=0.10$) in each condition, so that edge density is matched. Graph metrics include modularity of Louvain communities,

$$
Q=\frac{1}{2M}\sum_{i,j}\left(A_{ij}-\frac{k_ik_j}{2M}\right)\delta(c_i,c_j),
$$

with $M$ edges and degrees $k_i$, together with transitivity, mean clustering, largest-component fraction, mean path length, family assortativity and degree centralization. The effect is $\Delta_\theta=\theta^{(T)}-\theta^{(A)}$ for each metric $\theta$.

**Inference.** Intervals come from a patient-paired bootstrap (patients resampled with both specimens). A second, weaker null swaps tumor and adjacent labels within each pair with probability $1/2$; its $p$-value

$$
p=\frac{1+\left|\lbrace b:\ |\Delta^{*}_{b}|\ge|\Delta_{\mathrm{obs}}|\rbrace\right|}{B+1}
$$

tests exchangeability of the two tissues, which is a stronger hypothesis than equality of correlation matrices, and its smallest attainable value is $1/(B+1)$. The bootstrap interval is therefore the primary inference.

**Ordination.** The standardized panel matrix (samples $\times$ genes) is analyzed by PCA. Condition separation uses a PERMANOVA on Euclidean distances with condition labels permuted within patient blocks; with $a=2$ groups and $N$ samples,

$$
R^2=\frac{SS_{\mathrm{cond}}}{SS_{\mathrm{total}}},\qquad
F=\frac{SS_{\mathrm{cond}}/(a-1)}{SS_{\mathrm{res}}/(N-a)}.
$$

PCA of the paired differences $D_{ig}=u_{g,T,i}-u_{g,A,i}$ (centered) describes heterogeneity of the tumor-minus-adjacent shift between patients. A descriptive CPE sensitivity reports the fractional reduction of total variance of $D$ after residualizing on the CPE rank, $1-\operatorname{Var}(D^{\perp})/\operatorname{Var}(D)$. This is not a CPE-adjusted PERMANOVA. None of these quantities tests the family-level network of Section 7, and none shows physical rewiring of an interaction network.

---

## Technology stack

| Layer | Tools |
|---|---|
| Language | R (primary analysis), Python (data preparation and manuscript assets) |
| Differential expression | `limma`, `edgeR` (`filterByExpr`, TMM), `voom` |
| Data access | `TCGAbiolinks`, `SummarizedExperiment`, GDC STAR-counts, UCSC Xena Toil |
| Scores and signatures | base R ranks, `GSVA` (ssGSEA, exploratory), MSigDB Hallmark, Reactome |
| Survival and meta-analysis | `survival`, `survRM2`, `metafor` (REML, Knapp-Hartung) |
| Networks, ordination, graphics | `igraph`, `vegan`, `permute`, `ggplot2`, `ComplexHeatmap` |
| Project plumbing | `here`, `readr`, `dplyr`, `tidyr`, central `00_config.R` |
| Manuscript | LaTeX, BibTeX (`manuscript/references/references.bib`), Mermaid diagrams |
| Version control | Git and GitHub; `sessionInfo()` written to `results/logs/` |

## Repository structure

```
PanCancer-HSP/
├── 00_config.R                 # central paths and parameters (no hardcoded paths in scripts)
├── setup_project.R             # creates the directory tree
├── PanCancer-HSP.Rproj
├── data/
│   ├── panels/                 # HSP panel TSV/GMT, TME signatures (tracked in Git)
│   ├── external/               # stored Toil/GTEx inputs (not tracked)
│   ├── gdc/, raw/, processed/, clinical/, recount3/   # local data (not tracked)
├── docs/
│   ├── reproduce_hsp_pipeline.md
│   ├── gtex_external_arm.md
│   ├── gtex_extension.md
│   ├── methods/                # hsp05_10.md, hsp11_chaperome_network.md
│   ├── literature/
│   └── notes/
├── manuscript/
│   ├── PanCancer_HSP_manuscript.tex / .pdf
│   ├── drafts/, figures/, tables/, supplement/, references/, submission/
├── reports/
├── results/                    # generated outputs (not tracked)
│   ├── tables/, figures/, logs/, objects/, qc/
│   ├── hsp_followup/           # HSP05-HSP10 outputs
│   ├── hsp_network/            # HSP11 outputs
│   ├── HSP13/                  # gene-level coexpression pilot outputs
│   └── HSP14/                  # PCA and PERMANOVA pilot outputs
└── scripts/
    ├── A04, A07, A08           # GDC and Toil preparation
    ├── B09-B17                 # panel, paired DE, scores, Toil/GTEx, figures
    ├── HSP05-HSP14             # follow-up analyses and manuscript assets
    ├── archive/
    └── utils/                  # shared functions
```

## Scripts

| Script | Purpose | Status |
|---|---|---|
| `A04_HSP_TCGA_manifest.py` | GDC file inventory and pairing | done |
| `A07_HSP_Toil_extract.py`, `A08_HSP_Toil_split.py` | Extraction and splitting of Toil expression | done |
| `B09_build_HSP_panel.R` | Versioned HSP panel (108 genes, GMT) | done |
| `B10_HSP_paired_TCGA.R` | Paired limma-voom and rank scores | done |
| `B11_HSP_score_sensitivity.R` | Wilcoxon and leave-one-pair-out | done |
| `B12`-`B14` | Toil/GTEx pilot, sex sensitivity, extension | done |
| `B15`-`B17` | Plot helpers, paired TCGA and Toil/GTEx figures | done |
| `HSP05_heatmap_hsp_score.R` | Heatmaps of scores and families | done |
| `HSP06_control_sensitivity.R` | Toil references, bridge, CPE paired analysis | done |
| `HSP07_volcano_tables.R` | Volcano atlas, breadth classes, threshold grid | done |
| `HSP08_survival.R` | OS, Cox, Kaplan-Meier, REML meta-analysis | done, exploratory |
| `HSP09_rmst_timevarying.R` | RMST, Schoenfeld tests, period-split Cox | done, exploratory |
| `HSP10_hsp_tme_rho_axis.R` | ssGSEA, CPE adjustment, Rho/PP2A marker pilot | done, 3-cohort pilot |
| `HSP11_chaperome_network.R` | Paired family-level coordination network | done, 614 pairs |
| `HSP12_manuscript_assets.py` | Manuscript figure/table assembly | done |
| `HSP13`, `HSP14` (gene-level coexpression topology, PCA) | Exploratory supplement; [reproduction](docs/reproduce_hsp_pipeline.md#разведочные-hsp13hsp14), [full-run plan](docs/methods/hsp13_14_full_protocol.md) | Pilot completed (BRCA, KIRC, LUAD); full run completed (12 cohorts, 614 pairs; 999 resamples per applicable branch) |

## Quick start

```bash
git clone https://github.com/Dan609/PanCancer-HSP.git
cd PanCancer-HSP
Rscript setup_project.R      # creates missing directories
```

Edit `00_config.R` only if your data live elsewhere (all scripts read paths from `cfg`). Then follow [`docs/reproduce_hsp_pipeline.md`](docs/reproduce_hsp_pipeline.md) for the main pipeline and the HSP13/HSP14 pilot commands, [`docs/methods/hsp05_10.md`](docs/methods/hsp05_10.md) for HSP05-HSP10, and [`docs/methods/hsp11_chaperome_network.md`](docs/methods/hsp11_chaperome_network.md) for HSP11. Large inputs and generated results are excluded from Git, so a plain clone does not contain them.

## Data provenance and availability

| Source | Use | Note |
|---|---|---|
| GDC / TCGA STAR-counts | Primary paired analysis | Open-access files; GENCODE v36; MD5 checked against GDC |
| UCSC Xena Toil RSEM (2016-09-03, GENCODE v23) | TCGA/GTEx comparisons | No GDC values are mixed with Toil values |
| TCGA-CDR | Overall survival | Clinical endpoint resource |
| TCGAbiolinks CPE | Tumor purity | Matched by the first 15 barcode characters |
| MSigDB Hallmark, Reactome | Gene sets | Snapshots and membership recorded in the manuscript appendix |

Raw STAR counts are not tracked in this repository. Some derived tables in the private repository currently contain TCGA sample barcodes. The public release will be a separate archive of verified code and aggregated tables without patient-level identifiers and without the history of this private repository.

## Interpretation limits

- Adjacent tissue is not healthy tissue, and GTEx donors are not patient- or location-matched controls.
- The three scores are transcriptional proxies. They do not establish HSF1 occupancy or transactivation, activation of a specific UPR branch, epichaperome assembly, or a malignant-cell origin of the signal.
- Rank scores are relative; "lower" can mean that other transcripts rose.
- Survival, purity and microenvironment analyses are exploratory; non-discovery is not equivalence.
- Several external contrasts share TCGA tumors or GTEx donors and are not independent replications.
- Gene-level topology and ordination results (HSP13, HSP14) are descriptive pilots in three cohorts. Label-swap p-values test exchangeability of tumor and adjacent profiles and do not isolate differences in correlation structure. Differences in rank correlations are not evidence of physical rewiring of an interaction network.

## Status and roadmap

Last updated 2026-12-12.

- [x] Panel v0.1 and paired TCGA analysis (15 primary and 2 exploratory cohorts)
- [x] Toil/GTEx pilot and extension (12 references, including GBM Cortex and BA9)
- [x] Purity, survival, RMST, microenvironment pilot and family-level network
- [x] Three-cohort exploratory topology and PCA pilot (`HSP13`, `HSP14`) with CPE sensitivity
- [x] Full 12-cohort exploratory run and supplementary reporting ([HSP13/HSP14 methods](docs/methods/hsp13_14_full_protocol.md); outputs in `results/HSP13_full/` and `results/HSP14_full/`)
- [ ] Verification of manuscript references and GTEx release used by the Toil snapshot
- [ ] Independent glioma validation cohorts (CGGA, Rembrandt/GLASS), cell-type-resolved validation
- [ ] Remove or pseudonymize TCGA barcodes in tables intended for public release
- [ ] Public release (tag and archived DOI) and final data-availability statement

## Citation, license, contact

Citation details will be added on acceptance. A license has not yet been selected and will be added before the public release.

Maintainer: Dan Bobkov ([@Dan609](https://github.com/Dan609)).
