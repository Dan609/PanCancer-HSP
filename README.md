<div align="center">

# PanCancer-HSP

**Heat-shock, HSF1-response and ER/UPR transcription in paired human tumors: a reproducible pan-cancer atlas**

Official code and analysis repository for the manuscript *"Differential regulation of molecular chaperones and proteostasis pathways in human cancers: A pan-cancer transcriptomic analysis"* (submitted to *Cell Stress and Chaperones*, December 2026).

![Status](https://img.shields.io/badge/status-manuscript%20submitted-blue)
![R](https://img.shields.io/badge/R-276DC3?logo=r&logoColor=white)
![Python](https://img.shields.io/badge/Python-3776AB?logo=python&logoColor=white)
![Bioconductor](https://img.shields.io/badge/Bioconductor-limma%20%7C%20edgeR-1f7a4d)
![Data: TCGA/GDC](https://img.shields.io/badge/data-TCGA%20%2F%20GDC-0b5394)
![Data: GTEx via Toil](https://img.shields.io/badge/reference-GTEx%20%7C%20UCSC%20Xena%20Toil-6a1b9a)
![LaTeX](https://img.shields.io/badge/manuscript-LaTeX-008080?logo=latex&logoColor=white)
![Reproducible](https://img.shields.io/badge/reproducibility-scripted%20pipeline-2e7d32)
![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25163976-blue)

</div>

---

## Table of contents

1. [Mission](#mission)
2. [Biological background](#biological-background)
3. [Research questions](#research-questions)
4. [Headline results](#headline-results)
5. [Study design](#study-design)
6. [Mathematics](#mathematics)
7. [External consistency check in glioma (CGGA)](#external-consistency-check-in-glioma-cgga)
8. [Technology stack](#technology-stack)
9. [Repository structure](#repository-structure)
10. [Scripts](#scripts)
11. [Quick start](#quick-start)
12. [Data provenance and availability](#data-provenance-and-availability)
13. [Interpretation limits](#interpretation-limits)
14. [Status and roadmap](#status-and-roadmap)
15. [Citation, license, contact](#citation-license-and-references)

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

## Biological background

Heat-shock proteins (HSPs) are ATP-dependent molecular chaperones that assist the folding, translocation, stabilization, and degradation of client proteins under both homeostatic and stress conditions. In vertebrates, the cytosolic and organellar chaperome is organized into eight major families: **HSPA** (Hsp70 ATPases), **HSPB** (small HSPs and α-crystallins), **HSPC** (Hsp90 paralogs), **HSPD/HSPE** (mitochondrial Hsp60/Hsp10 complex), **HSPH** (Hsp110 nucleotide-exchange factors), **DNAJ** (Hsp40 J-domain co-chaperones), **CCT** (cytosolic TRiC/CCT chaperonin), and a structurally diverse **co-chaperone** class. These families act in coordinated cycles rather than independently, so  patterns across families carry information beyond mean expression levels.

The **HSF1-response score** in this project is derived from the Reactome "HSF1-dependent transcription" gene set augmented by HSPB1, capturing the canonical output of HSF1 trimer binding to heat shock elements (HSEs) in target gene promoters. Under acute proteotoxic stress, HSF1 undergoes multi-step activation (hyper-phosphorylation, trimerization, nuclear translocation) and drives rapid induction of HSPA, HSPC and HSPB genes. In tumors, however, HSF1 is constitutively activated through oncogene-driven proteotoxic burden, PI3K/AKT/mTORC1 signaling, and direct phosphorylation by CDK9 and PLK1 — decoupling it from classical heat stress and from ER-luminal unfolded protein load.

The **ER/UPR score** is a parallel proteostasis axis driven by three transmembrane sensors — IRE1α, PERK, and ATF6 — that survey luminal protein-folding load and activate partly non-overlapping transcriptional programs (XBP1-splicing branch, eIF2α/ATF4 branch, and ATF6 cleavage branch, respectively). It shares no sensor or proximal effector with the cytosolic HSF1 axis. The score here is based on the MSigDB Hallmark Unfolded Protein Response gene set (113 genes), integrating all three branches.

The empirical decoupling of these three axes in tumors (documented across cohorts in Section [Headline results](#headline-results)) motivates measuring them separately rather than merging them into a single "proteostatic stress index". The **epichaperome** — a tumor-specific higher-order assembly of Hsp90, Hsp70, and co-chaperones that forms a biochemically distinct, hyperstable network — is a property of assembled protein complexes; it cannot be inferred from bulk transcript abundance alone, and this repository makes no claims about its presence or absence.

A further biological complication concerns the control tissue. TCGA adjacent tissue is not healthy parenchyma: it is typically resected within the same surgical specimen, may contain field-cancerization clonal alterations, and always accumulates ischemia-induced gene expression changes from warm ischemia time. GTEx donors are healthy volunteers processed under independent protocols with pre-analytical conditions systematically different from TCGA. These differences motivate reference-aware analysis and explicit reporting of which conclusions hold under each control.

## Research questions

1. How does HSP-gene expression differ between a primary tumor and the adjacent tissue of the same patient across cancer types?
2. Do the HSP score, the HSF1-response score and the ER/UPR score move together, or are they distinct signatures?
3. How robust are these contrasts to the choice of control (TCGA adjacent tissue versus GTEx), tumor purity (CPE) and microenvironment composition?
4. Is transcriptional  between chaperone families altered in tumors, beyond changes in mean expression?
5. Are the measures associated with overall survival, restricted mean survival, or bulk microenvironment markers (exploratory)?

## Headline results

Values below are taken from the current manuscript draft and are subject to change until submission. The CGGA row is a non-confirmatory consistency check, not a replication. Effects are mean differences on a rank scale or log<sub>2</sub> fold changes as stated; they are not absolute expression changes.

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
| External consistency (CGGA; non-confirmatory) | Two glioma RNA-seq cohorts, n = 651 primary tumors (422 and 229), analyzed separately under a plan fixed before analysis (`manuscript/submission/CGGA_SAP.md`, initial commit b95fea9). Contrast direction vs Toil: 11 of 12 estimates sign-concordant (non-glioma control confounded with batch). Adjusted HR per SD of the HSP score: 1.042 and 0.885 (pooled 0.969; all 95% CIs include 1); IDH-wildtype grade IV: 1.04-1.05 (pooled 1.047, 0.892-1.230). Family coordination differs between the two cohorts more than between CGGA and TCGA (IDH-wildtype grade IV: mean Fisher z 0.107 and 0.335). RNA vs protein score in 35 tumors: Spearman -0.013. Neither confirms nor contradicts the TCGA results. |

## Study design

```mermaid
flowchart TD
  A["GDC STAR counts<br/>TCGA · GENCODE v36"] --> A04["File inventory and pairing<br/>A04"]
  PAN["HSP panel v0.1<br/>108 genes + GMT · B09"] --> B10
  A04 --> B10["Paired DE · limma-voom · TMM<br/>B10"]
  B10 --> DE["Gene DE · heatmaps · volcano<br/>HSP05, HSP07"]
  B10 --> SC["Three rank scores<br/>HSP · HSF1-response · ER/UPR"]

  SC --> B11["Score sensitivity<br/>Wilcoxon · leave-one-pair-out · B11"]
  SC --> NW["Family coordination network<br/>HSP11"]
  SC --> TP["Gene-level topology and PCA<br/>HSP13, HSP14 (pilot)"]
  SC --> SV["Survival · RMST · TME pilot<br/>HSP08–HSP10 (exploratory)"]

  X["UCSC Xena Toil<br/>TCGA + GTEx · A07, A08"] --> GT["External references and bridge<br/>B12–B14"]
  GT --> PU["Control and purity sensitivity<br/>HSP06"]
  B11 --> PU

  CGD["CGGA glioma cohorts<br/>mRNAseq_693 · mRNAseq_325<br/>CCell_4083"] --> HSP21["CGGA download and QC<br/>HSP21"]
  SAP["CGGA SAP · pre-registered<br/>b95fea9 · 2026-12-13"] --> HSP22
  HSP21 --> HSP22["Harmonize scores · common gene set (196)<br/>HSP22"]
  SC --> HSP22
  HSP22 --> HSP23["Contrasts · Cox · coordination · E1–E3<br/>HSP23"]
  HSP22 --> HSP24["RNA–protein–phospho link · E4<br/>HSP24"]
  SV --> HSP25
  NW --> HSP25
  HSP23 --> HSP25["Concordance with TCGA/Toil<br/>HSP25"]
  HSP24 --> HSP25
  HSP25 --> HSP26["Figure S9 · 8 panels<br/>HSP26"]

  DE --> M["Manuscript assets<br/>HSP12 · HSP15–HSP19<br/>manuscript/"]
  B11 --> M
  PU --> M
  GT --> M
  NW --> M
  TP --> M
  SV --> M
  HSP26 --> M
```

**How raw counts become manuscript results.** The pipeline has three parallel tracks that converge at the manuscript.

The **primary track** starts with raw STAR read counts downloaded from the GDC for every TCGA project that has at least five matched tumor/adjacent-normal pairs. Script A04 builds the file manifest and enforces strict one-tumor-one-normal pairing so that no sample selection is based on expression. Script B09 assembles the versioned HSP panel (108 genes across eight chaperone families plus HSF1 factors, stored as a GMT file and a provenance table). Script B10 feeds the paired count matrices and the panel into a limma-voom pipeline: TMM normalization, `filterByExpr` low-expression filtering, patient fixed effects, and robust empirical-Bayes moderation. It produces two things simultaneously — gene-level log₂ fold changes (which go to the volcano atlas and heatmaps in HSP05 and HSP07) and three within-sample rank scores (HSP family-balanced, HSF1-response, ER/UPR) for every sample. Those rank scores then fan out to four downstream steps: paired sensitivity tests (Wilcoxon and leave-one-pair-out, B11), family-level coordination network analysis (HSP11), exploratory gene-level topology and PCA (HSP13, HSP14), and exploratory survival/RMST/microenvironment models (HSP08–HSP10).

The **reference track** runs in parallel from a separate data source: the UCSC Xena Toil harmonized compendium, which covers the same TCGA tumors alongside healthy GTEx donors in a single consistent quantification. Scripts A07 and A08 extract and split this compendium by tumor type. Scripts B12–B14 compute tumor-vs-GTEx contrasts, bridge decompositions, and sex-stratified sensitivities. The Toil-based reference results and the paired sensitivity output from B11 together feed HSP06, which compares the direction and magnitude of score shifts across all available control choices and high-purity subsets.

The **CGGA consistency-check track** is disciplined by a pre-registered analysis plan (SAP, committed to git at hash b95fea9 on 2026-12-13, before any CGGA estimate was computed). Script HSP21 downloads and quality-checks two Chinese Glioma Genome Atlas RNA-seq cohorts (mRNAseq_693 and mRNAseq_325) plus the CCell_4083 multi-omic dataset. Script HSP22 maps the CGGA gene universe to the same 108-gene panel used for TCGA, computes the same three rank scores, and also computes a sensitivity variant restricted to the 196 genes that pass expression filters in both CGGA cohorts. Scripts HSP23 and HSP24 evaluate four pre-specified endpoints: direction of tumor-vs-control shifts (E1), adjusted Cox survival (E2), family coordination (E3), and RNA–protein–phospho concordance in the 35-sample proteomics subset (E4). Script HSP25 then reads the TCGA survival and coordination reference tables produced by HSP08–HSP10 and HSP11, and produces a 71-row concordance table that places each CGGA estimate alongside its TCGA counterpart. Script HSP26 renders this concordance as an eight-panel supplementary figure (Figure S9).

All three tracks deliver their outputs to a final assembly step. HSP12 collects provenance metadata and selected transcripts; HSP15–HSP19 render the compact manuscript figures from saved tables; the `manuscript/` directory holds the final PDFs, source-data TSVs, and the LaTeX source.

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

*Rationale for paired design.* Patient fixed effects absorb the full set of within-patient confounders that are shared by both specimens: germline regulatory variants, constitutional methylation, environmental exposures, age at surgery, and pre-analytical factors (warm ischemia time, cryopreservation batch) that are pair-specific. This eliminates the dominant source of between-sample variation in TCGA and is the principal advantage of this design over unpaired tumor-vs-control comparisons. Robust empirical Bayes moderation is used because paired blocking leaves few residual degrees of freedom per gene in small cohorts; it borrows information across genes to stabilize variance estimates without requiring distributional homogeneity of effect sizes.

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

*Rationale for rank transformation.* Centered fractional ranks are invariant to the choice of count normalization method and to outlier expression values, do not require distributional assumptions within a sample, and yield a score whose unit (percentile relative to the full protein-coding universe) is interpretable across cohorts without scale calibration. The fixed protein-coding universe shared by tumor and adjacent samples within each cohort ensures that the rank of a gene reflects its position among a consistent reference set rather than a fluctuating gene-filter.

*Rationale for family-balanced HSP weighting.* An unweighted mean of panel-gene ranks would give the DNAJ family (48 genes, ~44 % of the 108-gene panel) more than four times the weight of the 8-gene HSPH family. Equal family weights give each evolutionary chaperone class the same contribution regardless of genomic family size, so the aggregate reflects the coordinated chaperome rather than its most gene-rich member.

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

*Rationale for bridge decomposition.* The additive decomposition separates the question "do tumors differ from GTEx?" into two interpretable components: how much of the contrast is driven by the tumor being elevated above the GTEx baseline, and how much by the adjacent tissue being depressed below it. The latter is a marker of field effects, ischemia, and immune composition in the adjacent specimen, and can attenuate or even reverse a paired tumor-vs-adjacent comparison. Reporting both terms makes the reference dependence of conclusions explicit. The decomposition is purely descriptive (it does not adjust for the confounders) but quantifies the direction and approximate magnitude of reference-choice sensitivity.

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
\Delta C=\frac{2}{F(F-1)}\sum_{f<g}\Delta z_{fg}.
$$

Uncertainty is estimated by a patient-paired bootstrap that resamples patients with both specimens jointly, so that pairing is preserved. Cohort results are combined with equal cohort weights, and sensitivity analyses include omission of single cohorts and residualization on CPE rank. This network describes coordination of transcript abundance across patients. It is not a physical interaction network and does not measure epichaperome assembly.

*Rationale for family-level (not gene-level) coordination.* Gene-level pairwise correlation matrices are high-dimensional (108 × 107/2 = 5,778 edges) and require regularization that itself introduces assumptions. Family-level scores collapse within-family correlations into a single coordinate, reducing the edge count to 28 and making the tumor-minus-adjacent shift in each edge directly interpretable in terms of biological relationships between chaperone families. The Fisher *z* transformation stabilizes the variance of Spearman correlations for bootstrap aggregation across cohorts.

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

*Rationale for separated families.* Lumping gene-level and score-level tests into one family would inflate the effective number of tests and reduce power for each sub-question disproportionately to the actual inferential dependency. Because score tests are functions of the same underlying gene ranks they are not independent of gene-level tests, but their operating characteristics differ (score tests aggregate, gene tests are individual), so they form a natural separate family. The CGGA consistency check (Section [External consistency check in glioma (CGGA)](#external-consistency-check-in-glioma-cgga)) is not a confirmatory replication and is therefore not included in any TCGA BH family.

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

PCA of the paired differences $D_{ig}=u_{g,T,i}-u_{g,A,i}$ (centered) describes heterogeneity of the tumor-minus-adjacent shift between patients. A descriptive CPE sensitivity reports the fractional reduction of total variance of $D$ after residualizing on the CPE rank, $1-\mathrm{Var}(D^{\perp})/\mathrm{Var}(D)$. This is not a CPE-adjusted PERMANOVA. None of these quantities tests the family-level network of Section 7, and none shows physical rewiring of an interaction network.

---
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
\bar z=\frac{2}{F(F-1)}\sum_{f \lt g}\tanh^{-1}\rho_{fg},\qquad F=8,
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

Outputs: `results/cgga/*.tsv`, `manuscript/tables/cgga_provenance.tsv`, `manuscript/tables/cgga_vs_tcga_concordance.tsv` (one row per CGGA estimate × comparator), `manuscript/tables/FigureS9_source_data.tsv`, `manuscript/data/FigureS9_CGGA.pdf`, `manuscript/tables/FigureS11_CGGA_source_data.tsv`, `manuscript/data/FigureS11_CGGA.pdf`.



## Technology stack

| Layer | Tools |
|---|---|
| Language | R (primary analysis), Python (data preparation and manuscript assets) |
| Differential expression | `limma`, `edgeR` (`filterByExpr`, TMM), `voom` |
| Data access | `TCGAbiolinks`, `SummarizedExperiment`, GDC STAR-counts, UCSC Xena Toil |
| Scores and signatures | base R ranks, `GSVA` (ssGSEA, exploratory), MSigDB Hallmark, Reactome |
| Survival and meta-analysis | `survival`, `survRM2`, `metafor` (REML + Knapp-Hartung for TCGA; DerSimonian-Laird for the two CGGA cohorts) |
| Networks, ordination, graphics | `igraph`, `vegan`, `permute`, `ggplot2`, `ComplexHeatmap` |
| Project plumbing | `here`, `readr`, `dplyr`, `tidyr`, `data.table`, central `00_config.R`; `pandas`, `numpy`, `matplotlib` for figure scripts |
| Manuscript | LaTeX, BibTeX (`manuscript/references/references.bib`), Mermaid diagrams |
| Version control | Git and GitHub; `sessionInfo()` written to `results/logs/` |

## Repository structure

```
# File tree of PanCancer-HSP
# Generated: 2026-12-14 13:01

PanCancer-HSP/
├── data/
│   ├── clinical/  [collapsed: 2 files, 0 subdirs, 2.3 MB]
│   ├── external/  [collapsed: 21 files, 3 subdirs, 300.6 MB]
│   ├── gdc/  [collapsed: 2 files, 0 subdirs, 4.1 MB]
│   ├── panels/
│   │   ├── .gitkeep  (0.0 B)
│   │   ├── HSP_GTEx_extension_cohorts.tsv  (650.0 B)
│   │   ├── panel_HSP_coverage.tsv  (5.5 KB)
│   │   ├── panel_HSP_critical.tsv  (361.0 B)
│   │   ├── panel_HSP_legacy_lists.tsv  (2.2 KB)
│   │   ├── panel_HSP_provenance.tsv  (1.9 KB)
│   │   ├── panel_HSP_symbols.txt  (1.0 KB)
│   │   ├── panel_HSP.gmt  (3.2 KB)
│   │   ├── panel_HSP.tsv  (24.6 KB)
│   │   ├── README.md  (599.0 B)
│   │   └── tme_signatures_exploratory.gmt  (990.0 B)
│   ├── processed/  [collapsed: 1 files, 0 subdirs, 0.0 B]
│   ├── raw/  [collapsed: 1 files, 0 subdirs, 0.0 B]
│   └── recount3/  [collapsed: 1 files, 0 subdirs, 0.0 B]
├── docs/
│   ├── literature/
│   │   └── .gitkeep  (0.0 B)
│   ├── methods/
│   │   ├── .gitkeep  (0.0 B)
│   │   ├── hsp05_10.md  (8.9 KB)
│   │   ├── hsp11_chaperome_network.md  (3.0 KB)
│   │   └── hsp13_14_full_protocol.md  (5.2 KB)
│   ├── notes/
│   │   ├── .gitkeep  (0.0 B)
│   │   ├── lab_notebook.md  (161.0 B)
│   │   └── tmp.txt  (1.4 KB)
│   ├── gtex_extension.md  (4.5 KB)
│   ├── gtex_external_arm.md  (2.9 KB)
│   ├── letter.md  (8.2 KB)
│   ├── project_tree.md  (40.2 KB)
│   ├── project_tree.txt  (40.2 KB)
│   └── reproduce_hsp_pipeline.md  (8.9 KB)
├── manuscript/
│   ├── data/
│   │   ├── Fig01_TCGA_pair_inventory.pdf  (24.2 KB)
│   │   ├── Fig02_TCGA_score_forest.pdf  (27.8 KB)
│   │   ├── Fig03_TCGA_gene_heatmap.pdf  (58.7 KB)
│   │   ├── Fig04_TCGA_patient_deltas.pdf  (104.3 KB)
│   │   ├── Fig05_TCGA_score_sensitivity.pdf  (28.7 KB)
│   │   ├── Fig06_Toil_control_inventory.pdf  (30.7 KB)
│   │   ├── Fig07a_Toil_score_forest_pilot.pdf  (24.6 KB)
│   │   ├── Fig07b_Toil_score_forest_extension.pdf  (29.4 KB)
│   │   ├── Fig08_Toil_gene_heatmap.pdf  (92.2 KB)
│   │   ├── Fig09_Toil_selected_sample_scores.pdf  (234.7 KB)
│   │   ├── Fig10_Toil_sex_sensitivity.pdf  (28.2 KB)
│   │   ├── Fig11_Toil_matched_subset.pdf  (31.0 KB)
│   │   ├── Figure1_compact.pdf  (63.7 KB)
│   │   ├── Figure2_compact.pdf  (159.9 KB)
│   │   ├── Figure3_compact.pdf  (55.2 KB)
│   │   ├── Figure4_compact.pdf  (59.6 KB)
│   │   ├── Figure5_compact.pdf  (76.2 KB)
│   │   ├── FigureS1_print.pdf  (103.3 KB)
│   │   ├── FigureS10_tme_print.pdf  (53.0 KB)
│   │   ├── FigureS11_CGGA.pdf  (62.6 KB)
│   │   ├── FigureS11_CGGA.png  (315.2 KB)
│   │   ├── FigureS2_print.pdf  (72.9 KB)
│   │   ├── FigureS3_print.pdf  (348.4 KB)
│   │   ├── FigureS4_print.pdf  (40.3 KB)
│   │   ├── FigureS5_print.pdf  (122.4 KB)
│   │   ├── FigureS6_print.pdf  (130.4 KB)
│   │   ├── FigureS7_print.pdf  (59.7 KB)
│   │   ├── FigureS8_survival_compact.pdf  (58.9 KB)
│   │   ├── FigureS9_CGGA.pdf  (48.8 KB)
│   │   ├── FigureS9_CGGA.png  (367.3 KB)
│   │   ├── FigureS9_print.pdf  (153.7 KB)
│   │   ├── HSP05_families.pdf  (23.8 KB)
│   │   ├── HSP05_score.pdf  (20.9 KB)
│   │   ├── HSP06_control_scatter.pdf  (57.3 KB)
│   │   ├── HSP06_purity.pdf  (19.6 KB)
│   │   ├── HSP07_gene_breadth.pdf  (25.3 KB)
│   │   ├── HSP07_volcano_facets.pdf  (139.5 KB)
│   │   ├── HSP08_critical_genes_meta.pdf  (15.2 KB)
│   │   ├── HSP08_KM_LIHC.pdf  (20.2 KB)
│   │   ├── HSP08_KM_LUAD.pdf  (22.2 KB)
│   │   ├── HSP08_meta_forest_adjusted.pdf  (15.1 KB)
│   │   ├── HSP08_meta_forest_univariable.pdf  (15.1 KB)
│   │   ├── HSP08_meta_leave_one_out.pdf  (13.7 KB)
│   │   ├── HSP09_delta_rmst.pdf  (18.6 KB)
│   │   ├── HSP09_period_HR.pdf  (12.2 KB)
│   │   ├── HSP09_PH_LGG.pdf  (19.1 KB)
│   │   ├── HSP09_pooled_RMST.pdf  (17.6 KB)
│   │   ├── HSP09_RMST_LIHC.pdf  (73.3 KB)
│   │   ├── HSP10_cancer_heatmap.pdf  (20.1 KB)
│   │   ├── HSP10_pooled_heatmap.pdf  (19.9 KB)
│   │   ├── HSP11_A_connectivity.pdf  (13.1 KB)
│   │   ├── HSP11_B_edges.pdf  (15.0 KB)
│   │   ├── HSP11_C_threshold.pdf  (13.2 KB)
│   │   ├── HSP11_D_burden.pdf  (14.1 KB)
│   │   └── HSP11_E_purity.pdf  (13.2 KB)
│   ├── drafts/
│   │   ├── .gitkeep  (0.0 B)
│   │   ├── CGGA_SAP.md  (10.1 KB)
│   │   ├── CHANGELOG.md  (3.2 KB)
│   │   ├── commit-msg  (625.0 B)
│   │   ├── Cover_letter_CSAC.docx  (28.1 KB)
│   │   ├── Declarations_CSAC.md  (4.3 KB)
│   │   ├── FIGURES_PLAN.md  (1.8 KB)
│   │   ├── GraphicalAbstract.pdf  (32.3 KB)
│   │   ├── Highlights.txt  (392.0 B)
│   │   ├── manuscript_skeleton.md  (302.0 B)
│   │   ├── OPEN_ITEMS.md  (7.1 KB)
│   │   ├── PanCancer HSP pre-submission audit.md  (37.3 KB)
│   │   ├── PanCancer_HSP_Cell_Stress_and_Chaperones.docx  (7.6 MB)
│   │   ├── PanCancer_HSP_CGGA_Cell_Stress_and_Chaperones_Editorial_Revision.docx  (6.8 MB)
│   │   ├── PanCancer_HSP_CGGA_Cell_Stress_and_Chaperones_Linked.docx  (7.6 MB)
│   │   ├── PanCancer_HSP_CGGA_Cell_Stress_and_Chaperones_Zenodo.docx  (7.6 MB)
│   │   ├── PanCancer_HSP_CGGA_Cell_Stress_and_Chaperones.docx  (7.6 MB)
│   │   ├── PanCancer_HSP_coauthor_proof.pdf  (2.1 MB)
│   │   ├── PanCancer_HSP_coauthor_S10_proof.pdf  (2.1 MB)
│   │   ├── PanCancer_HSP_coauthor_S8_proof.pdf  (2.0 MB)
│   │   ├── PanCancer_HSP_coauthor_supplement_proof.pdf  (2.2 MB)
│   │   ├── PanCancer_HSP_coauthor_workflow_proof.pdf  (2.1 MB)
│   │   ├── PanCancer_HSP_compact_figures_proof.pdf  (1.9 MB)
│   │   ├── PanCancer_HSP_INCRAS70_theses.docx  (2.7 MB)
│   │   ├── PRECOMPILATION_CHECK.md  (2.3 KB)
│   │   ├── README_cgga_patch.md  (12.1 KB)
│   │   ├── theses_cgga_patch.tex  (23.1 KB)
│   │   └── theses_extended_cgga.pdf  (640.3 KB)
│   ├── figures/
│   │   ├── volcano/
│   │   │   ├── TCGA-BLCA.png  (297.1 KB)
│   │   │   ├── TCGA-BRCA.png  (294.9 KB)
│   │   │   ├── TCGA-CHOL.png  (307.8 KB)
│   │   │   ├── TCGA-COAD.png  (300.7 KB)
│   │   │   ├── TCGA-ESCA.png  (280.6 KB)
│   │   │   ├── TCGA-HNSC.png  (298.2 KB)
│   │   │   ├── TCGA-KICH.png  (315.3 KB)
│   │   │   ├── TCGA-KIRC.png  (288.2 KB)
│   │   │   ├── TCGA-KIRP.png  (272.7 KB)
│   │   │   ├── TCGA-LIHC.png  (287.9 KB)
│   │   │   ├── TCGA-LUAD.png  (303.1 KB)
│   │   │   ├── TCGA-LUSC.png  (309.1 KB)
│   │   │   ├── TCGA-PRAD.png  (294.5 KB)
│   │   │   ├── TCGA-READ.png  (297.3 KB)
│   │   │   ├── TCGA-STAD.png  (306.3 KB)
│   │   │   ├── TCGA-THCA.png  (281.6 KB)
│   │   │   └── TCGA-UCEC.png  (284.8 KB)
│   │   ├── .gitkeep  (0.0 B)
│   │   ├── Fig01_TCGA_pair_inventory.pdf  (24.2 KB)
│   │   ├── Fig01_TCGA_pair_inventory.png  (140.9 KB)
│   │   ├── Fig02_TCGA_score_forest.pdf  (27.8 KB)
│   │   ├── Fig02_TCGA_score_forest.png  (144.7 KB)
│   │   ├── Fig03_TCGA_gene_heatmap.pdf  (58.7 KB)
│   │   ├── Fig03_TCGA_gene_heatmap.png  (299.9 KB)
│   │   ├── Fig04_TCGA_patient_deltas.pdf  (104.3 KB)
│   │   ├── Fig04_TCGA_patient_deltas.png  (509.4 KB)
│   │   ├── Fig05_TCGA_score_sensitivity.pdf  (28.7 KB)
│   │   ├── Fig05_TCGA_score_sensitivity.png  (155.3 KB)
│   │   ├── Fig06_Toil_control_inventory.pdf  (30.7 KB)
│   │   ├── Fig06_Toil_control_inventory.png  (149.4 KB)
│   │   ├── Fig07a_Toil_score_forest_pilot.pdf  (24.6 KB)
│   │   ├── Fig07a_Toil_score_forest_pilot.png  (84.0 KB)
│   │   ├── Fig07b_Toil_score_forest_extension.pdf  (29.4 KB)
│   │   ├── Fig07b_Toil_score_forest_extension.png  (247.1 KB)
│   │   ├── Fig08_Toil_gene_heatmap.pdf  (92.2 KB)
│   │   ├── Fig08_Toil_gene_heatmap.png  (486.4 KB)
│   │   ├── Fig09_Toil_selected_sample_scores.pdf  (234.7 KB)
│   │   ├── Fig09_Toil_selected_sample_scores.png  (842.3 KB)
│   │   ├── Fig10_Toil_sex_sensitivity.pdf  (28.2 KB)
│   │   ├── Fig10_Toil_sex_sensitivity.png  (129.8 KB)
│   │   ├── Fig11_Toil_matched_subset.pdf  (31.0 KB)
│   │   ├── Fig11_Toil_matched_subset.png  (174.0 KB)
│   │   ├── HSP_Figure_and_Table_Legends.md  (24.5 KB)
│   │   ├── HSP05_10_Figure_and_Table_Legends.md  (12.6 KB)
│   │   ├── HSP05_families.pdf  (23.8 KB)
│   │   ├── HSP05_families.png  (244.1 KB)
│   │   ├── HSP05_score.pdf  (20.9 KB)
│   │   ├── HSP05_score.png  (166.8 KB)
│   │   ├── HSP06_control_scatter.pdf  (57.3 KB)
│   │   ├── HSP06_control_scatter.png  (337.2 KB)
│   │   ├── HSP06_purity.pdf  (19.6 KB)
│   │   ├── HSP06_purity.png  (128.4 KB)
│   │   ├── HSP07_gene_breadth.pdf  (25.3 KB)
│   │   ├── HSP07_gene_breadth.png  (253.8 KB)
│   │   ├── HSP07_volcano_by_cancer.pdf  (190.5 KB)
│   │   ├── HSP07_volcano_facets.pdf  (139.5 KB)
│   │   ├── HSP07_volcano_facets.png  (1.3 MB)
│   │   ├── HSP08_critical_gene_forests.pdf  (49.3 KB)
│   │   ├── HSP08_critical_genes_meta.pdf  (15.2 KB)
│   │   ├── HSP08_critical_genes_meta.png  (117.8 KB)
│   │   ├── HSP08_KM_LIHC.pdf  (20.2 KB)
│   │   ├── HSP08_KM_LUAD.pdf  (22.2 KB)
│   │   ├── HSP08_KM.pdf  (80.8 KB)
│   │   ├── HSP08_meta_forest_adjusted.pdf  (15.1 KB)
│   │   ├── HSP08_meta_forest_adjusted.png  (98.6 KB)
│   │   ├── HSP08_meta_forest_univariable.pdf  (15.1 KB)
│   │   ├── HSP08_meta_forest_univariable.png  (105.7 KB)
│   │   ├── HSP08_meta_leave_one_out.pdf  (13.7 KB)
│   │   ├── HSP08_meta_leave_one_out.png  (83.7 KB)
│   │   ├── HSP09_delta_rmst.pdf  (18.6 KB)
│   │   ├── HSP09_delta_rmst.png  (80.5 KB)
│   │   ├── HSP09_period_HR.pdf  (12.2 KB)
│   │   ├── HSP09_period_HR.png  (71.1 KB)
│   │   ├── HSP09_PH_LGG.pdf  (19.1 KB)
│   │   ├── HSP09_pooled_RMST.pdf  (17.6 KB)
│   │   ├── HSP09_pooled_RMST.png  (54.7 KB)
│   │   └── ... (+12 more)
│   ├── references/
│   │   ├── .gitkeep  (0.0 B)
│   │   └── references.bib  (7.5 KB)
│   ├── submission/
│   │   ├── .gitkeep  (0.0 B)
│   │   └── CSTRES-D-26-00115.pdf  (5.6 MB)
│   ├── supplement/
│   │   ├── pancancer-hsp-zenodo/
│   │   │   ├── PanCancer-HSP_manifest.tsv  (19.9 KB)
│   │   │   ├── PanCancer-HSP_v1.0.0_deposit-candidate.zip  (1.2 MB)
│   │   │   └── PanCancer-HSP_v1.0.0_deposit-candidate.zip.sha256  (109.0 B)
│   │   ├── .gitkeep  (0.0 B)
│   │   ├── cgga_figure.tex  (1.8 KB)
│   │   ├── faq_coauthors.tex  (46.9 KB)
│   │   ├── pancancer_hsp_appendix.tex  (19.0 KB)
│   │   ├── pancancer_hsp_exploratory_results.tex  (7.5 KB)
│   │   ├── pancancer_hsp_exploratory.tex  (6.4 KB)
│   │   ├── pancancer_hsp_tables.tex  (5.1 KB)
│   │   ├── pipeline_scheme_block_v2.tex  (10.9 KB)
│   │   ├── pipeline_scheme_block_v3_ru.tex  (11.9 KB)
│   │   ├── pipeline_scheme_block.tex  (8.9 KB)
│   │   ├── pipeline_scheme_manuscript_block_v2.tex  (8.6 KB)
│   │   ├── pipeline_scheme_manuscript_block.tex  (8.9 KB)
│   │   └── theses_extended.tex  (89.4 KB)
│   ├── tables/
│   │   ├── HSP_GTEx_Extension/
│   │   │   ├── README.md  (3.1 KB)
│   │   │   ├── toil_hsp_gene_contrasts.tsv  (717.0 KB)
│   │   │   ├── toil_hsp_provenance.txt  (16.2 KB)
│   │   │   ├── toil_hsp_qc.tsv  (1.5 KB)
│   │   │   ├── toil_hsp_score_contrasts.tsv  (23.0 KB)
│   │   │   └── toil_hsp_scores_by_sample.tsv  (744.2 KB)
│   │   ├── HSP_GTEx_THCA_LIHC/
│   │   │   ├── README.md  (4.0 KB)
│   │   │   ├── toil_hsp_gene_contrasts.tsv  (149.1 KB)
│   │   │   ├── toil_hsp_provenance.txt  (1.6 KB)
│   │   │   ├── toil_hsp_qc.tsv  (341.0 B)
│   │   │   ├── toil_hsp_score_contrasts.tsv  (4.9 KB)
│   │   │   ├── toil_hsp_scores_by_sample.tsv  (157.5 KB)
│   │   │   └── toil_score_sex_sensitivity.tsv  (1.9 KB)
│   │   ├── HSP_Paired_TCGA/
│   │   │   ├── HALLMARK_UNFOLDED_PROTEIN_RESPONSE.gmt  (816.0 B)
│   │   │   ├── README.md  (6.1 KB)
│   │   │   ├── tcga_de_HSP.tsv  (428.0 KB)
│   │   │   ├── tcga_file_sample_manifest.tsv  (3.9 MB)
│   │   │   ├── tcga_model_provenance.txt  (1.8 KB)
│   │   │   ├── tcga_paired_cohort_inventory.tsv  (1.1 KB)
│   │   │   ├── tcga_run_qc.tsv  (3.5 KB)
│   │   │   ├── tcga_score_paired_tests.tsv  (8.1 KB)
│   │   │   ├── tcga_score_samples.tsv  (144.8 KB)
│   │   │   └── tcga_score_sensitivity.tsv  (9.2 KB)
│   │   ├── .gitkeep  (0.0 B)
│   │   ├── cgga_provenance.tsv  (2.3 KB)
│   │   ├── cgga_vs_tcga_concordance.tsv  (17.3 KB)
│   │   ├── FigureS11_CGGA_source_data.tsv  (11.1 KB)
│   │   ├── FigureS9_source_data.tsv  (9.2 KB)
│   │   ├── HSP05_family_effects.tsv  (8.5 KB)
│   │   ├── HSP05_group_means.tsv  (1.4 KB)
│   │   ├── HSP06_control_concordance.tsv  (553.0 B)
│   │   ├── HSP06_lfc_by_control.tsv  (119.0 KB)
│   │   ├── HSP06_purity_sensitivity.tsv  (3.1 KB)
│   │   ├── HSP07_critical_coverage.tsv  (299.0 B)
│   │   ├── HSP07_sensitivity_support.tsv  (148.4 KB)
│   │   ├── HSP07_T1_HSP_DE_long.tsv  (471.0 KB)
│   │   ├── HSP07_T2_log2FC_wide.tsv  (32.5 KB)
│   │   ├── HSP07_T3_BH_wide.tsv  (34.5 KB)
│   │   ├── HSP07_T4_cancer_summary.tsv  (789.0 B)
│   │   ├── HSP07_T5_gene_summary.tsv  (10.1 KB)
│   │   ├── HSP07_T6_family_by_cancer.tsv  (8.3 KB)
│   │   ├── HSP07_T7_threshold_grid.tsv  (51.8 KB)
│   │   ├── HSP07_tables.xlsx  (372.1 KB)
│   │   ├── HSP08_clinical_provenance.tsv  (176.0 B)
│   │   ├── HSP08_cox_score.tsv  (3.7 KB)
│   │   ├── HSP08_critical_cox.tsv  (37.9 KB)
│   │   ├── HSP08_critical_pooled.tsv  (3.3 KB)
│   │   ├── HSP08_leave_one_out.tsv  (2.8 KB)
│   │   ├── HSP08_patient_data.tsv  (449.2 KB)
│   │   ├── HSP08_pooled.tsv  (475.0 B)
│   │   ├── HSP08_QC.tsv  (580.0 B)
│   │   ├── HSP09_adjusted_by_cancer.tsv  (1.1 KB)
│   │   ├── HSP09_period_HR.tsv  (2.2 KB)
│   │   ├── HSP09_pooled.tsv  (324.0 B)
│   │   ├── HSP09_QC.tsv  (382.0 B)
│   │   ├── HSP09_rmst_by_cancer.tsv  (1.4 KB)
│   │   ├── HSP09_rmst_patient_data.tsv  (449.2 KB)
│   │   ├── HSP09_rmst_results.xlsx  (294.4 KB)
│   │   ├── HSP10_correlations_by_cancer.tsv  (128.2 KB)
│   │   ├── HSP10_pooled_correlations.tsv  (82.8 KB)
│   │   ├── HSP10_signature_coverage.tsv  (1.1 KB)
│   │   ├── HSP10_signature_provenance.tsv  (89.0 B)
│   │   ├── HSP10_signature_scores.tsv  (649.7 KB)
│   │   ├── HSP11_cohort_connectivity.tsv  (2.5 KB)
│   │   ├── HSP11_cohort_edges.tsv  (48.3 KB)
│   │   ├── HSP11_leave_one_cohort_out.tsv  (877.0 B)
│   │   ├── HSP11_pooled_connectivity.tsv  (278.0 B)
│   │   ├── HSP11_pooled_edges.tsv  (2.6 KB)
│   │   ├── HSP11_provenance.txt  (3.3 KB)
│   │   ├── HSP11_QC.tsv  (1.4 KB)
│   │   ├── HSP11_threshold_components.tsv  (5.0 KB)
│   │   ├── HSP12_selected_transcripts.tsv  (16.5 KB)
│   │   ├── README.md  (3.1 KB)
│   │   ├── toil_hsp_gene_contrasts.tsv  (717.0 KB)
│   │   ├── toil_hsp_provenance.txt  (16.2 KB)
│   │   ├── toil_hsp_qc.tsv  (1.5 KB)
│   │   ├── toil_hsp_score_contrasts.tsv  (23.0 KB)
│   │   └── toil_hsp_scores_by_sample.tsv  (744.2 KB)
│   ├── tex-figure-toolkit/
│   │   ├── style/
│   │   │   ├── plot_style.py  (608.0 B)
│   │   │   └── plot_style.R  (654.0 B)
│   │   ├── templates/
│   │   │   ├── draw_effect.py  (1.5 KB)
│   │   │   ├── draw_effect.R  (1.4 KB)
│   │   │   ├── pancancer-hsp.yml  (119.0 B)
│   │   │   ├── poc-proof.tex  (268.0 B)
│   │   │   ├── project.yml  (575.0 B)
│   │   │   ├── redraw.yml  (599.0 B)
│   │   │   └── review-brief.md  (1.7 KB)
│   │   ├── tests/
│   │   │   └── smoke.py  (8.4 KB)
│   │   ├── figurekit.py  (25.0 KB)
│   │   ├── README.md  (13.7 KB)
│   │   ├── requirements.txt  (53.0 B)
│   │   └── tex-figure-toolkit.zip  (23.3 KB)
│   ├── combined.aux  (228.0 B)
│   ├── combined.log  (46.2 KB)
│   ├── combined.out  (0.0 B)
│   ├── combined.pdf  (2.9 MB)
│   ├── combined.tex  (2.9 KB)
│   ├── combined.ver  (2.0 B)
│   ├── PanCancer_HSP_manuscript_CGGA.aux  (57.0 KB)
│   ├── PanCancer_HSP_manuscript_CGGA.log  (60.5 KB)
│   ├── PanCancer_HSP_manuscript_CGGA.out  (8.5 KB)
│   ├── PanCancer_HSP_manuscript_CGGA.pdf  (2.3 MB)
│   ├── PanCancer_HSP_manuscript_CGGA.synctex.gz  (512.2 KB)
│   ├── PanCancer_HSP_manuscript_CGGA.tex  (108.0 KB)
│   ├── PanCancer_HSP_manuscript_CGGA.ver  (2.0 B)
│   ├── PanCancer_HSP_manuscript.aux  (53.1 KB)
│   ├── PanCancer_HSP_manuscript.build  (21.0 B)
│   ├── PanCancer_HSP_manuscript.log  (60.1 KB)
│   ├── PanCancer_HSP_manuscript.out  (8.3 KB)
│   ├── PanCancer_HSP_manuscript.pdf  (2.2 MB)
│   ├── PanCancer_HSP_manuscript.synctex.gz  (496.9 KB)
│   ├── PanCancer_HSP_manuscript.tex  (104.7 KB)
│   ├── PanCancer_HSP_manuscript.ver  (3.0 B)
│   ├── tex-figure-toolkit.zip  (23.3 KB)
│   ├── theses_extended_CGGA_S11.pdf  (701.1 KB)
│   ├── theses_extended.aux  (18.7 KB)
│   ├── theses_extended.log  (47.5 KB)
│   ├── theses_extended.out  (2.8 KB)
│   ├── theses_extended.pdf  (701.1 KB)
│   ├── theses_extended.synctex.gz  (127.5 KB)
│   ├── theses_extended.tex  (107.5 KB)
│   └── theses_extended.ver  (3.0 B)
├── reports/
│   └── .gitkeep  (0.0 B)
├── results/
│   ├── cgga/
│   │   ├── cgga_control_contrast_common.tsv  (1.6 KB)
│   │   ├── cgga_control_contrast.tsv  (1.5 KB)
│   │   ├── cgga_cox_common.tsv  (1.9 KB)
│   │   ├── cgga_cox_meta_common.tsv  (697.0 B)
│   │   ├── cgga_cox_meta.tsv  (665.0 B)
│   │   ├── cgga_cox.tsv  (1.8 KB)
│   │   ├── cgga_family_coordination_common.tsv  (346.0 B)
│   │   ├── cgga_family_coordination.tsv  (346.0 B)
│   │   ├── cgga_family_scores.tsv  (169.8 KB)
│   │   ├── cgga_grade_gradient_common.tsv  (1.6 KB)
│   │   ├── cgga_grade_gradient.tsv  (1.5 KB)
│   │   ├── cgga_hsp_phospho_rows.tsv  (5.9 KB)
│   │   ├── cgga_pair_corr_common.tsv  (3.4 KB)
│   │   ├── cgga_pair_corr.tsv  (3.4 KB)
│   │   ├── cgga_panel_coverage.tsv  (322.0 B)
│   │   ├── cgga_protein_score_samples.tsv  (1.6 KB)
│   │   ├── cgga_rna_protein_concordance.tsv  (5.1 KB)
│   │   ├── cgga_score_samples.tsv  (206.4 KB)
│   │   └── HSP25_provenance.txt  (1.5 KB)
│   ├── figures/
│   │   ├── heatmaps/
│   │   │   └── .gitkeep  (0.0 B)
│   │   ├── qc/
│   │   │   └── .gitkeep  (0.0 B)
│   │   ├── survival/
│   │   │   └── .gitkeep  (0.0 B)
│   │   ├── tme/
│   │   │   └── .gitkeep  (0.0 B)
│   │   ├── volcano/
│   │   │   ├── .gitkeep  (0.0 B)
│   │   │   ├── TCGA-BLCA.png  (297.1 KB)
│   │   │   ├── TCGA-BRCA.png  (294.9 KB)
│   │   │   ├── TCGA-CHOL.png  (307.8 KB)
│   │   │   ├── TCGA-COAD.png  (300.7 KB)
│   │   │   ├── TCGA-ESCA.png  (280.6 KB)
│   │   │   ├── TCGA-HNSC.png  (298.2 KB)
│   │   │   ├── TCGA-KICH.png  (315.3 KB)
│   │   │   ├── TCGA-KIRC.png  (288.2 KB)
│   │   │   ├── TCGA-KIRP.png  (272.7 KB)
│   │   │   ├── TCGA-LIHC.png  (287.9 KB)
│   │   │   ├── TCGA-LUAD.png  (303.1 KB)
│   │   │   ├── TCGA-LUSC.png  (309.1 KB)
│   │   │   ├── TCGA-PRAD.png  (294.5 KB)
│   │   │   ├── TCGA-READ.png  (297.3 KB)
│   │   │   ├── TCGA-STAD.png  (306.3 KB)
│   │   │   ├── TCGA-THCA.png  (281.6 KB)
│   │   │   └── TCGA-UCEC.png  (284.8 KB)
│   │   ├── Fig01_TCGA_pair_inventory.pdf  (24.2 KB)
│   │   ├── Fig01_TCGA_pair_inventory.png  (140.9 KB)
│   │   ├── Fig02_TCGA_score_forest.pdf  (27.8 KB)
│   │   ├── Fig02_TCGA_score_forest.png  (144.7 KB)
│   │   ├── Fig03_TCGA_gene_heatmap.pdf  (58.7 KB)
│   │   ├── Fig03_TCGA_gene_heatmap.png  (299.9 KB)
│   │   ├── Fig04_TCGA_patient_deltas.pdf  (104.3 KB)
│   │   ├── Fig04_TCGA_patient_deltas.png  (509.4 KB)
│   │   ├── Fig05_TCGA_score_sensitivity.pdf  (28.7 KB)
│   │   ├── Fig05_TCGA_score_sensitivity.png  (155.3 KB)
│   │   ├── Fig06_Toil_control_inventory.pdf  (30.7 KB)
│   │   ├── Fig06_Toil_control_inventory.png  (149.4 KB)
│   │   ├── Fig07a_Toil_score_forest_pilot.pdf  (24.6 KB)
│   │   ├── Fig07a_Toil_score_forest_pilot.png  (84.0 KB)
│   │   ├── Fig07b_Toil_score_forest_extension.pdf  (29.4 KB)
│   │   ├── Fig07b_Toil_score_forest_extension.png  (247.1 KB)
│   │   ├── Fig08_Toil_gene_heatmap.pdf  (92.2 KB)
│   │   ├── Fig08_Toil_gene_heatmap.png  (486.4 KB)
│   │   ├── Fig09_Toil_selected_sample_scores.pdf  (234.7 KB)
│   │   ├── Fig09_Toil_selected_sample_scores.png  (842.3 KB)
│   │   ├── Fig10_Toil_sex_sensitivity.pdf  (28.2 KB)
│   │   ├── Fig10_Toil_sex_sensitivity.png  (129.8 KB)
│   │   ├── Fig11_Toil_matched_subset.pdf  (31.0 KB)
│   │   ├── Fig11_Toil_matched_subset.png  (174.0 KB)
│   │   ├── HSP_Figure_and_Table_Legends.md  (24.5 KB)
│   │   ├── HSP05_10_Figure_and_Table_Legends.md  (12.6 KB)
│   │   ├── HSP05_families.pdf  (23.8 KB)
│   │   ├── HSP05_families.png  (244.1 KB)
│   │   ├── HSP05_score.pdf  (20.9 KB)
│   │   ├── HSP05_score.png  (166.8 KB)
│   │   ├── HSP06_control_scatter.pdf  (57.3 KB)
│   │   ├── HSP06_control_scatter.png  (337.2 KB)
│   │   ├── HSP06_purity.pdf  (19.6 KB)
│   │   ├── HSP06_purity.png  (128.4 KB)
│   │   ├── HSP07_gene_breadth.pdf  (25.3 KB)
│   │   ├── HSP07_gene_breadth.png  (253.8 KB)
│   │   ├── HSP07_volcano_by_cancer.pdf  (190.5 KB)
│   │   ├── HSP07_volcano_facets.pdf  (139.5 KB)
│   │   ├── HSP07_volcano_facets.png  (1.3 MB)
│   │   ├── HSP08_critical_gene_forests.pdf  (49.3 KB)
│   │   ├── HSP08_critical_genes_meta.pdf  (15.2 KB)
│   │   ├── HSP08_critical_genes_meta.png  (117.8 KB)
│   │   ├── HSP08_KM.pdf  (80.8 KB)
│   │   ├── HSP08_meta_forest_adjusted.pdf  (15.1 KB)
│   │   ├── HSP08_meta_forest_adjusted.png  (98.6 KB)
│   │   ├── HSP08_meta_forest_univariable.pdf  (15.1 KB)
│   │   ├── HSP08_meta_forest_univariable.png  (105.7 KB)
│   │   ├── HSP08_meta_leave_one_out.pdf  (13.7 KB)
│   │   ├── HSP08_meta_leave_one_out.png  (83.7 KB)
│   │   ├── HSP09_delta_rmst.pdf  (18.6 KB)
│   │   ├── HSP09_delta_rmst.png  (80.5 KB)
│   │   ├── HSP09_period_HR.pdf  (12.2 KB)
│   │   ├── HSP09_period_HR.png  (71.1 KB)
│   │   ├── HSP09_pooled_RMST.pdf  (17.6 KB)
│   │   ├── HSP09_pooled_RMST.png  (54.7 KB)
│   │   └── ... (+6 more)
│   ├── hsp_followup/
│   │   ├── cache/
│   │   │   └── toil_split/
│   │   │       ├── COAD/  [...]
│   │   │       ├── GBM/  [...]
│   │   │       ├── KIRC/  [...]
│   │   │       ├── KIRP/  [...]
│   │   │       ├── LGG/  [...]
│   │   │       ├── LUAD/  [...]
│   │   │       ├── LUSC/  [...]
│   │   │       ├── PAAD/  [...]
│   │   │       ├── PRAD/  [...]
│   │   │       └── STAD/  [...]
│   │   ├── figures/
│   │   │   ├── volcano/
│   │   │   │   ├── TCGA-BLCA.png  (297.1 KB)
│   │   │   │   ├── TCGA-BRCA.png  (294.9 KB)
│   │   │   │   ├── TCGA-CHOL.png  (307.8 KB)
│   │   │   │   ├── TCGA-COAD.png  (300.7 KB)
│   │   │   │   ├── TCGA-ESCA.png  (280.6 KB)
│   │   │   │   ├── TCGA-HNSC.png  (298.2 KB)
│   │   │   │   ├── TCGA-KICH.png  (315.3 KB)
│   │   │   │   ├── TCGA-KIRC.png  (288.2 KB)
│   │   │   │   ├── TCGA-KIRP.png  (272.7 KB)
│   │   │   │   ├── TCGA-LIHC.png  (287.9 KB)
│   │   │   │   ├── TCGA-LUAD.png  (303.1 KB)
│   │   │   │   ├── TCGA-LUSC.png  (309.1 KB)
│   │   │   │   ├── TCGA-PRAD.png  (294.5 KB)
│   │   │   │   ├── TCGA-READ.png  (297.3 KB)
│   │   │   │   ├── TCGA-STAD.png  (306.3 KB)
│   │   │   │   ├── TCGA-THCA.png  (281.6 KB)
│   │   │   │   └── TCGA-UCEC.png  (284.8 KB)
│   │   │   ├── HSP05_families.pdf  (23.8 KB)
│   │   │   ├── HSP05_families.png  (244.1 KB)
│   │   │   ├── HSP05_score.pdf  (20.9 KB)
│   │   │   ├── HSP05_score.png  (166.8 KB)
│   │   │   ├── HSP06_control_scatter.pdf  (57.3 KB)
│   │   │   ├── HSP06_control_scatter.png  (337.2 KB)
│   │   │   ├── HSP06_purity.pdf  (19.6 KB)
│   │   │   ├── HSP06_purity.png  (128.4 KB)
│   │   │   ├── HSP07_gene_breadth.pdf  (25.3 KB)
│   │   │   ├── HSP07_gene_breadth.png  (253.8 KB)
│   │   │   ├── HSP07_volcano_by_cancer.pdf  (190.5 KB)
│   │   │   ├── HSP07_volcano_facets.pdf  (139.5 KB)
│   │   │   ├── HSP07_volcano_facets.png  (1.3 MB)
│   │   │   ├── HSP08_critical_gene_forests.pdf  (49.3 KB)
│   │   │   ├── HSP08_critical_genes_meta.pdf  (15.2 KB)
│   │   │   ├── HSP08_critical_genes_meta.png  (117.8 KB)
│   │   │   ├── HSP08_KM.pdf  (80.8 KB)
│   │   │   ├── HSP08_meta_forest_adjusted.pdf  (15.1 KB)
│   │   │   ├── HSP08_meta_forest_adjusted.png  (98.6 KB)
│   │   │   ├── HSP08_meta_forest_univariable.pdf  (15.1 KB)
│   │   │   ├── HSP08_meta_forest_univariable.png  (105.7 KB)
│   │   │   ├── HSP08_meta_leave_one_out.pdf  (13.7 KB)
│   │   │   ├── HSP08_meta_leave_one_out.png  (83.7 KB)
│   │   │   ├── HSP09_delta_rmst.pdf  (18.6 KB)
│   │   │   ├── HSP09_delta_rmst.png  (80.5 KB)
│   │   │   ├── HSP09_period_HR.pdf  (12.2 KB)
│   │   │   ├── HSP09_period_HR.png  (71.1 KB)
│   │   │   ├── HSP09_pooled_RMST.pdf  (17.6 KB)
│   │   │   ├── HSP09_pooled_RMST.png  (54.7 KB)
│   │   │   ├── HSP09_rmst_curves.pdf  (462.8 KB)
│   │   │   ├── HSP09_Schoenfeld.pdf  (74.4 KB)
│   │   │   ├── HSP10_cancer_heatmap.pdf  (20.1 KB)
│   │   │   ├── HSP10_cancer_heatmap.png  (204.2 KB)
│   │   │   ├── HSP10_pooled_heatmap.pdf  (19.9 KB)
│   │   │   └── HSP10_pooled_heatmap.png  (254.0 KB)
│   │   ├── logs/
│   │   │   ├── HSP05.txt  (1.2 KB)
│   │   │   ├── HSP06.txt  (3.2 KB)
│   │   │   ├── HSP07.txt  (1.2 KB)
│   │   │   ├── HSP08.txt  (1.4 KB)
│   │   │   ├── HSP09.txt  (1.5 KB)
│   │   │   └── HSP10.txt  (4.2 KB)
│   │   ├── objects/
│   │   │   └── HSP09_rmst_objects.rds  (72.9 KB)
│   │   └── tables/
│   │       ├── HSP05_family_effects.tsv  (8.5 KB)
│   │       ├── HSP05_group_means.tsv  (1.4 KB)
│   │       ├── HSP06_control_concordance.tsv  (553.0 B)
│   │       ├── HSP06_lfc_by_control.tsv  (119.0 KB)
│   │       ├── HSP06_purity_sensitivity.tsv  (3.1 KB)
│   │       ├── HSP07_critical_coverage.tsv  (299.0 B)
│   │       ├── HSP07_sensitivity_support.tsv  (148.4 KB)
│   │       ├── HSP07_T1_HSP_DE_long.tsv  (471.0 KB)
│   │       ├── HSP07_T2_log2FC_wide.tsv  (32.5 KB)
│   │       ├── HSP07_T3_BH_wide.tsv  (34.5 KB)
│   │       ├── HSP07_T4_cancer_summary.tsv  (789.0 B)
│   │       ├── HSP07_T5_gene_summary.tsv  (10.1 KB)
│   │       ├── HSP07_T6_family_by_cancer.tsv  (8.3 KB)
│   │       ├── HSP07_T7_threshold_grid.tsv  (51.8 KB)
│   │       ├── HSP07_tables.xlsx  (372.1 KB)
│   │       ├── HSP08_clinical_provenance.tsv  (176.0 B)
│   │       ├── HSP08_cox_score.tsv  (3.7 KB)
│   │       ├── HSP08_critical_cox.tsv  (37.9 KB)
│   │       ├── HSP08_critical_pooled.tsv  (3.3 KB)
│   │       ├── HSP08_leave_one_out.tsv  (2.8 KB)
│   │       ├── HSP08_patient_data.tsv  (449.2 KB)
│   │       ├── HSP08_pooled.tsv  (475.0 B)
│   │       ├── HSP08_QC.tsv  (580.0 B)
│   │       ├── HSP09_adjusted_by_cancer.tsv  (1.1 KB)
│   │       ├── HSP09_period_HR.tsv  (2.2 KB)
│   │       ├── HSP09_pooled.tsv  (324.0 B)
│   │       ├── HSP09_QC.tsv  (382.0 B)
│   │       ├── HSP09_rmst_by_cancer.tsv  (1.4 KB)
│   │       ├── HSP09_rmst_patient_data.tsv  (449.2 KB)
│   │       ├── HSP09_rmst_results.xlsx  (294.4 KB)
│   │       ├── HSP10_correlations_by_cancer.tsv  (128.2 KB)
│   │       ├── HSP10_pooled_correlations.tsv  (82.8 KB)
│   │       ├── HSP10_signature_coverage.tsv  (1.1 KB)
│   │       ├── HSP10_signature_provenance.tsv  (89.0 B)
│   │       └── HSP10_signature_scores.tsv  (649.7 KB)
│   ├── hsp_network/
│   │   ├── figures/
│   │   │   ├── HSP11_A_connectivity.pdf  (13.1 KB)
│   │   │   ├── HSP11_B_edges.pdf  (15.0 KB)
│   │   │   ├── HSP11_C_threshold.pdf  (13.2 KB)
│   │   │   ├── HSP11_D_burden.pdf  (14.1 KB)
│   │   │   └── HSP11_E_purity.pdf  (13.2 KB)
│   │   ├── tables/
│   │   │   ├── HSP11_cohort_connectivity.tsv  (2.5 KB)
│   │   │   ├── HSP11_cohort_edges.tsv  (48.3 KB)
│   │   │   ├── HSP11_leave_one_cohort_out.tsv  (877.0 B)
│   │   │   ├── HSP11_pooled_connectivity.tsv  (278.0 B)
│   │   │   ├── HSP11_pooled_edges.tsv  (2.6 KB)
│   │   │   ├── HSP11_QC.tsv  (1.4 KB)
│   │   │   └── HSP11_threshold_components.tsv  (5.0 KB)
│   │   └── HSP11_provenance.txt  (3.3 KB)
│   ├── HSP13/
│   │   ├── all_pairs/
│   │   │   ├── graphml/
│   │   │   │   ├── TCGA-BRCA_adjacent_top0.1.graphml  (54.6 KB)
│   │   │   │   ├── TCGA-BRCA_tumor_top0.1.graphml  (54.6 KB)
│   │   │   │   ├── TCGA-KIRC_adjacent_top0.1.graphml  (56.8 KB)
│   │   │   │   ├── TCGA-KIRC_tumor_top0.1.graphml  (56.8 KB)
│   │   │   │   ├── TCGA-LUAD_adjacent_top0.1.graphml  (56.8 KB)
│   │   │   │   └── TCGA-LUAD_tumor_top0.1.graphml  (56.8 KB)
│   │   │   ├── HSP13_edge_convergence.tsv  (242.1 KB)
│   │   │   ├── HSP13_edges_by_cohort.tsv  (1.6 MB)
│   │   │   ├── HSP13_hubs_by_cohort.tsv  (41.9 KB)
│   │   │   ├── HSP13_QC.tsv  (146.0 B)
│   │   │   ├── HSP13_run_parameters.txt  (76.0 B)
│   │   │   ├── HSP13_TCGA-BRCA.pdf  (212.5 KB)
│   │   │   ├── HSP13_TCGA-KIRC.pdf  (221.1 KB)
│   │   │   ├── HSP13_TCGA-LUAD.pdf  (219.4 KB)
│   │   │   ├── HSP13_topology_by_cohort.tsv  (28.3 KB)
│   │   │   ├── HSP13_topology_forest.pdf  (9.8 KB)
│   │   │   ├── HSP13_topology_forest.png  (170.1 KB)
│   │   │   ├── HSP13_topology_pooled.tsv  (5.0 KB)
│   │   │   └── sessionInfo_HSP13.txt  (3.8 KB)
│   │   ├── CPE_adjusted/
│   │   │   ├── graphml/
│   │   │   │   ├── TCGA-BRCA_adjacent_top0.1.graphml  (54.6 KB)
│   │   │   │   ├── TCGA-BRCA_tumor_top0.1.graphml  (54.6 KB)
│   │   │   │   ├── TCGA-KIRC_adjacent_top0.1.graphml  (56.9 KB)
│   │   │   │   ├── TCGA-KIRC_tumor_top0.1.graphml  (56.8 KB)
│   │   │   │   ├── TCGA-LUAD_adjacent_top0.1.graphml  (56.8 KB)
│   │   │   │   └── TCGA-LUAD_tumor_top0.1.graphml  (56.8 KB)
│   │   │   ├── HSP13_edge_convergence.tsv  (249.8 KB)
│   │   │   ├── HSP13_edges_by_cohort.tsv  (1.3 MB)
│   │   │   ├── HSP13_hubs_by_cohort.tsv  (37.4 KB)
│   │   │   ├── HSP13_QC.tsv  (149.0 B)
│   │   │   ├── HSP13_run_parameters.txt  (79.0 B)
│   │   │   ├── HSP13_TCGA-BRCA.pdf  (212.1 KB)
│   │   │   ├── HSP13_TCGA-KIRC.pdf  (221.1 KB)
│   │   │   ├── HSP13_TCGA-LUAD.pdf  (219.6 KB)
│   │   │   ├── HSP13_topology_by_cohort.tsv  (25.0 KB)
│   │   │   ├── HSP13_topology_forest.pdf  (9.6 KB)
│   │   │   ├── HSP13_topology_forest.png  (165.0 KB)
│   │   │   ├── HSP13_topology_pooled.tsv  (5.1 KB)
│   │   │   └── sessionInfo_HSP13.txt  (3.8 KB)
│   │   └── CPE_complete/
│   │       ├── graphml/
│   │       │   ├── TCGA-BRCA_adjacent_top0.1.graphml  (54.6 KB)
│   │       │   ├── TCGA-BRCA_tumor_top0.1.graphml  (54.6 KB)
│   │       │   ├── TCGA-KIRC_adjacent_top0.1.graphml  (56.8 KB)
│   │       │   ├── TCGA-KIRC_tumor_top0.1.graphml  (56.8 KB)
│   │       │   ├── TCGA-LUAD_adjacent_top0.1.graphml  (56.8 KB)
│   │       │   └── TCGA-LUAD_tumor_top0.1.graphml  (56.8 KB)
│   │       ├── HSP13_edge_convergence.tsv  (242.1 KB)
│   │       ├── HSP13_edges_by_cohort.tsv  (1.6 MB)
│   │       ├── HSP13_hubs_by_cohort.tsv  (42.1 KB)
│   │       ├── HSP13_QC.tsv  (155.0 B)
│   │       ├── HSP13_run_parameters.txt  (79.0 B)
│   │       ├── HSP13_TCGA-BRCA.pdf  (212.5 KB)
│   │       ├── HSP13_TCGA-KIRC.pdf  (221.1 KB)
│   │       ├── HSP13_TCGA-LUAD.pdf  (219.4 KB)
│   │       ├── HSP13_topology_by_cohort.tsv  (28.4 KB)
│   │       ├── HSP13_topology_forest.pdf  (9.8 KB)
│   │       ├── HSP13_topology_forest.png  (169.4 KB)
│   │       ├── HSP13_topology_pooled.tsv  (5.1 KB)
│   │       └── sessionInfo_HSP13.txt  (3.8 KB)
│   ├── HSP13_full/
│   │   ├── HSP13_edges_descriptive.tsv  (14.8 MB)
│   │   ├── HSP13_louvain_seeds.tsv  (8.7 KB)
│   │   ├── HSP13_primary_modularity.tsv  (10.2 KB)
│   │   ├── HSP13_run.txt  (3.2 KB)
│   │   └── HSP13_secondary_descriptive.tsv  (52.1 KB)
│   ├── HSP14/
│   │   ├── HSP14_cohort_cosine.tsv  (212.0 B)
│   │   ├── HSP14_cohort_similarity.pdf  (6.1 KB)
│   │   ├── HSP14_cohort_spearman.tsv  (159.0 B)
│   │   ├── HSP14_cpe_sensitivity.tsv  (584.0 B)
│   │   ├── HSP14_delta_pc1_loadings.pdf  (8.7 KB)
│   │   ├── HSP14_delta_pc1_loadings.tsv  (6.4 KB)
│   │   ├── HSP14_delta_pca_variance.tsv  (336.0 B)
│   │   ├── HSP14_pan_cancer_biplot.pdf  (5.5 KB)
│   │   ├── HSP14_pan_cancer_biplot.png  (182.7 KB)
│   │   ├── HSP14_pan_pca_variance.tsv  (154.0 B)
│   │   ├── HSP14_pc_paired_shift.tsv  (1.7 KB)
│   │   ├── HSP14_pca_paired_arrows.pdf  (39.9 KB)
│   │   ├── HSP14_pca_paired_arrows.png  (1.2 MB)
│   │   ├── HSP14_pca_variance.tsv  (532.0 B)
│   │   ├── HSP14_permanova.tsv  (219.0 B)
│   │   ├── HSP14_run_parameters.txt  (67.0 B)
│   │   ├── HSP14_scree.pdf  (5.5 KB)
│   │   └── sessionInfo_HSP14.txt  (4.0 KB)
│   ├── HSP14_full/
│   │   ├── HSP14_cohort_cosine.tsv  (2.8 KB)
│   │   ├── HSP14_cohort_similarity.pdf  (7.9 KB)
│   │   ├── HSP14_cohort_spearman.tsv  (2.7 KB)
│   │   ├── HSP14_cpe_sensitivity.tsv  (1.9 KB)
│   │   ├── HSP14_delta_pc1_loadings.pdf  (14.6 KB)
│   │   ├── HSP14_delta_pc1_loadings.tsv  (23.9 KB)
│   │   ├── HSP14_delta_pca_variance.tsv  (1.2 KB)
│   │   ├── HSP14_paired_bootstrap.tsv  (2.1 KB)
│   │   ├── HSP14_pan_cancer_biplot.pdf  (6.2 KB)
│   │   ├── HSP14_pan_cancer_biplot.png  (173.5 KB)
│   │   ├── HSP14_pan_pca_variance.tsv  (560.0 B)
│   │   ├── HSP14_pc_paired_shift.tsv  (6.7 KB)
│   │   ├── HSP14_pca_paired_arrows.pdf  (96.5 KB)
│   │   ├── HSP14_pca_paired_arrows.png  (1.5 MB)
│   │   ├── HSP14_pca_variance.tsv  (2.0 KB)
│   │   ├── HSP14_permanova.tsv  (831.0 B)
│   │   ├── HSP14_run_parameters.txt  (172.0 B)
│   │   ├── HSP14_scree.pdf  (7.5 KB)
│   │   └── sessionInfo_HSP14.txt  (4.0 KB)
│   ├── logs/
│   │   └── .gitkeep  (0.0 B)
│   ├── objects/
│   │   └── .gitkeep  (0.0 B)
│   ├── qc/
│   │   └── .gitkeep  (0.0 B)
│   └── tables/
│       ├── HSP_GTEx_Extension/
│       │   ├── README.md  (3.1 KB)
│       │   ├── toil_hsp_gene_contrasts.tsv  (717.0 KB)
│       │   ├── toil_hsp_provenance.txt  (16.2 KB)
│       │   ├── toil_hsp_qc.tsv  (1.5 KB)
│       │   ├── toil_hsp_score_contrasts.tsv  (23.0 KB)
│       │   └── toil_hsp_scores_by_sample.tsv  (744.2 KB)
│       ├── HSP_GTEx_THCA_LIHC/
│       │   ├── README.md  (4.0 KB)
│       │   ├── toil_hsp_gene_contrasts.tsv  (149.1 KB)
│       │   ├── toil_hsp_provenance.txt  (1.6 KB)
│       │   ├── toil_hsp_qc.tsv  (341.0 B)
│       │   ├── toil_hsp_score_contrasts.tsv  (4.9 KB)
│       │   ├── toil_hsp_scores_by_sample.tsv  (157.5 KB)
│       │   └── toil_score_sex_sensitivity.tsv  (1.9 KB)
│       ├── HSP_Paired_TCGA/
│       │   ├── HALLMARK_UNFOLDED_PROTEIN_RESPONSE.gmt  (816.0 B)
│       │   ├── README.md  (6.1 KB)
│       │   ├── tcga_de_HSP.tsv  (428.0 KB)
│       │   ├── tcga_file_sample_manifest.tsv  (3.9 MB)
│       │   ├── tcga_model_provenance.txt  (1.8 KB)
│       │   ├── tcga_paired_cohort_inventory.tsv  (1.1 KB)
│       │   ├── tcga_run_qc.tsv  (3.5 KB)
│       │   ├── tcga_score_paired_tests.tsv  (8.1 KB)
│       │   ├── tcga_score_samples.tsv  (144.8 KB)
│       │   └── tcga_score_sensitivity.tsv  (9.2 KB)
│       ├── .gitkeep  (0.0 B)
│       ├── HSP05_family_effects.tsv  (8.5 KB)
│       ├── HSP05_group_means.tsv  (1.4 KB)
│       ├── HSP06_control_concordance.tsv  (553.0 B)
│       ├── HSP06_lfc_by_control.tsv  (119.0 KB)
│       ├── HSP06_purity_sensitivity.tsv  (3.1 KB)
│       ├── HSP07_critical_coverage.tsv  (299.0 B)
│       ├── HSP07_sensitivity_support.tsv  (148.4 KB)
│       ├── HSP07_T1_HSP_DE_long.tsv  (471.0 KB)
│       ├── HSP07_T2_log2FC_wide.tsv  (32.5 KB)
│       ├── HSP07_T3_BH_wide.tsv  (34.5 KB)
│       ├── HSP07_T4_cancer_summary.tsv  (789.0 B)
│       ├── HSP07_T5_gene_summary.tsv  (10.1 KB)
│       ├── HSP07_T6_family_by_cancer.tsv  (8.3 KB)
│       ├── HSP07_T7_threshold_grid.tsv  (51.8 KB)
│       ├── HSP07_tables.xlsx  (372.1 KB)
│       ├── HSP08_clinical_provenance.tsv  (176.0 B)
│       ├── HSP08_cox_score.tsv  (3.7 KB)
│       ├── HSP08_critical_cox.tsv  (37.9 KB)
│       ├── HSP08_critical_pooled.tsv  (3.3 KB)
│       ├── HSP08_leave_one_out.tsv  (2.8 KB)
│       ├── HSP08_patient_data.tsv  (449.2 KB)
│       ├── HSP08_pooled.tsv  (475.0 B)
│       ├── HSP08_QC.tsv  (580.0 B)
│       ├── HSP09_adjusted_by_cancer.tsv  (1.1 KB)
│       ├── HSP09_period_HR.tsv  (2.2 KB)
│       ├── HSP09_pooled.tsv  (324.0 B)
│       ├── HSP09_QC.tsv  (382.0 B)
│       ├── HSP09_rmst_by_cancer.tsv  (1.4 KB)
│       ├── HSP09_rmst_patient_data.tsv  (449.2 KB)
│       ├── HSP09_rmst_results.xlsx  (294.4 KB)
│       ├── HSP10_correlations_by_cancer.tsv  (128.2 KB)
│       ├── HSP10_pooled_correlations.tsv  (82.8 KB)
│       ├── HSP10_signature_coverage.tsv  (1.1 KB)
│       ├── HSP10_signature_provenance.tsv  (89.0 B)
│       ├── HSP10_signature_scores.tsv  (649.7 KB)
│       ├── README.md  (3.1 KB)
│       ├── toil_hsp_gene_contrasts.tsv  (717.0 KB)
│       ├── toil_hsp_provenance.txt  (16.2 KB)
│       ├── toil_hsp_qc.tsv  (1.5 KB)
│       ├── toil_hsp_score_contrasts.tsv  (23.0 KB)
│       └── toil_hsp_scores_by_sample.tsv  (744.2 KB)
├── scripts/
│   ├── archive/
│   │   ├── HSP05_heatmap_hsp_score.R  (6.0 KB)
│   │   ├── HSP06_control_sensitivity.R  (8.1 KB)
│   │   ├── HSP07_volcano_tables.R  (11.1 KB)
│   │   ├── HSP08_survival.R  (13.1 KB)
│   │   ├── HSP09_rmst_timevarying.R  (11.1 KB)
│   │   └── HSP10_hsp_tme_rho_axis.R  (9.0 KB)
│   ├── utils/
│   │   ├── .gitkeep  (0.0 B)
│   │   ├── hsp_followup.R  (2.5 KB)
│   │   ├── hsp_paired_input.R  (3.6 KB)
│   │   └── hsp_tumor_inputs.R  (1.2 KB)
│   ├── .gitkeep  (0.0 B)
│   ├── A04_HSP_TCGA_manifest.py  (6.7 KB)
│   ├── A07_HSP_Toil_extract.py  (6.1 KB)
│   ├── A08_HSP_Toil_split.py  (1.4 KB)
│   ├── B09_build_HSP_panel.R  (13.0 KB)
│   ├── B10_HSP_paired_TCGA.R  (7.2 KB)
│   ├── B11_HSP_score_sensitivity.R  (1.6 KB)
│   ├── B12_HSP_Toil_GTEx.R  (6.5 KB)
│   ├── B13_HSP_GTEx_sex_sensitivity.R  (1.4 KB)
│   ├── B14_HSP_Toil_extension.R  (1.4 KB)
│   ├── B15_HSP_plot_helpers.R  (2.7 KB)
│   ├── B16_HSP_plot_paired_TCGA.R  (5.0 KB)
│   ├── B17_HSP_plot_Toil_GTEx.R  (7.7 KB)
│   ├── HSP05_heatmap_hsp_score.R  (2.1 KB)
│   ├── HSP06_control_sensitivity.R  (2.8 KB)
│   ├── HSP07_volcano_tables.R  (4.4 KB)
│   ├── HSP08_survival.R  (6.1 KB)
│   ├── HSP09_rmst_timevarying.R  (4.5 KB)
│   ├── HSP10_hsp_tme_rho_axis.R  (3.7 KB)
│   ├── HSP11_chaperome_network.R  (9.9 KB)
│   ├── HSP12_manuscript_assets.py  (3.7 KB)
│   ├── HSP13_full.R  (6.0 KB)
│   ├── HSP13_gene_coexpression_topology.R  (14.7 KB)
│   ├── HSP14_pca_hsp.R  (14.0 KB)
│   ├── HSP15_render_manuscript_figure5.py  (10.3 KB)
│   ├── HSP16_render_manuscript_figures1_4.py  (16.7 KB)
│   ├── HSP17_render_supplement_survival.py  (5.2 KB)
│   ├── HSP18_render_supplement_tme.py  (4.2 KB)
│   ├── HSP19_render_supplement_print.py  (18.0 KB)
│   ├── HSP20_project_tree.R  (5.6 KB)
│   ├── HSP21_cgga_download.R  (3.5 KB)
│   ├── HSP22_cgga_harmonize_scores.R  (6.3 KB)
│   ├── HSP23_cgga_contrasts_survival.R  (5.3 KB)
│   ├── HSP24_cgga_proteome_link.R  (3.8 KB)
│   ├── HSP25_cgga_vs_tcga.r  (9.7 KB)
│   ├── HSP26_render_cgga_figure_S11.py  (17.6 KB)
│   ├── HSP26_render_cgga_figure_S9.py  (17.5 KB)
│   └── HSP29_render_graphical_abstract.py  (6.6 KB)
├── .gitignore  (620.0 B)
├── 00_config.R  (788.0 B)
├── LICENSE  (1.0 KB)
├── PanCancer-HSP.Rproj  (190.0 B)
├── README_citation_section.md  (7.2 KB)
├── README.md  (88.0 KB)
├── setup_project.R  (20.0 KB)
└── update_readme_citations.py  (914.0 B)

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
| `HSP21_cgga_download.R` | CGGA RNA-seq download, QC and paired manifest | done |
| `HSP22_cgga_harmonize_scores.R` | Harmonize CGGA gene universe with TCGA panel; compute rank scores | done |
| `HSP23_cgga_contrasts_survival.R` | CGGA E1–E3: Hodges-Lehmann contrasts, Cox survival (IDH/grade strata) | done |
| `HSP24_cgga_proteome_link.R` | CGGA E4: RNA–protein–phospho descriptive link (CCell_4083) | done |
| `HSP25_cgga_vs_tcga.r` | CGGA vs TCGA sign-concordance table (requires committed CGGA_SAP.md) | done |
| `HSP26_render_cgga_figure_S9.py` | Render supplementary figure S9 (CGGA score/coordination overview) | done |
| `HSP26_render_cgga_figure_S11.py` | Render supplementary figure S11 (CGGA concordance with TCGA) | done |
| `HSP29_render_graphical_abstract.py` | Graphical abstract figure | done |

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
| CGGA mRNAseq_693, mRNAseq_325, non-glioma controls and CCell_4083 | Non-confirmatory external consistency check in glioma | [File URLs, dates and MD5 checksums](manuscript/tables/cgga_provenance.tsv); raw inputs are not tracked |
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

Last updated 2026-12-14. **Manuscript submitted.** Code and aggregated tables are archived on Zenodo: [https://zenodo.org/records/25163976](https://zenodo.org/records/25163976). The submission package is in [`manuscript/submission/`](manuscript/submission/).

- [x] Panel v0.1 and paired TCGA analysis (15 primary and 2 exploratory cohorts)
- [x] Toil/GTEx pilot and extension (12 references, including GBM Cortex and BA9)
- [x] Purity, survival, RMST, microenvironment pilot and family-level network
- [x] Three-cohort exploratory topology and PCA pilot (`HSP13`, `HSP14`) with CPE sensitivity
- [x] Full 12-cohort exploratory run and supplementary reporting ([HSP13/HSP14 methods](docs/methods/hsp13_14_full_protocol.md); outputs in `results/HSP13_full/` and `results/HSP14_full/`)
- [x] Non-confirmatory CGGA consistency check ([analysis plan](manuscript/submission/CGGA_SAP.md); [Fig. S9](manuscript/data/FigureS9_CGGA.pdf) · [source data](manuscript/tables/FigureS9_source_data.tsv) · [renderer](scripts/HSP26_render_cgga_figure_S9.py); [Fig. S11](manuscript/data/FigureS11_CGGA.pdf) · [source data](manuscript/tables/FigureS11_CGGA_source_data.tsv) · [renderer](scripts/HSP26_render_cgga_figure_S11.py))
- [x] Manuscript submitted; code archived at Zenodo ([doi:10.5281/zenodo.25163976](https://zenodo.org/records/25163976))
- [ ] Post-review revisions and camera-ready release (tag and final data-availability statement)
- [ ] Independent glioma studies with suitable comparators and cell-type-resolved follow-up

## Citation, license, and references

### Cite this repository

If you use this code or data, please cite the manuscript (citation to be updated after journal assignment) and the archived codebase:

Bobkov D, Shevtsov M. (2026). PanCancer-HSP: code and aggregate results for chaperone transcriptional coordination in paired human tumors (version 1.0.0) [software]. Zenodo. https://doi.org/10.5281/zenodo.25163976

Machine-readable metadata are in `CITATION.cff`.

### Data sources

| Resource | Reference |
|---|---|
| GDC STAR counts (TCGA, GENCODE v36) | NCI Genomic Data Commons. mRNA analysis pipeline. [GDC documentation](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/) |
| GTEx v8 | GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* 2020;369:1318-1330. [doi:10.1126/science.aaz1776](https://doi.org/10.1126/science.aaz1776) |
| UCSC Xena Toil (RSEM TPM, 2016-09-03) | Vivian J et al. Toil enables reproducible, open source, big biomedical data analyses. *Nat Biotechnol* 2017;35:314-316. [doi:10.1038/nbt.3772](https://doi.org/10.1038/nbt.3772) |
| TCGA clinical (TCGA-CDR) | Liu J et al. An integrated TCGA pan-cancer clinical data resource to drive high-quality survival outcome analytics. *Cell* 2018;173:400-416.e11. [doi:10.1016/j.cell.2018.02.052](https://doi.org/10.1016/j.cell.2018.02.052) |
| Tumor purity (CPE) | Aran D, Sirota M, Butte AJ. Systematic pan-cancer analysis of tumour purity. *Nat Commun* 2015;6:8971. [doi:10.1038/ncomms9971](https://doi.org/10.1038/ncomms9971) |
| CGGA mRNAseq_693, mRNAseq_325 | Zhao Z et al. Chinese Glioma Genome Atlas (CGGA): a comprehensive resource with functional genomic data from Chinese glioma patients. *Genomics Proteomics Bioinformatics* 2021;19:1-12. [doi:10.1016/j.gpb.2020.10.005](https://doi.org/10.1016/j.gpb.2020.10.005) |
| CGGA clinical data | Zhang K et al. Clinical management and survival outcomes of patients with different molecular subtypes of diffuse gliomas in China (2011-2017): a multicenter retrospective study from CGGA. *Cancer Biol Med* 2022;19:1460-1476. [doi:10.20892/j.issn.2095-3941.2022.0469](https://doi.org/10.20892/j.issn.2095-3941.2022.0469) |
| CCell_4083 multi-omic data (proteomics) | Tang J et al. Protein-based classification reveals an immune-hot subtype in IDH mutant astrocytoma with worse prognosis. *Cancer Cell* 2025;43:2136-2155.e14. [doi:10.1016/j.ccell.2025.08.006](https://doi.org/10.1016/j.ccell.2025.08.006) |

### Statistical methods

| Method | Reference |
|---|---|
| TMM normalization | Robinson MD, Oshlack A. A scaling normalization method for differential expression analysis of RNA-seq data. *Genome Biol* 2010;11:R25. [doi:10.1186/gb-2010-11-3-r25](https://doi.org/10.1186/gb-2010-11-3-r25) |
| voom precision weights | Law CW et al. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biol* 2014;15:R29. [doi:10.1186/gb-2014-15-2-r29](https://doi.org/10.1186/gb-2014-15-2-r29) |
| limma empirical Bayes | Ritchie ME et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Res* 2015;43:e47. [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007) |
| Benjamini-Hochberg FDR | Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc B* 1995;57:289-300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x) |
| Cox PH diagnostics (Schoenfeld) | Grambsch PM, Therneau TM. Proportional hazards tests and diagnostics based on weighted residuals. *Biometrika* 1994;81:515-526. [doi:10.1093/biomet/81.3.515](https://doi.org/10.1093/biomet/81.3.515) |
| REML meta-analysis, Knapp-Hartung | Viechtbauer W. Conducting meta-analyses in R with the metafor package. *J Stat Softw* 2010;36:1-48. [doi:10.18637/jss.v036.i03](https://doi.org/10.18637/jss.v036.i03) |
| DerSimonian-Laird (CGGA pooling) | DerSimonian R, Laird N. Meta-analysis in clinical trials. *Control Clin Trials* 1986;7:177-188. [doi:10.1016/0197-2456(86)90046-2](https://doi.org/10.1016/0197-2456(86)90046-2) |
| RMST | Royston P, Parmar MKB. Restricted mean survival time: an alternative to the hazard ratio for the design and analysis of randomized trials with a time-to-event outcome. *BMC Med Res Methodol* 2013;13:152. [doi:10.1186/1471-2288-13-152](https://doi.org/10.1186/1471-2288-13-152) |
| ssGSEA / GSVA | Haenzelmann S, Castelo R, Guinney J. GSVA: gene set variation analysis for microarray and RNA-seq data. *BMC Bioinformatics* 2013;14:7. [doi:10.1186/1471-2105-14-7](https://doi.org/10.1186/1471-2105-14-7); Barbie DA et al. Systematic RNA interference reveals that oncogenic KRAS-driven cancers require TBK1. *Nature* 2009;462:108-112. [doi:10.1038/nature08460](https://doi.org/10.1038/nature08460) |

### Gene sets and annotations

| Resource | Reference |
|---|---|
| MSigDB Hallmark (ER/UPR score) | Liberzon A et al. The Molecular Signatures Database Hallmark gene set collection. *Cell Syst* 2015;1:417-425. [doi:10.1016/j.cels.2015.12.004](https://doi.org/10.1016/j.cels.2015.12.004) |
| Reactome, HSF1-dependent transcription | Reactome. HSF1-mediated gene expression (reaction R-HSA-5082356). [reactome.org](https://reactome.org/content/detail/R-HSA-5082356) |
| HGNC gene symbols | HGNC. Complete set of approved human gene symbols and gene groups. [genenames.org/download](https://www.genenames.org/download/) |
| GENCODE v36 | GENCODE Consortium. Human genome annotation, release 36. [gencodegenes.org](https://www.gencodegenes.org/human/release_36.html) |

### Biological context

| Topic | Reference |
|---|---|
| HSF1 transcriptional program in cancer | Mendillo ML et al. HSF1 drives a transcriptional program distinct from heat shock to support highly malignant human cancers. *Cell* 2012;150:549-562. [doi:10.1016/j.cell.2012.06.031](https://doi.org/10.1016/j.cell.2012.06.031) |
| HSF1 as a carcinogenesis modifier | Dai C et al. Heat shock factor 1 is a powerful multifaceted modifier of carcinogenesis. *Cell* 2007;130:1005-1018. [doi:10.1016/j.cell.2007.07.020](https://doi.org/10.1016/j.cell.2007.07.020) |
| ER/UPR mechanisms | Hetz C, Zhang K, Kaufman RJ. Mechanisms, regulation and functions of the unfolded protein response. *Nat Rev Mol Cell Biol* 2020;21:421-438. [doi:10.1038/s41580-020-0250-z](https://doi.org/10.1038/s41580-020-0250-z) |
| Epichaperome | Rodina A et al. The epichaperome is an integrated chaperome network that facilitates tumour survival. *Nature* 2016;538:397-401. [doi:10.1038/nature19807](https://doi.org/10.1038/nature19807) |
| Adjacent tissue transcriptomes | Aran D et al. Comprehensive analysis of normal adjacent to tumor transcriptomes. *Nat Commun* 2017;8:1077. [doi:10.1038/s41467-017-01027-z](https://doi.org/10.1038/s41467-017-01027-z) |
| mHsp70 in brain tumor invasion | Shevtsov M, Bobkov D, Yudintceva N et al. Membrane-bound heat shock protein mHsp70 is required for migration and invasion of brain tumors. *Cancer Res Commun* 2024;4:2025-2044. [doi:10.1158/2767-9764.CRC-24-0094](https://doi.org/10.1158/2767-9764.CRC-24-0094) |

### License and contact

Code is released under the MIT License. Manuscript text and figures are copyright of the authors.

Maintainer: Dan Bobkov ([@Dan609](https://github.com/Dan609)).
