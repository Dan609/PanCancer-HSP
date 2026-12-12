# Pre-submission audit: "Chaperone transcriptional coordination and proteostasis responses in paired human tumors"

Audit date: 12 December 2026. Materials: attached `PanCancer_HSP_manuscript.pdf` and `.tex` (main file only). The supplement `.tex` inputs (`supplement/pancancer_hsp_appendix.tex`, `pancancer_hsp_exploratory.tex`, `faq_coauthors.tex`) and `data/` figures were not attached, so I could not compile the manuscript. Supplement checks are based on the PDF.

Labels used throughout: **MS** = the manuscript says; **LIT** = the literature says (with link); **INF** = my inference; **UNVERIFIED** = could not confirm, with the reason given.

---

## Executive summary

1. **Verdict: Not ready.** The science looks mostly sound and carefully hedged. The draft, however, is still a working version: the Introduction appears twice, there are about 20 visible placeholders (`[TBD]`, `[confirm]`, `[cite …]`, `Appendix ??`), the declarations are empty, the Zenodo DOI is missing, and the internal FAQ and cover letter still print in the PDF.
2. **The repository is not accessible.** https://github.com/Dan609/PanCancer-HSP returns 404 both anonymously and to an authenticated GitHub client. It does not appear among Dan609's public repositories. The README/title match, renv.lock, LICENSE, seeds and checksums are UNVERIFIED.
3. **Claims and evidence.** Most claims are appropriately hedged (RNA, not protein; association, not causation). The main overstatement is the adjusted pooled Cox HR of 1.10 (1.01–1.21) in the Abstract and Conclusions: it is reported without saying that 7 of 9 adjusted leave-one-cancer-out intervals include 1. The CPE "12 cohorts" statement also has an unclear denominator.
4. **Numbers.** Most numbers are internally consistent (668/699/685/715, 37 calls, 108 panel entries, Table S6, bridge counts). I found about 12 inconsistencies or ambiguities, the clearest being a bootstrap point estimate outside its own CI (LUAD, Table S11) and "351" vs an expected 405 TME estimates.
5. **References.** All 34 DOIs resolve on Crossref with matching titles. There are about 10 metadata errors or omissions (Zhang 2020 has a wrong author and is missing volume/pages; Liu 2021 is a Letter; the Jaeger key year is wrong; several entries lack pages). Aran 2015 has a published Correction. Roychowdhury 2024 is in the bibliography but never cited. No retractions were found.
6. **Novelty.** The novelty sentence omits two directly overlapping studies: Hadizadeh Esfahani et al., PLoS Comput Biol 2018 (a chaperome atlas across 22 TCGA cancers, tumor vs normal), and Yang et al., iMetaOmics 2026 (a pan-cancer UPR score with GTEx and matched adjacent tissue). It also misses that Zhang 2020 already used paired normals. The sentence needs to be narrowed (proposed wording in Task 5).
7. **Journal fit.** Best fit: NAR Genomics and Bioinformatics, which explicitly accepts in silico re-analysis of public data. Next are CSBJ and Cell Stress and Chaperones. iScience is possible but needs a 150-word Summary, STAR Methods and a Key Resources Table. NAR Cancer is a poor fit as a Standard Article, because it discourages in silico public-data correlative and prognostic studies without experimental validation.

---

## Severity-ranked issue table

| ID | Severity | Location | Problem | Evidence (quote or source) | Suggested fix |
|---|---|---|---|---|---|
| B1 | Blocker | Introduction (tex ~l.170–200) | The Introduction is written twice: 8 paragraphs, i.e. two versions of each of 4 paragraphs. One sentence is duplicated word for word within a single paragraph. | MS: "Bulk RNA-seq cannot test that physical model…" appears twice (tex l.191). The first novelty sentence carries `\tbd{verify against full texts}`; the second version does not. | Keep one version of each paragraph and delete the other. Re-read the result for flow. |
| B2 | Blocker | Throughout | About 20 visible placeholders. | MS: "[confirm index definitions against Methods]" (4.2); "[cite primary experimental work on epichaperomes]" (4.2); "[verify wording against the paper]" (4.2, Shevtsov 2026b); "[confirm against Results]" (4.3); "[state the leave-one-cancer-out result and pooled RMST…]" and "[confirm]" for LGG PH (4.4); "Appendix ??" (unresolved `\ref`); Zenodo DOI/tag/hash/entry point/renv.lock; Funding; Ethics "to be confirmed"; Author contributions "To be confirmed"; final appendix `\tbd{entry points and run order; repository DOI}`. | Resolve each one. Add a build check that fails if `\tbd`, `[confirm`, `[cite` or `??` remain in the PDF text. |
| B3 | Blocker | Front matter / build | Internal material prints in the PDF: the Russian FAQ and the cover letter (PDF pp. ~50–57). Draft marker "Research article draft v.0.xx" and a build counter are present. | MS toggles `showfaq` and `showcover` are true. | Set both to false and remove the draft marker. Submit the cover letter as a separate file. |
| B4 | Blocker | Data and code availability | The repository is inaccessible, and no archived version exists. | `gh` returns 404 for Dan609/PanCancer-HSP; no such repo in the public list for Dan609. MS: Zenodo DOI is a placeholder. | Make the repo public (or give reviewers access). Mint a Zenodo DOI for a tagged release and cite the DOI, tag and commit hash. |
| B5 | Blocker | Declarations | Funding, author contributions (CRediT), ethics/consent statement and AI-use disclosure are all empty. | MS: "`\tbd{AI-assistance disclosure per journal policy.}`"; "Ethics: … to be confirmed". | Complete all of them (see Task 7). |
| M1 | Major | Abstract, Conclusions, pipeline figure | The adjusted Cox result is presented without its fragility. | MS (Results): "Seven of nine adjusted leave-one-cancer-out intervals included 1." The Abstract and Conclusions report only HR 1.10 (1.01–1.21). | Put the leave-one-cancer-out result next to the HR wherever the HR appears, and call it "fragile" or "exploratory". |
| M2 | Major | Introduction, novelty sentence | Overlapping prior work is missing, and the description of Zhang 2020 is inaccurate. | LIT: [Hadizadeh Esfahani et al. 2018, PLoS Comput Biol](https://pmc.ncbi.nlm.nih.gov/articles/PMC5766242/) covers 332 chaperome genes in 22 TCGA solid cancers vs normal. [Yang et al. 2026, iMetaOmics](https://pmc.ncbi.nlm.nih.gov/articles/PMC13674402/) reports a UPR score across 33 tumors, 28 GTEx normals and matched adjacent tissue in 14 TCGA cancers. [Zhang et al. 2020](https://doi.org/10.1186/s13073-020-00795-6) used paired normal tissue for differential expression. | Cite these papers and narrow the novelty sentence (Task 5). |
| M3 | Major | Abstract; Results 3.x (CPE) | The denominator of the purity sensitivity analysis is unclear, and "direction retained" means little for cohorts whose overall effect is near zero. | MS: "For the 12 cohorts with enough high-purity pairs…" and "628 of 685 modeled pairs" (the 685 includes exploratory cohorts; STAD has no CPE values, per Appendix C). Overall effects near zero: KICH +0.001, COAD +0.004, KIRP −0.008. | State "12 of N cohorts" with N defined. Report agreement only for cohorts with a non-null overall effect, or report effect-size ratios. |
| M4 | Major | 4.2, Methods, network | The notation contradicts Methods. | MS 4.2: r_{c,a,f,g} "between gene g and family f"; Methods defines family–family correlations. | Make the index definitions identical, then remove the placeholder. |
| M5 | Major | Statistics: bootstrap (Table S11) | The point estimate lies outside its percentile CI, which indicates bootstrap bias or a reporting error. | MS Table S11: LUAD dPC1 0.126, CI [0.140, 0.226]; KICH 0.217 [0.216, …] and LUSC 0.139 [0.137, …] sit at the CI edge. | Check the code. Use bias-corrected (BCa) or basic intervals, or report the bootstrap median and state the bias. |
| M6 | Major | Statistics: multiplicity | There are many separate BH families and no account of the overall error rate. | MS families: primary 1,488; 45; 12; 66; three network families; CPE; Cox; RMST; TME. | Add a table of all hypothesis families with family sizes, and state which family is confirmatory. Report results that survive across families or under a hierarchical correction. |
| M7 | Major | Statistics: dependence | Tests reuse the same samples, so they are not independent. | MS: the same tumors are compared with GTEx Cortex/BA9 and with COAD sigmoid/transverse colon; the HSF1 set is a subset of the HSP panel; the Hallmark UPR set overlaps the panel (e.g., HSPA5). | Report gene-set overlaps. Treat duplicate GTEx reference comparisons as sensitivity analyses, not independent evidence. Do not count agreement between overlapping scores as replication. |
| M8 | Major | Statistics: compositional scores | Rank scores computed within a sample share a sum constraint, so family scores are built to be negatively dependent. This affects the network (family–family) correlations. | INF, from the MS Methods rank-score definition. | Add a null (permute gene labels within a sample or across families) to show that the network results exceed the dependence induced by the score construction. |
| M9 | Major | Survival / REMARK | The survival analysis pools 12 Toil cohorts, three of which (GBM, LGG, PAAD) are not paired cohorts. The events-per-parameter statement is vague. KM curves use a median split. Proportional-hazards checks are pending. A funnel test with k=10 is underpowered. | MS: "approximately ten events per fitted parameter"; LGG PH "[confirm]". | Report exact events and parameters per model and PH diagnostics (Schoenfeld). Treat the median split as illustration only. Drop or caveat the funnel test. Add a REMARK checklist ([McShane et al. 2005](https://www.nature.com/articles/6602678)). |
| M10 | Major | Competing interests / framing | The network hypothesis comes from a co-author's own theory papers (Shevtsov 2026, 2026b). The MS acknowledges this, but the hypothesis was not preregistered, and the analysis plan was fixed only after the BRCA/KIRC/LUAD pilot. | MS Appendix C: plan "fixed after examining BRCA, KIRC, LUAD pilot". | Keep the disclosure. Label the network test as post hoc (pilot-informed) and report the pilot cohorts separately from the held-out cohorts. |
| M11 | Major | Methods: software | Package versions, the R version and some method citations are missing. | MS: no versions for limma/edgeR/TCGAbiolinks/GSVA/survRM2/metafor. survRM2 is not cited (only Royston 2013). | Add a software table (versions and renv.lock). Cite survRM2 and the Uno/Tian RMST method papers. |
| M12 | Major | Abstract length | The Abstract is about 329 words by my count from the `.tex` and is structured. | iScience allows ≤150 words; NAR Cancer and NARGAB allow ≤200 words in one paragraph (Task 8). | Shorten it for the target journal. |
| m1 | Minor | Table and figure numbering | The main text has no Table 1 (Tables 2 and 3 only), and the supplement has no Table S9. INF: captionless longtables (glossary, companion block) are using up the table counter. | PDF. | Use `\caption*` or reset the counter. |
| m2 | Minor | Table S11 label | The caption prints twice across PDF pp. 45–46. A duplicate `tab:hsp14full` label is suspected; UNVERIFIED because the supplement source was not attached. | PDF pp. 45–46. | Use `\caption` and `\caption*{(continued)}` with `\endfirsthead`/`\endhead`. |
| m3 | Minor | Call-out order | Supplementary figures are cited out of order (e.g., Fig. S7 before S3). | PDF. | Renumber in order of first citation. |
| m4 | Minor | Figure 3 caption | The caption says "ten primary tumor projects", but GBM, LGG and PAAD are not primary paired cohorts. | MS Fig. 3 caption vs the Table S1 definitions. | Reword (e.g., "ten tumor projects with GTEx references"). |
| m5 | Minor | Glossary | Names are inconsistent: HSPH is "HSP110" in the glossary but "HSP110/GRP170" in Fig. 5. | MS. | Harmonize. |
| m6 | Minor | Wilcoxon vs t | MS: "identical totals do not imply identical calls", but the overlap of calls is not reported. | MS. | Report the concordance (how many calls agree and which differ). |
| m7 | Minor | Web references | GENCODE, HGNC, GDC and XenaToil have no access dates or versions. | MS bibliography. | Add versions and access dates. Xena metadata I verified: 2016-09-03, log2(tpm+0.001), GENCODE v23 ([Xena JSON](https://toil.xenahubs.net/download/TcgaTargetGtex_rsem_gene_tpm.json)). |
| m8 | Minor | Welch tests on log2(TPM+0.001) | The pseudocount 0.001 strongly inflates the effect of zeros on the log scale. Tumor-vs-GTEx contrasts are also confounded by source and batch. | INF. | Add a sensitivity analysis with pseudocount 1, or use a rank-based test. Keep the "reference-dependence" framing. |
| m9 | Minor | Coverage of 108×15 | 108×15 = 1,620 possible tests, but 1,488 were tested. The 132 untested gene–cohort combinations (90 from six genes untested everywhere plus 42 partially untested) are not explained. | INF from MS counts. | State the filtering rule and the 132 untested combinations. |
| m10 | Minor | FAQ consistency | The FAQ says RMST suits crossing curves "e.g., in LGG", but no LGG crossing is shown. | MS FAQ. | Delete, or show the curves (the FAQ is internal anyway). |
| m11 | Minor | Language | Some phrases are vague (e.g., "approximately ten events per parameter"), and "Sections 4.1–4.4" appears where 4.1–4.5 exist. | MS. | Edit. |

---

## Task 1. Claim–evidence audit

| Location | Claim (MS) | Assessment |
|---|---|---|
| Abstract | Paired designs separate tumor changes from reference effects, and adjacent vs GTEx tissue changes the conclusions. | Supported by Fig. 3 and the Table S8 bridge (7/9, 9/9, 9/9). OK. |
| Abstract / Conclusions | HSF1-response score decreased in 12 cohorts and increased in LIHC. | The numbers match the tables. The wording "HSF1-response" (not "HSF1 activity") is correct, so keep it. LIT: [Mendillo et al. 2012](https://doi.org/10.1016/j.cell.2012.06.031) shows the cancer HSF1 program is distinct from heat shock, so a heat-shock-inducible gene set (Reactome R-HSA-5096380, [verified](https://reactome.org/content/detail/R-HSA-5082356)) is not a measure of the cancer HSF1 program. The Discussion should say this explicitly. |
| Abstract / Conclusions | HR 1.10 (1.01–1.21) | Overstated by omission (M1). |
| Intro, novelty | "first…" type statement | Too broad (M2, Task 5). |
| Disc. 4.1 | Lower HSF1-response in tumors vs adjacent tissue | Interpretation is OK if framed as relative to adjacent tissue. LIT: [Donnelly et al. 2014](https://www.embopress.org/doi/full/10.15252/embj.201488648) supports an impaired HSF1/HSP90-dependent heat-shock response in a specific context. Citing it as general support for low HSF1 output in tumors is INF. |
| Disc. 4.2, epichaperome | Bulk mRNA cannot detect epichaperome assembly. | Correct, and the placeholder can be resolved with sources already in the bibliography. LIT: [Rodina et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5283383/) found the rewiring "only modestly affected total chaperome levels". [Roychowdhury et al. 2024](https://www.nature.com/articles/s41467-024-53178-5) report that HSP90 Ser226/Ser255 phosphorylation drives assembly without notable change in protein levels. Cite both and remove the placeholder. |
| Disc. 4.2, transport theory | Shevtsov 2026b "describes chaperone organization with Poisson–Boltzmann and Nernst–Planck formulations". | LIT: [Shevtsov 2026b](https://www.frontiersin.org/journals/cell-and-developmental-biology/articles/10.3389/fcell.2026.2014464/full) uses Poisson–Boltzmann and Poisson–Nernst–Planck and calls the application "a theoretical hypothesis requiring experimental validation". The [Shevtsov 2026 CSC abstract](https://pubmed.ncbi.nlm.nih.gov/42679927/) combines Poisson–Boltzmann, Nernst–Planck, percolation theory and graph theory. The "lacks direct experimental validation" wording for the 2026 CSC paper is UNVERIFIED (full text not retrievable). Fix: change "describes" to "proposes, as a hypothesis,". State that the bulk-RNA network test can neither confirm nor refute transport physics, which the MS already partly says. |
| Disc. 4.3, HSPB6/HSPB7/DNAJB4 | Recurrent decreases; the MS avoids calling them "tumor suppressors". | Good, keep it. LIT supports "reported tumor-suppressive roles" with citations: HSPB7 in RCC ([Lin et al. 2014](https://pubmed.ncbi.nlm.nih.gov/24585183/)); HSPB7/SRARP ([Naderi 2018](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5928383)); HSPB6 review ([Wu et al. 2023](https://pubmed.ncbi.nlm.nih.gov/37844714/)); DNAJB4/HLJ1 ([Tsai et al. 2006, JNCI 98:825–838](https://doi.org/10.1093/jnci/djj229)). INF: decreases in HSPB6/HSPB7 may partly reflect loss of smooth-muscle or stromal content. The CPE/TME adjustment addresses this only partly. A primary source for HSPB6 smooth-muscle expression is UNVERIFIED. |
| Disc. 4.4, prognosis | Exploratory associations | Wording is OK apart from M1 and the placeholders. RMST: [Royston & Parmar 2013](https://bmcmedresmethodol.biomedcentral.com/articles/10.1186/1471-2288-13-152) supports the RMST concept in trials. It is not a citation for survRM2 or for observational dichotomized groups. |
| Disc. 4.5 / Limitations | RNA ≠ protein; no causation | Good. |
| Methods, purity | CPE from Aran 2015 | LIT: the [Aran 2015 Correction](https://www.nature.com/articles/ncomms10707) states that H&E-based estimates had been mislabeled as IHC. Cite the correction. |
| Methods, GTEx | Shemesh 2021 healthy-tissue chaperome | Correct. LIT ([Shemesh et al. 2021](https://www.nature.com/articles/s41467-021-22369-9)): 194 chaperones, 29 tissues, donors restricted to sudden traumatic death. |
| Methods, references | Postmortem RNA degradation in GTEx | Partly supported. LIT ([Sorokin et al. 2023, CSBJ](https://doi.org/10.1016/j.csbj.2023.07.040)): degradation was shown in a macaque lung time course, not in human liver. Narrow the wording. |

Words such as "demonstrate", "confirm" or "establish": there are few in the results claims. The main risk is the duplicated Introduction, where one version is more assertive than the other. Keep the more hedged version.

---

## Task 2. Number-mismatch table

| # | Location(s) | Value A | Value B | Issue |
|---|---|---|---|---|
| N1 | Abstract / Conclusions vs Results (Cox LOO) | HR 1.10 (1.01–1.21) | "7 of 9 adjusted LOO intervals include 1" | Fragility not reported (M1). |
| N2 | Abstract "12 cohorts" vs Results "628 of 685 modeled pairs" | 12 cohorts | 685 pairs include exploratory cohorts; STAD has no CPE values | Denominator undefined (M3). |
| N3 | Table S11, LUAD dPC1 | 0.126 | CI [0.140, 0.226] | Estimate outside its CI (M5). |
| N4 | Table S11, KICH / LUSC | 0.217 / 0.139 | lower CI bounds 0.216 / 0.137 | Estimates sit at the CI edge; check the code. |
| N5 | TME results | "351 pooled estimates" | Expected 135 × 3 models = 405 | Unexplained. |
| N6 | TME results | "231/405" for all-sample | "231/405" for CPE-complete | The values are identical, which looks like a copy error; verify. |
| N7 | Primary tests | 1,488 tested | 108 × 15 = 1,620 | 132 untested combinations not stated (m9). |
| N8 | Table S10, KICH | CI includes 0 | P = 0.001 | Different procedures (bootstrap CI vs test); explain, or use one consistent method. |
| N9 | LOO network, COAD | Implied D_c ≈ −0.29 (from 12×−0.061 − 11×−0.040) | Other cohorts are near −0.06 | Single influential cohort; report it. |
| N10 | Glossary vs Methods | "113-gene" ER/UPR score | "full 113-gene source set before filters" | Say how many genes remain after filtering. |
| N11 | Fig. 3 caption | "ten primary tumor projects" | GBM/LGG/PAAD are not primary paired cohorts | Wording (m4). |
| N12 | Cross-reference | "Sections 4.1–4.4" | Discussion has 4.1–4.5 | Update. |
| N13 | Table numbering | Table 1 missing; Table S9 missing | — | Counter artifact (m1). |

Verified as consistent: Table S1 primary pairs sum to 668; CHOL 8 + READ 9 = 17; 699 − 685 = 14; 715 − 16 = 699; the 12 cohorts with ≥25 pairs sum to 614; HSP calls 3 up (LIHC, LUAD, LUSC) and 7 down; HSF1 12 down plus LIHC up; ER/UPR 14 (THCA excluded); total of 37 paired t calls; 45 = 3 × 15; 12 pilot tests = 2 × 2 × 3; 66 extension tests = (12 + 10) × 3; ER/UPR extension 10/12 matches Table S2; GBM values match Table S2; bridge counts 7/9, 9/9, 9/9 match Table S8; 43 + 13 + 43 + 6 + 3 = 108; Table S6 matches the text (8/6/33; 0/3/13); 210 = 21 × 10 gene-level Cox models.

---

## Task 3. Statistical methods

- **Rank score.** Within-sample ranks are robust to library size. Because they are compositional, family scores are negatively dependent by construction (M8). Mean rank differences are small (around ±0.01–0.1), so state their scale and interpretation.
- **Paired t / Wilcoxon.** Appropriate for paired data. Report concordance between the two (m6).
- **limma-voom with a patient effect.** Appropriate: the patient is a blocking factor. State that the duplicate-correlation approach was not used (or that it was), and give the voom weights and filtering.
- **BH families.** Each family is valid on its own, but there are many families (M6). Declare which family is primary.
- **Welch tests vs GTEx.** These are between-source contrasts, so source and batch are confounded with tissue state. The pseudocount 0.001 is a concern (m8). The "reference dependence" framing is the right interpretation; do not interpret these as tumor biology.
- **Bootstrap and P formula.** With B = 3,999 the smallest attainable P is 1/(B+1) = 0.00025; say so. The centered-shift P approximation should be stated with its assumptions. Percentile intervals show bias (M5).
- **Fisher-z averaging.** z-transforming Spearman correlations is an approximation, and clipping is needed at |r| → 1. Equal weighting with K ≈ 12 cohorts gives low precision; inverse-variance weighting (n − 3) is standard. Correlations across patients within a tissue are confounded by cell composition, so the CPE/TME residualization is essential. Keep it and report it for every cohort.
- **Cox models.** Report events per parameter exactly, PH diagnostics, the stratification (by cancer type?) and handling of tied times (M9).
- **REML + Knapp–Hartung.** Appropriate for k ≈ 10–12. Report τ² and I² with CIs. The funnel/Egger test with k = 10 is uninformative.
- **RMST.** Dichotomizing at the median loses information, so present RMST as a sensitivity analysis beside the continuous Cox model. Cite survRM2 and Uno et al.
- **ssGSEA.** State the GSVA version, the `ssgsea.norm` setting, and that scores are relative within each run (cohort composition affects them).
- **Dependence.** Shared tumors across the GTEx Cortex/BA9 comparisons, shared tumors across the two colon references, the HSF1 ⊂ HSP gene overlap and the UPR ∩ panel overlap all mean that agreeing results are not independent replications (M7).
- **Interpretation errors to avoid.** "No evidence of difference" is not equivalence; give CIs, or an equivalence margin if equivalence is claimed. A retained direction under a near-zero effect is not robustness (M3).

---

## Task 4. Reference verification

All DOIs were checked against Crossref (`https://api.crossref.org/works/<DOI>`). All 34 resolve, and every title matches.

| Key | Status | Correction / note |
|---|---|---|
| Zhang2020 | Mismatch | Authors are "Zhang Z, **Jing J**, Ye Y, et al." (the MS has "Ji J"). Add Genome Med 2020;12:101. [DOI](https://doi.org/10.1186/s13073-020-00795-6) |
| Liu2021 | Mismatch | It is a **Letter**: Liu X, Li K, Wang L, Zhang M, Wang X. Clin Transl Med 2021;11(2):e320. [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC7888541/) |
| Yan2021 | Mismatch (authors) | Yan LR, Shen SX, et al. Fix the author initials and order per Crossref. |
| Chen2021 | Verified; add metadata | 7 authors (Chen F, Fan Y, Cao P, Liu B, Hou J, Zhang B, Tan K). PMID 34239690. No retraction or correction found in PubMed or Crossref (checked because the journal, Hindawi's OMCL, has had mass retractions). |
| Donnelly2014 | Incomplete | Add EMBO J 33(20):2374–2387. [EMBO J](https://www.embopress.org/doi/full/10.15252/embj.201488648) |
| Jaeger (key "2018") | Mismatch | The publication year is 2019, so rename the key. Add volume 3, pages 275–297. |
| Ritchie2015 | Incomplete | Nucleic Acids Res 43(7):e47. |
| Rodina2016 | Incomplete | Nature 538(7625):397–401; last author Chiosis. [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC5283383/) |
| Roychowdhury2024 | **Uncited** | Last author Chu. Cite it in 4.2 or remove it. [Nat Commun](https://www.nature.com/articles/s41467-024-53178-5) |
| Aran2015 | Verified; **has a Correction** | Cite the Correction, [10.1038/ncomms10707](https://www.nature.com/articles/ncomms10707). |
| Aran2017 | Verified | Supports "NAT presents a unique intermediate state". |
| Viechtbauer2010 | Incomplete | J Stat Softw 36(3):1–48. |
| Liu2018 (TCGA-CDR) | Verified | Cell 173(2):400–416.e11. |
| Mendillo2012 | Verified | Supports the claim as used. |
| Shemesh2021 | Verified | Nat Commun 12:2180. |
| Royston2013 | Verified | Supports RMST in general, not survRM2. Add the survRM2 and Uno citations. |
| Sorokin2023 | Verified | CSBJ 21:3964–3986, PMID 37635765. Narrow the wording (Task 1). |
| Shevtsov2024 | Verified | Cancer Res Commun 4(8):2025–2044. |
| Likhomanova2025 | Verified | 175(1):255–265, 14 authors. |
| Fedorov2026 | Verified | Translational Medicine 13(5):493–506, 10 authors. |
| Shevtsov2026 | Verified | Cell Stress Chaperones 31(6):100210, PMID 42679927. |
| Shevtsov2026b | Verified | Front Cell Dev Biol 14:2014464 (published 2026-11-25). |
| Reactome R-HSA-5082356 | Verified | "HSF1-mediated gene expression" is a BlackBoxEvent. The output R-HSA-5096380 contains HSBP1, HSP90AA1, HSP90AB1, HSPA1L, HSPA8, DNAJB1, HSPA1A, HSPA1B, CRYAB and HSPB8, matching the MS. [Reactome](https://reactome.org/content/detail/R-HSA-5082356) |
| UCSC Xena Toil | Verified | Version 2016-09-03, log2(tpm+0.001), GENCODE v23. Add an access date. |
| GENCODE, HGNC, GDC | Incomplete | Add versions and access dates. |
| Remaining DOIs (limma/edgeR/TCGAbiolinks/GSVA/Hallmark/Toil, etc.) | Verified (DOI and title) | No issues found apart from possible page fields; compare each against the Crossref record. |

Statements from the FAQ and Discussion:
- The HSPB7 and DNAJB4/HLJ1 tumor-suppressor literature is verified (links in Task 1).
- HSPB6 anticancer role: review-level support only.
- Rodina 2016 and Roychowdhury 2024: verified.
- Poisson–Boltzmann and Nernst–Planck in the theory papers: verified for both.
- "No direct experimental validation" for Shevtsov 2026: UNVERIFIED.

---

## Task 5. Novelty

- **Zhang 2020 (LIT):** 82 HSPs; TCGA tumor vs paired normal tissue (t test); GTEx coexpression networks in 20 tissues; survival. It had no HSF1/UPR scores and no adjacent-vs-GTEx decomposition.
- **Yan 2021:** 22 HSPs; DESeq2; GSVA including UPR; qPCR validation in STAD and COAD. No GTEx.
- **Liu 2021:** a Letter; 95 HSPs; GEPIA2.
- **Chen 2021:** HSF1 expression, phosphorylation (CPTAC) and immune correlates.
- **Shemesh 2021:** healthy tissues only.
- **Omitted, and important:** [Hadizadeh Esfahani et al. 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5766242/) (chaperome deregulation topologies, 22 TCGA cancers); [Yang et al. 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13674402/) (pan-cancer UPR score with GTEx and matched adjacent tissue).
- **Related HSF1 signatures:** [HSF1 Activity Signature, Cancer Res 2024](https://aacrjournals.org/cancerres/article/84/2/276/733116/); [HSF1-CanSig, Hum Genomics 2017](https://humgenomics.biomedcentral.com/articles/10.1186/s40246-017-0131-5).

**Proposed defensible statement (INF):** "Earlier pan-cancer studies catalogued HSP or chaperome expression and UPR activity in tumors relative to adjacent or GTEx tissue [Zhang 2020; Hadizadeh Esfahani 2018; Yang 2026]. Here we combine within-patient paired testing with three family-balanced proteostasis readouts, decompose the same tumors against adjacent and GTEx references, and test family-level coordination with a paired bootstrap and purity/TME adjustment."

---

## Task 6. Reproducibility and data

| Item | Status |
|---|---|
| Repository | Inaccessible (404). README, title match, LICENSE, renv.lock, seeds, checksums and run order are all UNVERIFIED. |
| Zenodo DOI | Placeholder. |
| Software versions | Missing (M11). |
| Data provenance | GDC open access; Xena Toil version verified. Add the GDC data-release number and file manifest, with checksums. |
| Seeds | The bootstrap uses B = 3,999. Seed values are not stated in the main text. |
| Required by target journals | NARGAB: software on GitHub and archived in Zenodo before acceptance, OSI license ([NARGAB scope](https://academic.oup.com/nargab/pages/scope_and_criteria)). NAR journals: code available and functional at submission ([NARGAB guidelines](https://academic.oup.com/nargab/pages/general-instructions)). |

---

## Task 7. Reporting and ethics

- **REMARK** applies to the survival analyses. Add the checklist ([REMARK](https://www.nature.com/articles/6602678)). Items 2–3 (patients and specimens), the statistical-model items and the "report all analyses" item are currently incomplete.
- **STROBE-like items** for observational analyses: a flow diagram exists (Fig. 1A). Missing-data handling for covariates needs to be stated.
- **Data use:** only open-access TCGA and GTEx data appear to be used. State this, and state that no controlled-access dbGaP data were used. Ethics: "secondary analysis of de-identified public data; no additional approval required" (confirm with the institution).
- **CRediT:** missing. **Funding:** missing. **AI disclosure:** missing. Elsevier journals require a section titled "Declaration of Generative AI and AI-assisted technologies in the writing process" ([CSC guide](https://www.sciencedirect.com/journal/cell-stress-and-chaperones/publish/guide-for-authors)). NAR journals require disclosure in the cover letter and in the Methods or Acknowledgements.
- **Competing interests:** the current text acknowledges M.A.S.'s self-citations and D.B.'s co-authorship of prior work. Add that the network hypothesis derives from co-author theory papers (M10).

---

## Task 8. Journal comparison

Ranked by my judgement of fit. I give no acceptance probabilities.

| Rank | Journal | Type / limits | Data/code policy | APC | Fit notes |
|---|---|---|---|---|---|
| 1 | **NAR Genomics and Bioinformatics** (better-fit option) | Standard article. Abstract ≤200 words, one paragraph, no abbreviations or citations ([guidelines](https://academic.oup.com/nargab/pages/general-instructions)). | GitHub + Zenodo before acceptance; OSI license; data and code accessible at submission ([scope](https://academic.oup.com/nargab/pages/scope_and_criteria)). | UNVERIFIED (the guideline page does not state the research-article APC). | "In silico re-analysis of public datasets" and transcriptomics are explicitly in scope. Standard papers must "establish a novel result". |
| 2 | **Computational and Structural Biotechnology Journal** | Research Article. No strict length limit (recommended ≤25 printed pages); recommended ≤10 figures and 5 tables ([guide](https://www.sciencedirect.com/journal/computational-and-structural-biotechnology-journal/publish/guide-for-authors)). | Data sharing encouraged. | UNVERIFIED (not on the pages I retrieved). | Computational omics is in scope. Sorokin 2023 was published there. |
| 3 | **Cell Stress and Chaperones** (Elsevier, open access) | Research Article. Word limits not stated ([guide](https://www.sciencedirect.com/journal/cell-stress-and-chaperones/publish/guide-for-authors)). | Open data, or a statement explaining why data are unavailable. | USD 2,850 ([journal page](https://www.sciencedirect.com/journal/cell-stress-and-chaperones)). | Chaperone deregulation in cancer is in scope. The co-author's theory paper appeared here, so expect reviewers to check the framing. |
| 4 | **iScience** | Article: <8,000 words advised ([article types](https://www.cell.com/iscience/information-for-authors/article-types)). Summary ≤150 words, Highlights, Graphical Abstract, Limitations of the Study, STAR Methods + Key Resources Table; "new/novel" not allowed as priority claims ([final file checklist](https://www.cell.com/pb-assets/journals/EM/MasterFFCs/ISCIFFC-1790092539407.pdf)). | Resource availability section. | $3,240 ([iScience](https://www.cell.com/iScience/home)). | Needs a clear "significant contribution". The main text is about 6,800 words, which shrinks after removing the duplicated Introduction. The format changes are substantial. |
| 5 | **NAR Cancer** | Standard Article (Cancer Computational Biology or Cancer Genomics). Abstract ≤200 words ([guidelines](https://academic.oup.com/narcancer/pages/general-instructions)). | Data and code deposited before submission; reproducibility checklist. | UNVERIFIED. | Poor fit: the journal "specifically discourages manuscripts that… are based largely on in silico analysis of publicly available datasets revealing prognostic correlations without experimental validation". Transcriptome analyses without validation may fit "Cancer Data Resources" instead ([scope](https://academic.oup.com/narcancer/pages/criteria_scope)). |

---

## Task 9. Manuscript hygiene (summary)

- Duplicated Introduction (B1).
- Placeholders and `Appendix ??` (B2).
- FAQ and cover letter printing (B3).
- Missing Table 1 and Table S9 (m1); suspected duplicate label for Table S11 (m2, UNVERIFIED).
- Out-of-order call-outs (m3).
- Uncited bibliography entry: Roychowdhury 2024.
- Inconsistent naming: HSP110 vs HSP110/GRP170.
- Undefined denominators (N2, N10).
- "Sections 4.1–4.4" should read 4.1–4.5.
- LaTeX warnings: UNVERIFIED, since the supplement was not attached. Run `latexmk` and check the log for undefined references, multiply-defined labels and overfull boxes.

---

## Task 10. Verdict and prioritized to-do

**Verdict: Not ready.** After the blockers are fixed, I expect the paper to be ready after minor-to-moderate fixes. This is INF: the analyses themselves look careful.

1. Remove the duplicated Introduction and resolve every placeholder (B1, B2).
2. Turn off the FAQ and cover letter, and remove the draft markers (B3).
3. Make the repo public, archive it on Zenodo, and add renv.lock, LICENSE, seeds and checksums (B4).
4. Complete the declarations: CRediT, funding, ethics/data use, AI disclosure and competing interests (B5, M10).
5. Report the Cox fragility in the Abstract and Conclusions (M1), and fix the CPE denominator (M3).
6. Check the bootstrap CI code and Table S11 (M5); explain the 351 vs 405 and 231/405 numbers (N5, N6).
7. Add the multiplicity map, the dependence statements and a compositional null (M6–M8).
8. Add the REMARK items and PH diagnostics (M9), and the software versions and citations (M11).
9. Fix the reference metadata, cite the Aran Correction, and cite or remove Roychowdhury 2024 (Task 4).
10. Narrow the novelty statement and cite Hadizadeh Esfahani 2018 and Yang 2026 (M2).
11. Choose the journal (NARGAB first) and reformat the abstract and sections (M12).

---

## Things that are good and should not be changed

- The within-patient paired design, with the patient effect modeled in limma-voom.
- The consistent "RNA, not protein / association, not causation" hedging, and the careful avoidance of the term "tumor suppressor".
- "HSF1-response score" as the term, rather than "HSF1 activity".
- The adjacent-vs-GTEx decomposition on the same tumors, and the bridge analysis (Table S8).
- Explicit BH families, the clear primary/exploratory cohort thresholds and the transparent case inventory (Fig. 1A).
- The purity (CPE) and TME sensitivity analyses, and leave-one-cancer-out checks.
- Open disclosure of co-author self-citations and the theory-motivated hypothesis.
- REML + Knapp–Hartung for small-k meta-analysis.

---

## Резюме на русском

Рукопись пока не готова к подаче. При этом научная часть в целом аккуратна: дизайн с парными образцами от одного пациента, осторожные формулировки «РНК, а не белок», разложение эффекта референса (прилежащая ткань против GTEx). Главные препятствия технические: Введение написано дважды, в тексте около 20 заглушек, раздел деклараций пуст, нет DOI Zenodo, а FAQ и сопроводительное письмо печатаются в PDF. Репозиторий на GitHub недоступен (404). По содержанию нужно: показать неустойчивость скорректированного HR 1,10 в Аннотации; определить знаменатель для «12 когорт» в анализе CPE; проверить бутстреп-интервалы (в Table S11 у LUAD оценка лежит вне собственного ДИ); описать структуру множественных сравнений и зависимость между тестами. Все 34 DOI существуют. Метаданные нужно исправить примерно в 10 ссылках; у Aran 2015 есть опубликованное исправление; ссылка Roychowdhury 2024 есть в списке литературы, но не цитируется в тексте. Утверждение о новизне нужно сузить и добавить ссылки на Hadizadeh Esfahani 2018 и Yang 2026. Лучше всего рукопись подходит для NAR Genomics and Bioinformatics, затем CSBJ и Cell Stress and Chaperones. NAR Cancer в формате Standard Article подходит плохо: журнал не поощряет работы на публичных данных без экспериментальной валидации.
