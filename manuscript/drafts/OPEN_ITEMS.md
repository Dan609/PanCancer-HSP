# Open items before submission

## Author data checks — no reanalysis performed in this revision

| Audit ID | Exact source location | Required author check |
|---|---|---|
| M3 / N2 | `PanCancer_HSP_manuscript.tex`: Abstract Results; Results, “Holding the tumor set fixed isolates the reference contrast”; Discussion, “Tumor purity and secondary associations”; pipeline Step 5 and Fig. 4B | Using `results/hsp_followup/tables/HSP06_purity_sensitivity.tsv` and its CPE join, reconcile the 685 modeled pairs (primary and exploratory combined), 628 matched CPE values and 260 high-purity pairs. Establish the **cohort** denominator and whether it excludes CHOL, READ and STAD. Identify which estimates are near zero; stratify sign agreement by support for the full-cohort contrast or report subset and full-cohort effects together. Do not import the 11-cohort HSP11/HSP13 denominator. |
| M5 / N3 | `supplement/pancancer_hsp_exploratory_results.tex`, `tab:hsp14full` (Table S11), LUAD dPC1 | Check 0.126 against the 95% percentile interval [0.140, 0.226]. Trace the row to `results/HSP14_full/HSP14_delta_pca_variance.tsv` and `HSP14_paired_bootstrap.tsv`; verify pairing, centering, eigenvalue denominator, statistic and quantile extraction. If reproducible, quantify bootstrap bias and justify the reported interval or prespecify a sensitivity interval; do not replace it ad hoc. |
| M5 / N4 | Same table, KICH and LUSC dPC1 rows | Verify estimates 0.217 and 0.139 and lower bounds 0.216 and 0.137 on unrounded outputs; inspect bootstrap distributions and report any material bias. |
| N5 | Main Results, “Survival and microenvironment associations are exploratory,” TME paragraph; pooled TME supplement figure | Reconcile 351 pooled estimates with the candidate grid of 135 signatures/score combinations × 3 models (405). Inspect `HSP10_pooled_correlations.tsv`, `HSP10_signature_coverage.tsv` and pooling eligibility in the HSP10 script. Account for non-estimable or excluded combinations; state denominators by model. |
| N6 | Same Results paragraph, first sentence | Compare the two 231/405 counts against `HSP10_correlations_by_cancer.tsv`, grouped by model and BH status; check complete-case membership, valid-test denominators, and whether identical counts represent identical calls. |
| N9 | Main Results, “The paired network shows selective coordination changes, not global strengthening”; Abstract Results, Discussion and Conclusions; Fig. 5A | Compare the COAD row in `HSP11_cohort_connectivity.tsv` with `HSP11_pooled_connectivity.tsv` and `HSP11_leave_one_cohort_out.tsv`. Confirm the observed cohort estimate, weighting, and omission interval from unrounded outputs. Report influence explicitly; do not infer a cohort value from rounded pooled means. |

## Other reporting checks

- **M6/M7:** The supplement now maps the BH families and documents established counts. Complete remaining eligible-test denominators from aggregate outputs, reconcile untestable entries, and tabulate exact HSP/HSF1/UPR overlaps and retained score gene counts by background. Do not describe retrospective analysis as confirmatory or compare significance calls as independent replication. A hierarchical adjustment would be a new analysis, not an editorial correction.
- **M8 (optional):** If requested, design a label-permutation sensitivity that preserves the relevant rank properties, paired samples, and family sizes; justify exchangeability and the null. Do not make it a condition for the editorial revision.
- **M9:** The model eligibility rule, tie handling and complete-case policy are now explicit. Report exact Cox events/model parameters, adjustment sets and PH diagnostics from the saved model output; finalize REMARK checklist. Verify and report uncertainty for heterogeneity estimates if reported. Retain median splits as illustrative or as the explicitly distinct RMST estimand, not as clinical cutoffs. Interpret the ten-study funnel test cautiously. Confirm LGG coefficient-level interpretation against source diagnostics.
- **M10:** If useful, tabulate BRCA/KIRC/LUAD separately from the nine remaining cohorts for the exploratory HSP13/HSP14 runs. Do not call the latter a held-out validation set or conflate HSP11 with the later pilot-informed branches.
- **M11:** The supplement records verified R and package versions for the expanded HSP13/HSP14 runs. Identify R and package versions for the other runs (especially limma, edgeR, TCGAbiolinks, GSVA, survRM2, metafor); use archived session information, not current CRAN releases. Confirm GDC metadata snapshot, HGNC download date, and actual web-resource access dates where not documented. Validate one clean run and document any lockfile before claiming one exists.
- **Minor checks:** Compare the paired t and Wilcoxon discovery sets explicitly if reporting overlap; confirm journal-preferred full bibliography metadata before final export. Toil pseudocount sensitivity is optional and no new result is asserted. Supplementary figures are now ordered by first call-out; confirm numbering in the compiled proof.

## CGGA edition — pending checks

- **E2 heterogeneity.** `results/cgga/cgga_cox_meta.tsv` reports the pooled-effect `p` and `I2`, but not Cochran's Q or its p-value. The CGGA manuscript marks the missing Q-test p-value explicitly; do not relabel the pooled-effect p-value as a heterogeneity test.
- Confirm the final AI-use disclosure in `PanCancer_HSP_manuscript_CGGA.tex`.

## Author and release decisions

- Confirm affiliations, corresponding author/ORCIDs, CRediT roles, funding and funder role, acknowledgments, ethics/consent wording, competing interests and relevant coauthor publications, and AI-use disclosure. Confirm submission and preprint status separately for the cover letter.
- Zenodo deposit pending. A new local candidate ZIP of code and selected aggregate tables (including CGGA and Figure S11) was prepared from Git baseline `4d81af94f0c18001780679e4a03e43f12190988e` plus existing local CGGA aggregate outputs. The archive includes the tracked MIT software license, draft `CITATION.cff`, a file-level SHA-256 manifest and an external ZIP checksum; it excludes sample/patient-level tables, raw inputs and the legacy misnamed `FigureS9_source_data.tsv`. Confirm canonical author metadata, derived-table redistribution terms and access mode before publication. No Git tag, public GitHub release, Zenodo upload or DOI assignment was performed. Retain the manuscript placeholder until a published version DOI is verified.
- [x] Completed Hadizadeh Esfahani 2018 (PMC5766242) and Yang 2026 (PMC13674402) using the published records and author-supplied DOIs.

## Journal reformat checklist (after selection)

- Review NAR Genomics and Bioinformatics first, as suggested by the audit; verify current fit and requirements before choosing. The audit flags NAR Cancer as a weaker fit for a public-data-only study without experimental validation.
- Confirm article category and abstract length/structure; check figure limits, continued-figure rules and minimum type size; separate supplement files if required.
- Align citations, declarations, reporting checks, reviewer code access and cover letter with the chosen journal. No journal-specific reformatting or APC was assumed.
