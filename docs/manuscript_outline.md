# Manuscript outline (working draft)

Title (working): Heat shock protein transcription across TCGA cancers: paired tumor-normal analysis shows non-interchangeable HSP, HSF1-response and ER/UPR bulk signatures

1. Abstract
2. Introduction: proteotoxic stress, HSF1, HSP families, UPR, inhibitors, immune relevance
3. Methods: TCGA paired design (eligibility, 699 unambiguous pairs, 15 primary cohorts), limma-voom, rank-based scores, BH scopes, sensitivity analyses; GTEx external arm if completed
4. Results
   - 4.1 Cohorts and pairs
   - 4.2 Gene-level changes: 973 of 1,488 tests significant (612 up, 361 down); per-cohort heatmap with untested genes marked
   - 4.3 Three scores: HSP 3 up / 7 down / 5 ns; HSF1 response 1 up / 12 down / 2 ns; ER/UPR 14 up / 0 down / 1 ns across 15 cohorts
   - 4.4 Robustness: signed-rank and leave-one-pair-out
   - 4.5 Pending: purity/composition, ischemia, GTEx
5. Discussion and limitations: bulk scores do not show HSF1 suppression or UPR-branch activation in malignant cells; adjacent normal is not healthy tissue; no pooled effect across tissues
6. Data and code availability

Figures: A cohort inclusion and pair counts; B per-cohort HSP log2FC heatmap with filtered genes marked; C paired score effects with CIs for the three scores; D (pending) GTEx and purity sensitivity.
