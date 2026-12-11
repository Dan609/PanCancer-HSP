# PanCancer-HSP

Pan-cancer analysis of heat shock protein (HSP/БТШ) genes in TCGA tumors vs normal controls. Part of the Pan-Cancer Network Rewiring project.

## Aims
1. HSP gene panel (v0.1, 108 genes, built in the main project).
2. Paired TCGA differential expression (primary tumor vs adjacent normal of the same patient); GTEx as a separate external comparison.
3. Three separate bulk scores: family-balanced HSP, HSF1-response, ER/UPR.
4. Comparative manuscript on HSP alterations across cancers.

## Layout
- `00_config.R` - paths and parameters
- `data/panels/` - gene panels (copy panel_HSP.tsv and panel_HSP.gmt from the main project)
- `scripts/HSP01_panel_qc.R` - panel validation
- `scripts/HSP02_tcga_download.R` - GDC STAR-counts download
- `scripts/HSP03_de_tumor_vs_normal.R` - DESeq2 implementation (paired primary, unpaired secondary)
- `scripts/HSP04_hsp_score.R` - z-score based scores
- `docs/decisions_stage2.md` - design decisions
- `docs/stage2_results.md` - paired TCGA results reported from the main project
- `docs/literature_consensus.md`, `docs/manuscript_outline.md`

## Status (2026-12-11)
Stage 2 (paired TCGA) was run in the main project with limma-voom and rank-based scores (scripts A04, B10, B11); see `docs/stage2_results.md`. HSP03/HSP04 here are an alternative DESeq2/z-score implementation and have not been run or reconciled with those results. GTEx arm, purity/composition sensitivity and figures are pending.
