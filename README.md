# PanCancer-HSP

Pan-cancer analysis of heat shock protein (HSP/БТШ) genes in TCGA tumors vs normal controls. Part of the Pan-Cancer Network Rewiring project.

## Aims
1. Curated HSP gene panel (HSPA, HSPB, HSP90/HSPC, HSPD/E, HSPH, DNAJ, CCT/TRiC, co-chaperones, HSF).
2. Differential expression tumor vs normal per cancer type (TCGA normals; GTEx only where TCGA normals are insufficient).
3. HSP score (mean z-score, ssGSEA) and cross-cancer ranking.
4. Comparative manuscript on HSP alterations across cancers.

## Layout
- `00_config.R` - paths and parameters
- `data/panels/` - gene panels
- `scripts/HSP01_panel_qc.R` - validate panel symbols, map Ensembl IDs
- `scripts/HSP02_tcga_download.R` - GDC STAR-counts download (TCGAbiolinks)
- `scripts/HSP03_de_tumor_vs_normal.R` - DESeq2 per cancer type
- `scripts/HSP04_hsp_score.R` - HSP score and tumor vs normal statistics
- `docs/` - literature (Consensus search) and manuscript outline

## Run order
HSP01 -> HSP02 -> HSP03 -> HSP04. Test first on `cfg$projects <- c('TCGA-BRCA','TCGA-LUAD','TCGA-KIRC')`.

## Status
Scaffold only. No results yet; the panel in `data/panels/panel_HSP_draft.tsv` is a draft to be completed from HGNC gene groups.
