# Main figure plan

All placements reuse the existing vector PDFs in `manuscript/data/` through the LaTeX `\graphicspath`. Neither those assets nor the originals in `manuscript/figures/` are overwritten. There are exactly five main `figure` environments before `\appendix`.

| Figure | Panels and existing files | Layout |
|---|---|---|
| 1, `fig:design` | A `Fig01_TCGA_pair_inventory.pdf`; B `Fig02_TCGA_score_forest.pdf` | Stacked at height caps 0.24 / 0.44 of text height; preserve forest width. |
| 2, `fig:genes` | A `Fig03_TCGA_gene_heatmap.pdf`; B `HSP07_gene_breadth.pdf` | Stacked 0.40 / 0.30; retain heatmap space for cohort and gene labels. |
| 3, `fig:gtex` | A `Fig07a_Toil_score_forest_pilot.pdf`; B `Fig07b_Toil_score_forest_extension.pdf` | Stacked 0.22 / 0.47; prioritize the larger extension panel. |
| 4, `fig:robust` | A `Fig11_Toil_matched_subset.pdf`; B `HSP06_purity.pdf` | Stacked 0.42 / 0.27; no visual claim based on the CPE result beyond the displayed subset. |
| 5, `fig:network` | A `HSP11_A_connectivity.pdf`; B `HSP11_B_edges.pdf`; C `HSP11_C_threshold.pdf`; D `HSP11_D_burden.pdf`; E `HSP11_E_purity.pdf`; F `HSP08_meta_forest_adjusted.pdf`; G `HSP09_delta_rmst.pdf`; H `HSP10_cancer_heatmap.pdf` | Four rows: AB, CDE, FG, H. Former Fig. 5 A–B → 5A–B; former Fig. 6 A–C → 5C–E; former Fig. 7 A–C → 5F–H. Caption explicitly separates the family-network analysis from exploratory survival/marker analyses. |

Supplement captions and labels retain their independent `S` numbering. The supplement includes the existing supporting figures and a separate pipeline diagram. No new panels or data visualizations were generated.

**Post-build visual gate:** inspect a final-size proof, particularly the edge matrix (5B), network sensitivity axes (5C–E), survival labels (5F–G) and marker labels (5H). Current dimensions are maximum boxes, not verified font sizes. If a small panel fails the journal’s legibility threshold, reallocate row sizes or use a continued Figure 5 if permitted; do not modify the source plots without approval.
