# Main figure plan

All placements use vector PDFs in `manuscript/data/` through the LaTeX `\graphicspath`. The original assets are unchanged. There are five main figures before `\appendix`; Figure 5 uses one float and one composite PDF.

| Figure | Panels and existing files | Layout |
|---|---|---|
| 1, `fig:design` | A `Fig01_TCGA_pair_inventory.pdf`; B `Fig02_TCGA_score_forest.pdf` | Panel A is displayed at exactly twice its previous linear scale (from 0.24 to 0.48 of text height; the source is square and fits the text width). Panel B is unchanged. |
| 2, `fig:genes` | A `Fig03_TCGA_gene_heatmap.pdf`; B `HSP07_gene_breadth.pdf` | Stacked 0.40 / 0.30; retain heatmap space for cohort and gene labels. |
| 3, `fig:gtex` | A `Fig07a_Toil_score_forest_pilot.pdf`; B `Fig07b_Toil_score_forest_extension.pdf` | Stacked 0.22 / 0.47; prioritize the larger extension panel. |
| 4, `fig:robust` | A `Fig11_Toil_matched_subset.pdf`; B `HSP06_purity.pdf` | Stacked 0.42 / 0.27; no visual claim based on the CPE result beyond the displayed subset. |
| 5, `fig:network` | `Figure5_compact.pdf`, panels A–H in four rows (A/B, C/D/E, F/G, H) | Redrawn at 6.75 × 7.5 inches from saved aggregate tables by `scripts/HSP15_render_manuscript_figure5.py`. Panel letters are 15 pt in the PDF; most plot labels are 7–8 pt. LaTeX caps the graphic at 0.78 of text height, leaving room for one normal-size caption. |

Supplement captions and labels retain their independent `S` numbering. The supplement includes the existing supporting figures and a separate pipeline diagram. The eight Figure 5 panels were redrawn without replacing the original graphics or rerunning statistical models.

**Post-build visual gate:** inspect a final-size proof, particularly the edge matrix (5B), network sensitivity axes (5C–E), survival labels (5F–G) and marker labels (5H). Current dimensions are maximum boxes, not verified font sizes. Verify the selected journal’s minimum final type size and confirm the single float fits on one page after compilation.
