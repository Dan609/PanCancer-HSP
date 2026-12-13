# Main figure plan

The five main figures each use one float, one caption and one `FigureN_compact.pdf` in `manuscript/data/`. The source PDFs are 6.75 × 7.5 inches, with bold 15 pt panel letters and embedded fonts. LaTeX caps each graphic at 0.78 of text height. Original assets in `manuscript/figures/` and the supplementary figures are retained.

| Figure | Panels | Saved inputs in `manuscript/tables/` |
|---|---|---|
| 1, `fig:design` | A, candidate-case inventory; B, paired score estimates; C, leave-one-pair-out ranges | Paired TCGA inventory, score tests and score sensitivity |
| 2, `fig:genes` | A, all gene effects; B, breadth; C, family medians; D, selected transcripts | Paired TCGA DE, HSP07 gene summary, HSP05 family effects and HSP12 selected transcripts |
| 3, `fig:gtex` | A, pilot and extension external contrasts; B, sample counts; C, sex-standardized pilot estimates | Toil pilot and extension score contrasts and QC, plus pilot sex sensitivity |
| 4, `fig:robust` | A, matched-tumor comparator contrasts; B, high-purity paired shifts; C, gene-level comparator concordance | Toil secondary matched-subset contrasts and HSP06 purity and concordance summaries |
| 5, `fig:network` | A–H, coexpression, survival and marker associations | Saved HSP08–HSP11 aggregate tables |

Rebuild Figures 1–4 with `scripts/HSP16_render_manuscript_figures1_4.py` and Figure 5 with `scripts/HSP15_render_manuscript_figure5.py`. Neither script refits a statistical model. The CGGA edition (`PanCancer_HSP_manuscript_CGGA.tex`) retains survival as S9 and the marker pilot as S10, and inserts the CGGA external consistency check as S11 (`data/FigureS11_CGGA.pdf`, `scripts/HSP26_render_cgga_figure_S11.py`, `tables/FigureS11_CGGA_source_data.tsv`); subsequent workflow figures shift by one. Check journal-specific minimum type sizes after the final submission width is known.
