# HSP11–12: paired chaperone coexpression and manuscript assets

**Question:** Is the signed coordination of eight chaperone families higher in tumor than in the matched adjacent specimens? This is a secondary expression analysis motivated by [Shevtsov's Epichaperome Matrix Theory](https://doi.org/10.1016/j.cstres.2026.100210); it is not a fit or test of electrostatic transport, molecular assembly, or percolation in cells. The inference is for the observed eligible cohorts, with equal cohort weights.

## Run from the repository root

```sh
# HSP_STAR_ROOT defaults to the sibling PanCancerRPK repository. It must contain 06_Data/.
Rscript --vanilla scripts/HSP11_chaperome_network.R
python3 scripts/HSP12_manuscript_assets.py
cd manuscript
pdflatex -halt-on-error PanCancer_HSP_manuscript.tex
pdflatex -halt-on-error PanCancer_HSP_manuscript.tex
```

HSP11 uses `data.table`, `edgeR`, `TCGAbiolinks`, `ggplot2`, `ggrepel` and Cairo. It expects the B10 paired manifests and scores in `results/tables/HSP_Paired_TCGA` and verifies the count-file hashes. Set `HSP_NET_OUT` to redirect the analysis outputs; HSP12 reads the default output tree. HSP12 needs Python 3.9+ and Poppler (`pdftotext`, `pdfseparate`), plus the existing HSP08–09 PDFs. HSP12 checks that figure assets match the LaTeX references and refuses to overwrite divergent manuscript files or silently remove obsolete ones. Archive prior assets explicitly before refreshing an already-populated bundle. The LaTeX build uses inline `thebibliography`; no BibTeX run is needed.

## Design and outputs

- Minimum 25 complete pairs per cohort; same STAR inputs, expression filters and family membership as B10. Per-sample means of reconstructed family ranks must match the saved B10 HSP score within 1e-10.
- Within each condition, correlate eight family scores across individuals (Spearman); compare 28 Fisher-transformed signed edges per cohort. Resample intact pairs within each cohort (3,999 draws, seed 11026). Report equal-cohort estimates, percentile intervals, centered-bootstrap tests and separate BH corrections for cohort-average, pooled-edge and cohort-edge tests. No bootstrap across cohort identities and no claim of universality.
- Report logCPM and matched CPE-rank sensitivities, leave-one-cohort-out influence, and the largest component over positive edge cutoffs from 0.2 to 0.8. The latter is descriptive, not physical percolation.
- `results/hsp_network/tables/HSP11_*`: aggregate QC, cohort and pooled connectivity, cohort and pooled edges, component curves, and cohort omissions. `results/hsp_network/HSP11_provenance.txt` stores run information. `results/hsp_network/figures/` contains the five panels used in manuscript Figures 5–6.
- `manuscript/tables/HSP12_selected_transcripts.tsv`: all tested primary-cohort estimates for selected representative genes, with direction calls matching the combined volcano criterion. `manuscript/data/` is the exact render-only set of figure files; complete prior figures remain in `manuscript/figures/` but are not appended to the manuscript.
