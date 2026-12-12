# Pre-compilation self-check

- [x] Default source resolves five numbered main figures, each using one compact vector PDF from `data/`, and supplementary inputs.
- [x] Static source walk found no unresolved references or citations and no duplicate label or bibliography keys. Environment nesting and brace balance passed. The HSP14 longtable has one numbered caption/label and a separate continuation heading.
- [x] FAQ and cover toggles default off. The source no longer reads or writes the obsolete `.build` counter. The existing PDF is not evidence for the revised source.
- [x] Known analytical inconsistencies are in `OPEN_ITEMS.md`; no values were guessed or recomputed. The private GitHub URL and an explicit, unminted Zenodo DOI placeholder remain.
- [ ] Author gate: reconcile open numerical items and resolve visible `\tbd` fields for DOI, audit-only references, and declarations before external submission.
- [ ] Build gate: from `manuscript/`, run `pdflatex -halt-on-error -file-line-error PanCancer_HSP_manuscript.tex` twice or until cross-references settle. Check the **new** log for hard errors, caption/float issues, duplicate destinations, unresolved citations or references, and material overfull boxes. No BibTeX run is needed for the inline bibliography.
- [x] Compact-figure layout checked in `PanCancer_HSP_compact_figures_proof.pdf`: Figures 1–5 and their captions each fit on one page (PDF pages 10, 11, 13, 15 and 17). All five source graphics are vector-only and use embedded fonts. The LaTeX log still reports repeated `tab:companion` labels and an overfull line outside the figures.
- [ ] Final submission proof: check journal-specific minimum type sizes, confirm neither internal block prints, and resolve visible author placeholders (`[confirm`, `[cite`, etc.).

For the final submission proof, use the following optional shell gate from `manuscript/` after author placeholders are resolved. It exits nonzero on unresolved printed references or common editorial markers; it does not replace visual inspection.

```sh
pdf_text=$(mktemp) || exit 1
trap 'rm -f "$pdf_text"' EXIT
pdftotext -layout PanCancer_HSP_manuscript.pdf "$pdf_text" || exit 1
grep -Ein '\?\?|\[(confirm|cite|TBD|Zenodo DOI|Author[- ]|Author initials)' "$pdf_text"
case $? in
  1) exit 0 ;;
  *) exit 1 ;;
esac
```
