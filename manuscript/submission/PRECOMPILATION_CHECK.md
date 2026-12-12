# Pre-compilation self-check

- [x] Default source resolves five main figure environments and supplementary inputs. It uses the existing `data/` search path for all 36 PDF graphic references.
- [x] Static source walk found no unresolved references or citations and no duplicate label or bibliography keys. Environment nesting and brace balance passed. The HSP14 longtable has one numbered caption/label and a separate continuation heading.
- [x] FAQ and cover toggles default off. The source no longer reads or writes the obsolete `.build` counter. The existing PDF is not evidence for the revised source.
- [x] Known analytical inconsistencies are in `OPEN_ITEMS.md`; no values were guessed or recomputed. The private GitHub URL and an explicit, unminted Zenodo DOI placeholder remain.
- [ ] Author gate: reconcile open numerical items and resolve visible `\tbd` fields for DOI and declarations before external submission.
- [ ] Build gate: from `manuscript/`, run `pdflatex -halt-on-error -file-line-error PanCancer_HSP_manuscript.tex` twice or until cross-references settle. Check the **new** log for hard errors, caption/float issues, duplicate destinations, unresolved citations or references, and material overfull boxes. No BibTeX run is needed for the inline bibliography.
- [ ] PDF proof gate: check that only main Figures 1–5 appear before the supplement, captions and first call-outs match, all Figure 5 axes and keys remain legible at final size, and neither internal block prints. Search the PDF text for `??`, `[confirm`, `[cite`, and all visible author placeholders. This visual/build check was not run.
