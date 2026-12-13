# Declarations and statements for Cell Stress and Chaperones

Journal rules used: the generative-AI declaration covers only the writing process (readability and language), goes in a new section titled
"Declaration of Generative AI and AI-assisted technologies in the writing process" before the References, and uses the form
"During the preparation of this work the author(s) used [NAME TOOL / SERVICE] in order to [REASON]. After using this tool/service, the author(s)
reviewed and edited the content as needed and take(s) full responsibility for the content of the publication." AI must not be listed as an author or co-author.

## 1. Declaration of Generative AI (choose the variant that is TRUE)

Variant A (language and formatting only):
> During the preparation of this work the authors used [Perplexity and Claude (Anthropic)] in order to improve the readability and language of the manuscript and to format LaTeX/Word text. After using these tools, the authors reviewed and edited the content as needed and take full responsibility for the content of the publication.

Variant B (if AI tools also produced draft passages of the text, which the journal's guidance does not envisage; rewrite and verify such passages by hand, or ask the editor first):
> During the preparation of this work the authors used [Perplexity and Claude (Anthropic)] in order to improve the readability and language of the manuscript and to draft alternative wordings of some passages. After using these tools, the authors checked every statement and number against the study outputs, reviewed and edited the content as needed and take full responsibility for the content of the publication.

## 2. Software and code assistance (put in Materials and Methods, "Code availability", or Acknowledgements)

> Analysis scripts were written and debugged with the assistance of AI-based coding tools ([Perplexity; Claude]). All code was reviewed, run and tested by the authors, and every reported number was regenerated from the scripts in the repository (see Data and code availability).

This sentence concerns the research process, which the journal's AI declaration does not cover, but disclosing it keeps the record transparent.

## 3. Data availability (FAIR)

> All input data are public: TCGA RNA-seq counts from the GDC (STAR, GENCODE v36), harmonized TCGA/GTEx expression from UCSC Xena Toil, TCGA-CDR clinical data, consensus purity estimates, and the Chinese Glioma Genome Atlas (https://www.cgga.org.cn/, download page version of 30 November 2026, accessed 13 December 2026). CGGA data are not redistributed. The download manifest with checksums, the gene panel with provenance, all aggregate result tables and the figure source data are provided in the supplement and in the archived repository [dataset] [Bobkov DE, Shevtsov MA. PanCancer-HSP (version 1.0.0). Zenodo. https://doi.org/[[10.5281/zenodo.XXXXXXX]], 2026].

## 4. Code availability

> The complete scripted pipeline (GDC manifests to figures and tables), the statistical analysis plan for the CGGA check (initial commit b95fea9) and session records are available at https://github.com/Dan609/PanCancer-HSP and in the archived release above (MIT license).

## 5. Competing interests (draft for the Elsevier form; each author confirms separately)

> The authors declare that they have no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper. [[Review: M.A.S. has published on the epichaperome matrix theory that motivated one transcript-level prediction tested here; consider stating this as a non-financial interest.]]

## 6. Ethics

> This study used publicly available, de-identified data (TCGA, GTEx, CGGA) and involved no new human participants or animals; no additional ethical approval was required. [[Confirm with institutions.]]

## 7. Funding

> [[Funding: grant numbers and funders, or: This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.]]

## 8. CRediT (from the earlier draft; confirm after both authors agree)

D.E.B.: conceptualization, methodology, software, formal analysis, investigation, data curation, visualization, writing original draft.
M.A.S.: validation, writing review and editing, funding acquisition. [[confirm roles and add project administration/supervision if applicable]]
