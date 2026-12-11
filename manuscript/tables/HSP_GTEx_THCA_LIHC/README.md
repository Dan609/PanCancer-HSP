# HSP external comparison: THCA and LIHC

## Source and design

UCSC Xena Toil `TcgaTargetGtex_rsem_gene_tpm`, snapshot 2016-09-03, GENCODE v23, matrix units `log2(TPM + 0.001)`. Dataset metadata: https://toil.xenahubs.net/download/TcgaTargetGtex_rsem_gene_tpm.json . Phenotype: `TcgaTargetGTEX_phenotype.txt.gz`; probe map: `/download/probeMap/gencode.v23.annotation.gene.probemap`. No expression values from GDC STAR were combined with Toil. The GDC reference supplies only v36 coding status by stable Ensembl ID; the GDC sample manifest identifies the matched bridge subset by TCGA barcode through sample type (not identical aliquots verified).

THCA: 59 adjacent / 504 primary tumor / 265 GTEx Thyroid donors. LIHC: 50 adjacent / 369 primary tumor / 108 GTEx Liver donors. Excluded all samples from ambiguous donor–tissue units (14 Thyroid specimens and 2 Liver specimens); no expression-based selection. The original 59 THCA and 50 LIHC paired patients were represented in Toil. This is a comparison of dataset-labeled adjacent normals with GTEx normal tissues, not a clinical assessment of every donor or histology specimen.

## Analysis

1. Adjacent TCGA minus GTEx. 2. Primary tumor TCGA minus the same GTEx reference. Welch tests with separate variances; BH over the two tissues by two contrasts, in separate families for gene-level and score tests. Confidence intervals are nominal 95%. Gene effects are differences of mean log2(TPM+.001), not count-model log2FC. Non-testable panel rows are retained. Secondary analyses: paired Toil bridge, tumors from paired subset vs GTEx, and sex standardization within each external score contrast to the pooled sex distribution (stratified Welch–Satterthwaite). Shared controls make external contrasts statistically dependent.

For each tissue, use a fixed background for both contrasts: one-to-one Toil Ensembl features, protein coding in GENCODE v36, TPM ≥1 in ≥20% of at least one group. Scores average centered within-sample fractional ranks; eight HSP family means get equal weights. HSF1 uses 10 curated Reactome targets. ER/UPR uses the full Hallmark input after mapping/filtering (105 THCA, 106 LIHC). Rank effects are on a within-tissue scale; do not compare absolute levels across tissues. Tumor-minus-GTEx on the paired subset minus adjacent-minus-GTEx equals the paired tumor-minus-adjacent difference on the Toil score scale (checked numerically). This is a decomposition, not a causal correction.

## Results and limits

THCA adjacent scores all higher than GTEx; tumor versus GTEx shows lower family-balanced HSP, no evidence of an HSF1-score difference, and modestly higher ER/UPR. The latter passes BH for all tumors and after sex standardization, but the matched tumor subset interval includes zero. LIHC adjacent scores were lower before sex standardization; only ER/UPR met BH <0.05 after standardization. None of the three LIHC tumor–GTEx scores met BH <0.05; this is not evidence of equivalence or lack of gene-level differences.

The same paired cases in Toil reproduce all six directions from the previous GDC analysis (three THCA decreases and three LIHC increases); the GDC THCA ER/UPR effect was not significant. Not independent biological validation. Common quantification and sex standardization do not remove differences in sourcing, postmortem ischemia, tissue handling, underlying thyroid/liver disease or cell composition; GTEx remains external rather than a substitute for paired TCGA controls. HSF1 score is not a direct activity assay.

## Reproduction

From the project root run `A07_HSP_Toil_extract.py --help` for explicit arguments. Input matrix and manifest are persisted in `06_Data/GTEx/HSP_Toil_THCA_LIHC` (local data, gitignored). Source hashes are in `toil_extraction_provenance.txt` in that directory. Run `Rscript --vanilla 01_Scripts/TrackB_Panels/B12_HSP_Toil_GTEx.R 06_Data/GTEx/HSP_Toil_THCA_LIHC NEW_OUT`, then `Rscript --vanilla 01_Scripts/TrackB_Panels/B13_HSP_GTEx_sex_sensitivity.R NEW_OUT`. R dependencies: data.table, matrixStats. See `toil_hsp_provenance.txt` for session and input hashes.
