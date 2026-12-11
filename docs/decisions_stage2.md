# Decisions for stage 2 (recorded 2026-12-11)

## Panel v0.1 (built outside this repo)
Built in the main project (PanCancerRPK) by B09_build_HSP_panel.R: 108 genes with current HGNC symbols; 104 in the extended HSP_CHAPEROME set without HSF. Blocks: HSPA 12, HSPB 10, HSPC/HSP90 4, HSPD/HSPE 2, HSPH/HSP110-GRP170 4, DNAJ 48, CCT 9, co-chaperones and immunophilins 15, HSF 4.
Pseudogenes (e.g. HSPA7, HSP90AA3P, DNAJB3P) are excluded. XBP1, ATF6, EIF2AK3 are not in the HSP catalogue (stress response, not chaperones).
Files to copy into data/panels/: panel_HSP.tsv, panel_HSP.gmt (16 sets), panel_HSP_coverage.tsv, panel_HSP_provenance.tsv. This is a catalogue for analysis, not an HSF1 activity signature.
Provenance caveat: reference snapshots were used from a temporary folder and are not pinned in the repository.

## Contrast
- Primary: TCGA primary tumor vs adjacent normal from the same patient (paired, design ~ patient + cond), cohorts with >= cfg$min_pairs pairs.
- Secondary: unpaired within-cohort contrast.
- GTEx: separate external comparison (HSP06), never pooled with TCGA tumors in one model; adjacent normal is not healthy tissue, and source effect cannot be separated from status effect by batch correction alone.

## Scores (reported separately)
- HSP score: family-balanced (mean of family means), HSF family excluded; flat mean kept only as sensitivity (hsp_z_flat). 48 of 108 genes are DNAJ.
- HSF1 score: narrow HSF1-response set from panel_HSP.gmt (name set in HSP04 par$hsf1_set; verify against the log).
- ER/UPR score: separate (default draft gene list in HSP04, override with a GMT set).
- No score proves HSF1 activity or tumour-cell origin of the signal from bulk RNA-seq.

## Evidence notes
- Reactome R-HSA-5082356: HSF1 best known for stress-induced HSPA1A, HSPC/HSP90, HSPB1 and DNAJB1.
- Mendillo et al., Cell 2012 (PMID 22863008): HSF1 cancer program differs from heat shock; HSPA6 is strongly heat-inducible but only weakly HSF1-bound in cancer lines at 37 C.

## Open items
- Cohort inventory (tumors, normals, pairs per project) from the local GDC index.
- Script naming: this repo uses HSP0x; the main project uses track numbering (B09). Decide whether to merge.
- GTEx matrix is not available locally.
