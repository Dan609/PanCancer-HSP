## Citation, license, and references

### Cite this repository

If you use this code or data, please cite the manuscript (citation to be updated after journal assignment) and the archived codebase:

Bobkov D, Shevtsov M. (2026). PanCancer-HSP: code and aggregate results for chaperone transcriptional coordination in paired human tumors (version 1.0.0) [software]. Zenodo. https://doi.org/10.5281/zenodo.25163976

Machine-readable metadata are in `CITATION.cff`.

### Data sources

| Resource | Reference |
|---|---|
| GDC STAR counts (TCGA, GENCODE v36) | NCI Genomic Data Commons. mRNA analysis pipeline. [GDC documentation](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/) |
| GTEx v8 | GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* 2020;369:1318-1330. [doi:10.1126/science.aaz1776](https://doi.org/10.1126/science.aaz1776) |
| UCSC Xena Toil (RSEM TPM, 2016-09-03) | Vivian J et al. Toil enables reproducible, open source, big biomedical data analyses. *Nat Biotechnol* 2017;35:314-316. [doi:10.1038/nbt.3772](https://doi.org/10.1038/nbt.3772) |
| TCGA clinical (TCGA-CDR) | Liu J et al. An integrated TCGA pan-cancer clinical data resource to drive high-quality survival outcome analytics. *Cell* 2018;173:400-416.e11. [doi:10.1016/j.cell.2018.02.052](https://doi.org/10.1016/j.cell.2018.02.052) |
| Tumor purity (CPE) | Aran D, Sirota M, Butte AJ. Systematic pan-cancer analysis of tumour purity. *Nat Commun* 2015;6:8971. [doi:10.1038/ncomms9971](https://doi.org/10.1038/ncomms9971) |
| CGGA mRNAseq_693, mRNAseq_325 | Zhao Z et al. Chinese Glioma Genome Atlas (CGGA): a comprehensive resource with functional genomic data from Chinese glioma patients. *Genomics Proteomics Bioinformatics* 2021;19:1-12. [doi:10.1016/j.gpb.2020.10.005](https://doi.org/10.1016/j.gpb.2020.10.005) |
| CGGA clinical data | Zhang K et al. Clinical management and survival outcomes of patients with different molecular subtypes of diffuse gliomas in China (2011-2017): a multicenter retrospective study from CGGA. *Cancer Biol Med* 2022;19:1460-1476. [doi:10.20892/j.issn.2095-3941.2022.0469](https://doi.org/10.20892/j.issn.2095-3941.2022.0469) |
| CCell_4083 multi-omic data (proteomics) | Tang J et al. Protein-based classification reveals an immune-hot subtype in IDH mutant astrocytoma with worse prognosis. *Cancer Cell* 2025;43:2136-2155.e14. [doi:10.1016/j.ccell.2025.08.006](https://doi.org/10.1016/j.ccell.2025.08.006) |

### Statistical methods

| Method | Reference |
|---|---|
| TMM normalization | Robinson MD, Oshlack A. A scaling normalization method for differential expression analysis of RNA-seq data. *Genome Biol* 2010;11:R25. [doi:10.1186/gb-2010-11-3-r25](https://doi.org/10.1186/gb-2010-11-3-r25) |
| voom precision weights | Law CW et al. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biol* 2014;15:R29. [doi:10.1186/gb-2014-15-2-r29](https://doi.org/10.1186/gb-2014-15-2-r29) |
| limma empirical Bayes | Ritchie ME et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Res* 2015;43:e47. [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007) |
| Benjamini-Hochberg FDR | Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc B* 1995;57:289-300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x) |
| Cox PH diagnostics (Schoenfeld) | Grambsch PM, Therneau TM. Proportional hazards tests and diagnostics based on weighted residuals. *Biometrika* 1994;81:515-526. [doi:10.1093/biomet/81.3.515](https://doi.org/10.1093/biomet/81.3.515) |
| REML meta-analysis, Knapp-Hartung | Viechtbauer W. Conducting meta-analyses in R with the metafor package. *J Stat Softw* 2010;36:1-48. [doi:10.18637/jss.v036.i03](https://doi.org/10.18637/jss.v036.i03) |
| DerSimonian-Laird (CGGA pooling) | DerSimonian R, Laird N. Meta-analysis in clinical trials. *Control Clin Trials* 1986;7:177-188. [doi:10.1016/0197-2456(86)90046-2](https://doi.org/10.1016/0197-2456(86)90046-2) |
| RMST | Royston P, Parmar MKB. Restricted mean survival time: an alternative to the hazard ratio for the design and analysis of randomized trials with a time-to-event outcome. *BMC Med Res Methodol* 2013;13:152. [doi:10.1186/1471-2288-13-152](https://doi.org/10.1186/1471-2288-13-152) |
| ssGSEA / GSVA | Haenzelmann S, Castelo R, Guinney J. GSVA: gene set variation analysis for microarray and RNA-seq data. *BMC Bioinformatics* 2013;14:7. [doi:10.1186/1471-2105-14-7](https://doi.org/10.1186/1471-2105-14-7); Barbie DA et al. Systematic RNA interference reveals that oncogenic KRAS-driven cancers require TBK1. *Nature* 2009;462:108-112. [doi:10.1038/nature08460](https://doi.org/10.1038/nature08460) |

### Gene sets and annotations

| Resource | Reference |
|---|---|
| MSigDB Hallmark (ER/UPR score) | Liberzon A et al. The Molecular Signatures Database Hallmark gene set collection. *Cell Syst* 2015;1:417-425. [doi:10.1016/j.cels.2015.12.004](https://doi.org/10.1016/j.cels.2015.12.004) |
| Reactome, HSF1-dependent transcription | Reactome. HSF1-mediated gene expression (reaction R-HSA-5082356). [reactome.org](https://reactome.org/content/detail/R-HSA-5082356) |
| HGNC gene symbols | HGNC. Complete set of approved human gene symbols and gene groups. [genenames.org/download](https://www.genenames.org/download/) |
| GENCODE v36 | GENCODE Consortium. Human genome annotation, release 36. [gencodegenes.org](https://www.gencodegenes.org/human/release_36.html) |

### Biological context

| Topic | Reference |
|---|---|
| HSF1 transcriptional program in cancer | Mendillo ML et al. HSF1 drives a transcriptional program distinct from heat shock to support highly malignant human cancers. *Cell* 2012;150:549-562. [doi:10.1016/j.cell.2012.06.031](https://doi.org/10.1016/j.cell.2012.06.031) |
| HSF1 as a carcinogenesis modifier | Dai C et al. Heat shock factor 1 is a powerful multifaceted modifier of carcinogenesis. *Cell* 2007;130:1005-1018. [doi:10.1016/j.cell.2007.07.020](https://doi.org/10.1016/j.cell.2007.07.020) |
| ER/UPR mechanisms | Hetz C, Zhang K, Kaufman RJ. Mechanisms, regulation and functions of the unfolded protein response. *Nat Rev Mol Cell Biol* 2020;21:421-438. [doi:10.1038/s41580-020-0250-z](https://doi.org/10.1038/s41580-020-0250-z) |
| Epichaperome | Rodina A et al. The epichaperome is an integrated chaperome network that facilitates tumour survival. *Nature* 2016;538:397-401. [doi:10.1038/nature19807](https://doi.org/10.1038/nature19807) |
| Adjacent tissue transcriptomes | Aran D et al. Comprehensive analysis of normal adjacent to tumor transcriptomes. *Nat Commun* 2017;8:1077. [doi:10.1038/s41467-017-01027-z](https://doi.org/10.1038/s41467-017-01027-z) |
| mHsp70 in brain tumor invasion | Shevtsov M, Bobkov D, Yudintceva N et al. Membrane-bound heat shock protein mHsp70 is required for migration and invasion of brain tumors. *Cancer Res Commun* 2024;4:2025-2044. [doi:10.1158/2767-9764.CRC-24-0094](https://doi.org/10.1158/2767-9764.CRC-24-0094) |

### License and contact

Code is released under the MIT License. Manuscript text and figures are copyright of the authors.

Maintainer: Dan Bobkov ([@Dan609](https://github.com/Dan609)).
