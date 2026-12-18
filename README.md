# Clonally restricted reversal of exhaustion yields functional memory T cells

This repository contains the R Markdown, R, and Python code needed to generate the figures for our manuscript **Clonally restricted reversal of exhaustion yields functional memory T cells**, which is currently under review. Publication information will be added here upon release.

Processed data are not stored in this repository because of size restrictions. All processed data (Seurat and ArchR objects, bulk TCR-seq and clonal barcode count tables, and the TCR avidity screen) are available on Zenodo: [10.5281/zenodo.25396170](https://doi.org/10.5281/zenodo.25396170). Raw sequencing data are available on NCBI GEO (see below).

This repository was created and is maintained by Colin Raposo, who takes responsibility for its contents.

## Abstract

Chronic antigen exposure drives T cell exhaustion, resulting in permanent impairment of T cell function. Whether some exhausted clones can regain effector and memory potential after antigen clearance remains unresolved. We performed single-cell RNA sequencing of antigen-specific CD8+ T cells after the peripheral clearance of chronic LCMV infection and found that a subset adopts a T central memory (Tcm) cell state. These chronic Tcm show minimal exhaustion-associated epigenetic imprinting, which is associated with robust host protection upon pathogen rechallenge. Through clonal tracing, we show that the functional Tcm develop through a novel trajectory. Clones that maintain a progenitor exhausted state maintain plasticity throughout chronic stimulation, differentiate into Tcm after clearance, and preferentially form effectors with rechallenge. We show that exhausted cells from tumors also differentiate into Tcm, that these plastic progenitor exhaustion biased clones exist across human cancer samples, and demonstrate their function in vivo. Finally, we demonstrate that chronic Tcm delay tumor growth in the context of tumor vaccination. These data reveal that select T cell clones reverse exhaustion in both chronic infection and cancer and form functional memory despite chronic stimulation. Cells in this trajectory present a promising target for vaccination and other therapies to enable long-lived immunity to chronic infections and tumors.

## Data availability

### Raw sequencing data (NCBI GEO)

| Experiment | GEO series |
| --- | --- |
| scRNA/TCR-seq atlas of GP33+ cells | [GSE285411](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE285411) |
| scRNA/TCR-seq, αPD-L1 (35 dpi) | [GSE361207](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE361207) |
| scRNA/TCR-seq, αPD-L1 (100+ dpi) | [GSE285412](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE285412) |
| Bulk ATAC-seq | [GSE285308](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE285308) |
| scRNA/TCR-seq, polyclonal Tcm rechallenge | [GSE361205](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE361205) |
| scRNA/TCR-seq, tumor Tex-Prog rechallenge | [GSE361208](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE361208) |
| scRNA/TCR-seq, SIINFEKL+ T cells from B16-OVA | [GSE361199](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE361199) |
| scATAC-seq of GP33+ cells | [GSE361203](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE361203) |

### Processed data (Zenodo)

Seurat objects, the ArchR project, bulk TCR-seq and clonal barcode count tables, and the TCR avidity screen are available at [10.5281/zenodo.25396170](https://doi.org/10.5281/zenodo.25396170). The Zenodo record describes each of its 17 datasets, which are numbered `01` to `17` in its file names.

### Publicly available data used in this study

The following published datasets were reanalyzed and are not redistributed here:

- Pan-cancer scRNA/TCR-seq atlas (uTILity), compiled by Nick Borcherding: <https://github.com/ncborcherding/utility>
- Neoantigen multimer-sorted NSCLC T cells: GSE185206
- Tissue-resident memory T cell data: GSE182275
- LCMV CD8+ T cell reference data: GSE188670 and GSE30962

## Directories

Each directory contains the code for one set of experiments. Files within a directory are numbered in the order they should be run. Directory names include the main figure (`Fig`) or supplementary figure (`SuppFig`) the analysis supports.

| Directory | Description | Figures | Zenodo dataset(s) |
| --- | --- | --- | --- |
| `01_Fig1_GP33_atlas_Arm_Cl13` | QC, demultiplexing, integration, clustering, and annotation of the scRNA/TCR-seq atlas of GP33+ cells from LCMV-Arm and LCMV-Cl13 infection, including CD62L and CX3CR1 subset comparisons and exhaustion and memory module scores | Fig. 1 | 01, 10 |
| `02_Fig3_bulk_ATAC` | Bulk ATAC-seq accessibility, PCA, differentially accessible regions, and motif analysis, and concordance with scATAC-seq clusters | Fig. 3 | GEO only (GSE285308) |
| `03_Fig5_Cl13_d100plus_clones` | Re-clustering of GP33+ cells at 100+ dpi and definition of clone behaviors | Fig. 5 | 02 |
| `04_Fig5_LCMV_cTcm_rechallenge` | Polyclonal Tcm rechallenge: scRNA/TCR-seq processing, pre-transfer bulk TCR-seq, and clonal analysis of rechallenge | Fig. 5 | 03, 13 |
| `05_Fig6_Cl13_d21-26_clones` | Re-clustering of GP33+ cells at 21-26 dpi and definition of clone behaviors | Fig. 6 | 04 |
| `06_Fig6_hemisplenectomy_clonal_barcoding` | Parsing and filtering of clonal barcode reads and clone tracing from 28 dpi to 100+ dpi | Fig. 6 | 16 |
| `07_Fig7_pan-cancer_TIL_atlas` | Export of CD8+ T cells from the pan-cancer atlas, neoantigen-reactive clones, and Tex-Prog bias | Fig. 7 | Public data |
| `08_Fig7_NSCLC_multimer` | NSCLC multimer-sorted T cells: clusters, clone behaviors, and persistence in blood | Fig. 7 | Public data |
| `09_Fig7_B16-OVA_tumor` | scRNA/TCR-seq of SIINFEKL+ T cells from B16-OVA tumors: QC, integration, clustering, and clone behaviors | Fig. 7 | 05 |
| `10_Fig7_B16-OVA_TexProg_LM-OVA_rechallenge` | B16-OVA Tex-Prog rechallenge with LM-OVA: scRNA/TCR-seq processing, pre-transfer bulk TCR-seq, and clonal analysis | Fig. 7 | 06, 14 |
| `11_SuppFig2_TRM_atlas_integration` | Integration with a published tissue-resident memory T cell atlas and TRM module scores | Supp. Fig. 2 | 01; public data (TRM atlas) |
| `12_SuppFig4-5_scATAC` | scATAC-seq: Arrow file generation, ArchR project, peak calling, peak clustering, annotation, differentially accessible regions, and scarring analysis | Supp. Figs. 4-5 | 11 |
| `13_SuppFig8-9_bulk_TCR_d100plus_blood_clones` | Bulk TCR-seq clone behaviors at 100+ dpi and detection of clones in blood at 28 dpi | Supp. Figs. 8-9 | 12 |
| `14_SuppFig10_TCR_avidity` | Pooled TCR avidity screen: read merging and counting, power regression avidity, and integration with scRNA/TCR-seq | Supp. Fig. 10 | 07, 17 |
| `15_SuppFig11_aPDL1_d35` | scRNA/TCR-seq of GP33+ cells at 35 dpi after αPD-L1: QC, integration, cluster distribution, DEGs, and clones | Supp. Fig. 11 | 08 |
| `16_SuppFig11_aPDL1_d100plus` | scRNA/TCR-seq of GP33+ cells at 100+ dpi after αPD-L1: QC, integration, and annotation | Supp. Fig. 11 | 09 |
| `17_SuppFig11_aPDL1_longitudinal_bulk_TCR` | Longitudinal bulk TCR-seq clone behaviors with αPD-L1 | Supp. Fig. 11 | 15 |
