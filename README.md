# Stage I NSCLC whole-genome bisulfite sequencing

This repository contains the analysis and plotting code used for the six main
figures of a study of DNA methylation in stage I lung adenocarcinoma (LUAD) and
lung squamous cell carcinoma (LUSC). Code used only for supplemental figures,
supplemental tables, exploratory analyses, and deprecated panels is excluded.

## Repository structure

- `Figure1`: stage I DMRs, genomic annotation, and persistence across TCGA stages
- `Figure2`: methylation haplotype blocks and methylome segmentation
- `Figure3`: promoter methylation, expression, and distal enhancer enrichment
- `Figure4`: LUSC promoters with stable mean methylation, PDR, and MHB analyses
- `Figure5`: methylation-defined secreted proteins, microenvironment activity, and spatial gradients
- `Figure6`: secreted-protein activity and neoadjuvant treatment response

Each directory contains a short workflow description and scripts in analysis
order. Final `*_composite.R` or `*_style_revision.R` scripts assemble the
submission figure from the generated intermediate results.

## Data layout

Large input and intermediate data are not stored in this repository. The
scripts retain the analysis layout used for the study and assume the following
default root:

```text
~/LungCancer/
├── Data/
├── Analysis/
└── singleCell/
    ├── Data/
    └── Analysis/
```

Set `LUNGCANCER_ROOT` to use another location where supported. Remaining
scripts can be adapted by changing the `DATA`, `ANA`, `SCA`, or `ROOT` variable
near the beginning of the file.

## Software

The analyses were run with R 4.6.1 and Python 3.10. Major tools and packages
include metilene, mHapSuite 2.1, bedtools, R/Bioconductor, limma, DMRcate,
MethylSeekR, GenomicRanges, EpiDISH, BayesPrism, DESeq2, Scanpy, AnnData, and
SecAct. Individual scripts list their additional package requirements.

## External datasets

The workflows use TCGA LUAD and LUSC methylation and expression data, FANTOM5
enhancers, SEdb 2.0, the LuCA single-cell lung cancer atlas, spatial
transcriptomic data from E-MTAB-13530, and the GSE207422 neoadjuvant treatment
cohort. Accessions for WGBS data generated in this study will be added when the
repository record is available.

## Scope

This repository contains code only. Raw sequencing data, processed matrices,
patient-level data, figure artwork, and manuscript files are not included.

