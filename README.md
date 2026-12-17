# QARS1/HCC benchmark: analysis code and derived result tables

This repository contains the analysis scripts, derived summary tables and figure files for:

**QARS1 mRNA is elevated alongside its aminoacyl-tRNA synthetase family in hepatocellular carcinoma but shows no reproducible diagnostic advantage or prognostic association in the cohorts studied**

Authors: Chenyang Ma, Guojun Xia, Hao Huang (2026). Target journal: *BMC Cancer*.

## What is here

- `derived_tables/`: derived aggregate results only (programme correlations, matched-control tests, MDE, meta-analysis, clinical associations, DeLong comparisons, GSEA rerun, single-cell sensitivity, main Tables 1–6).
- `supplementary/Additional_File_1_Supplementary_Tables_S1-S13.xlsx`: full supplementary tables (S1–S13).
- `figures/`: main figures (PDF) and supplementary figures S1–S4 (PDF).
- `scripts/`: core analysis scripts used for the revision (P2). They expect a local project root containing the public data-derived input files under `审稿_20261027/analysis/v6/` and a `PROJECT_ROOT` environment variable.

## Data sources

No raw patient-level data are hosted here. All primary data are public or de-identified and are available from the sources below:

- TCGA-LIHC: GDC (https://portal.gdc.cancer.gov/)
- GEO: GSE14520, GSE36376, GSE76427, GSE54236, GSE125449, GSE25097, GSE63898
- PRIDE: PXD006512 (Jiang et al., Nature 2019)
- NCI Proteomic Data Commons: PDC000198 (Gao et al., Cell 2019)
- Human Protein Atlas: https://www.proteinatlas.org/

The commercial tissue microarray (HLivH180Su11) was obtained from Shanghai Outdo Biotech; its ethics documentation is held with the authors and is available on reasonable request (see manuscript Supplementary Ethics).

## Reproducing the main derived outputs

Set `PROJECT_ROOT` to a local directory containing the project inputs, then run the scripts in `scripts/`. The key scripts are:

- `p2_01_03_core.py`: partial correlations, global-factor sensitivity, matched-control Pool A/B
- `p2_04_mde.py`: minimum detectable hazard ratios
- `p2_05_meta.py`: meta-analysis sensitivity (5 vs 3 cohorts; HKSJ)
- `p2_06_clinical.py`: TCGA -01A clinical associations
- `p2_07_delong.R`: paired DeLong comparisons
- `p2_09_gsea_rerun.R`: fgseaSimple rerun (1,000 permutations)
- `sc_hcc_only_sensitivity.R`: HCC-only single-cell sensitivity

## License

Code: MIT License (see `LICENSE`). Derived tables and figures: CC BY 4.0, subject to the terms of the original data sources.
