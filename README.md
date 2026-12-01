# CXCL13-Tpex-HCC-niche (PLOS ONE Revision R1 — PONE-D-26-44485)

**Title:** Transcriptional, spatial, and clinical characterization of Tpex-like, CXCL13-associated, and TLS-related immune programs in hepatocellular carcinoma  
**Authors:** Rong Chen, Yaobin He, Youxing Huang, Kairui Liu

## Contents of Reproducibility Archive (`S1_File.zip` & Public Repository)

- `scripts/core_reanalysis/`: Deterministic R scripts executing GSE149614 single-cell T/NK reclustering, `scDblFinder` doublet checks, donor-paired `edgeR` pseudobulk differential expression, GSE238264 disjoint spatial residualization and 9,999-draw Moran spectral randomization, deduplicated TCGA-LIHC (`n = 355`) Cox/spline/CD8 benchmark survival models, and 695-gene common-background clinical ICI analyses (including the 17 published clinical RECIST cases in GSE202069).
- `scripts/agy_r1_enhancements.R`: Deterministic R script for 16-cluster functional marker annotation, non-overlapping 20–22 gene published CD8 reference holdout benchmarks, external 25-patient HCC scRNA-seq validation in GSE151530 (`50,023` HCC cells, `16,400` QC-passed T cells), TCGA-LIHC quartile KM and IQR hazard ratios, and four-cohort DerSimonian–Laird heterogeneity (`I^2`, `tau^2`).
- `scripts/fig_scripts/`: Publication-grade 600 dpi LZW TIFF rendering scripts (`render_main_figs_1_3.R`, `render_main_figs_4_6.R`, `render_supp_figs_S1_S7.R`) and shared plotting primitives (`sci_pub_plot_primitives.R`).
- `scripts/rebuild_all_workbooks_and_tables_agy.py` & `verify_derived_results.py`: Deterministic workbook builders and Benjamini–Hochberg / empirical AUC verification scripts.
- `plot_data/`: Processed score matrices, coordinates, survival curves, and summary tables underlying `Fig 1`–`Fig 6` and `S1 Fig`–`S7 Fig`.
- `tables_tsv/`: Machine-readable TSV exports of all 48 data sheets across `Main_Tables.xlsx` and `S1_Table.xlsx`–`S6_Table.xlsx` (including the 17-sample GSE202069 clinical RECIST mapping).
- `session_info/`: R 4.3.3 session and package version records.
