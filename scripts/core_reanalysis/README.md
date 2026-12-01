# Revision analysis data and source-code candidate

This local candidate supports manuscript PONE-D-26-44485. It has not been published or submitted. It contains the completed reanalysis outputs and replacement table/figure data; formal revised figures and an integrated manuscript are not included.

## Contents and tested checks

- Tables/: Main_Tables.xlsx and S1_Tables.xlsx through S6_Tables.xlsx, their English TSV representations, an editable Word version of the main tables and the 17-case GSE202069 RECIST map.
- plot_data/: patient-level scores, response labels, spatial coordinates and scores, donor-level results, survival curves, confidence limits, risk counts and model summaries. DATA_SOURCE_INDEX.tsv maps files to their source outputs and hashes. UMAP and KM curves were exported from existing objects without refitting.
- analysis_source/scripts/: the analysis code used for the completed spatial, single-cell, TCGA and immunotherapy reanalyses. These copies are unchanged from the completed run.
- analysis_source/lock/: signed signatures, test families, sample maps and required single-cell scope notes. Analysis populations were locked for the reanalysis after earlier results had already been inspected.
- analysis_source/results/: complete machine-readable analysis outputs, including gene-level differential expression. Score-level tests have 515 registered entries: 481 estimated and 34 not estimable. Gene and per-section spatial tests have separate correction scopes.
- analysis_source/qa/: supplied R/Python version records and selected independent checks from the completed computation.
- scripts/verify_derived_results.py: standard-library-only checks for patient uniqueness, RECIST mapping, all registered BH corrections and all eight primary response AUCs. Run from the extracted archive with `python scripts/verify_derived_results.py`. It writes QA/DERIVED_DATA_QA.json.
- FILE_SHA256.tsv: checksums of supplied files. NA denotes a missing or inestimable quantity and remains distinct from a true zero.

The derived-data verification script has been run successfully in the local revision directory and independently from the extracted candidate. Full raw-input pipeline reproduction in a new analysis directory has **not** been run in this revision-packaging step. Workbook checks and matching hashes certify the stated data/packaging checks, not full scientific or submission closure.

## Raw-input analysis prerequisites

The source code retains its original relative project layout. To reproduce expression processing and models, obtain the public inputs in analysis_source/INPUT_FILES_RELATIVE.tsv, then copy the contents of analysis_source/ into a **new** `<PROJECT>/new/<RUN>/` directory. The project contains `data/`, `new/external_validation/`, the archived Seurat objects, and `new/tcga_patient_level_20260906_v4/` used by the completed analyses. These large inputs and archived objects are not bundled in this candidate. Reconstructing the original Seurat annotation from public matrices is an additional prerequisite for a fully fresh annotation rerun.

The copied code derives PROJECT from its directory location; the R scripts likewise expect execution from `<PROJECT>/new/<RUN>/`. No source-expression matrices, existing results or old analysis directories should be overwritten. A directory with existing model outputs must not be used as a fresh run directory.

The additional object-export script requires explicit HCC_PROJECT_ROOT and HCC_REVISION_EXPORT environment variables, pointing to the existing project and a new output directory. Its portable candidate version removes the original machine-specific fallback directory; the object reading and numerical export operations are unchanged.

The original execution order is freeze.py, spatial.py, scRNA.R, tcga.R and ici.py, followed by audit_tcga.R, audit_results.py, release_tables.py and truth_card.py. The model scripts deliberately stop if an output directory already exists. Inspect the supplied version records before a new execution. The old V4 survival object and scoring inputs are required for the historical KM parity checks.

## Public sources and clinical label evidence

GEO cohorts: [GSE149614](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149614), [GSE238264](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE238264), [GSE140901](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140901), [GSE279750](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279750), [GSE215011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE215011) and [GSE202069](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202069). TCGA-LIHC is described by the [TCGA primary study](https://doi.org/10.1016/j.cell.2017.05.046).

GSE202069 uses Li et al.'s published [Supplemental Table S1](https://cdn-links.lww.com/permalink/hep/h/hep_2023_08_01_yu_hep-22-2164r1_sdc1.xlsx), matching the Label, RECIST.Response and PD1.therapy fields to GEO titles, accessions and TPM columns. The source workbook SHA-256 is f2a0bf565c58356b11812986d1b509d9243c7a9d1b15f6f56add451fcefd9366 (761,708 bytes). All 17 included clinical-label samples match uniquely: 8 responders and 9 nonresponders, including ST8 / GSM6093820 as a nonresponder. The old FAD-derived groups are not used in the current clinical analyses.

GSE140901 primary comparisons retain PR versus PD; SD-inclusive results are secondary. Pathological response in GSE238264 concerns post-neoadjuvant resections. Sampling time remains UNKNOWN where it cannot be verified. The four response cohorts share the 695-gene primary background and measurable signature members; native-background and processing sensitivities are separate. R/NR is a cohort-specific group label, not a harmonized assessment schedule.

## Remaining release work

Integrate the manuscript and figures, verify final numeric citations and line references, complete the fresh raw-input reproduction check, and replace this candidate's status with a verified release version before publication. No repository update or external transfer to a submission system was performed.
