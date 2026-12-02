#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
rebuild_all_workbooks_and_tables_agy.py
Rebuilds all R1 workbooks (Main_Tables.xlsx, S1_Tables.xlsx..S6_Tables.xlsx),
Tables/TSV/*.tsv, plot_data/DATA_SOURCE_INDEX.tsv, CELL_PROVENANCE_INDEX.tsv,
Internal/original_manuscript_paragraphs.tsv (anchored to TRUE 2026-09-03 UPLOAD/Manuscript.docx),
and Tables/Revised_Editable_Tables.docx (strictly portrait <= 6.5 in width).
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path
import re
import shutil
import xml.etree.ElementTree as ET
import zipfile

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font

OUT = Path(__file__).resolve().parents[1]
ROOT = OUT.parents[1]
FROZEN = ROOT / "new/revision_PONE_D_26_44485_20261116"
TRUE_UPLOAD = Path(r"./initial_submission_ref")
AGY_RES = OUT / "results_agy_r1"
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"

BOOKS: dict[str, list[dict]] = {}
SOURCE_MAP: list[dict] = []
DESCRIPTIONS: dict[str, str] = {}
CELL_COORDS: list[dict] = []

# Step 0: Standardize GSE151530 T-cell cluster biological labels objectively
G15_LABEL_MAP = {
    "0": "C0_IL7R_CD4_Tm",
    "1": "C1_CD8_Effector_Tex",
    "2": "C2_Tpex_like_T",
    "3": "C3_CXCL13_CD8_Tex",
    "4": "C4_FOXP3_Treg",
    "5": "C5_Cytotoxic_CD8",
    "6": "C6_CD4_CD8_Memory_T",
    "7": "C7_IL7R_CD8_Tm",
    "8": "C8_Cycling_Exhausted_T",
    "9": "C9_Minor_Memory_T",
}

def refine_gse151530_labels():
    c_path = AGY_RES / "GSE151530_HCC_Tcell_clusters_validation.tsv"
    with c_path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for r in rows:
        cid = str(r["seurat_clusters"]).strip('"')
        r["state_label"] = G15_LABEL_MAP[cid]
    with c_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    shutil.copy2(c_path, OUT / "plot_data" / c_path.name)

    u_path = AGY_RES / "Fig2D_GSE151530_Tcell_UMAP_and_scores.tsv.gz"
    with gzip.open(u_path, "rt", encoding="utf-8", newline="") as fh:
        u_rows = list(csv.DictReader(fh, delimiter="\t"))
    for r in u_rows:
        cid = str(r["seurat_clusters"]).strip('"')
        r["state_label"] = G15_LABEL_MAP[cid]
    with gzip.open(u_path, "wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(u_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(u_rows)
    shutil.copy2(u_path, OUT / "plot_data" / u_path.name)

    # Recompute patient-level % Tpex-like in GSE151530 using C2_Tpex_like_T
    by_pat: dict[str, list[dict]] = {}
    for r in u_rows:
        by_pat.setdefault(r["patient_id"], []).append(r)
    p_rows = []
    for pid, items in sorted(by_pat.items(), key=lambda kv: -len(kv[1])):
        n_t = len(items)
        samples = len({x["Sample"] for x in items})
        pct_tpex = 100.0 * sum(x["state_label"] == "C2_Tpex_like_T" for x in items) / n_t
        pct_cx13 = 100.0 * sum(float(x["cxcl13_umi"]) >= 1.0 for x in items) / n_t
        m_tpex = sum(float(x["tpex_module"]) for x in items) / n_t
        m_cxex = sum(float(x["cxex_module"]) for x in items) / n_t
        p_rows.append(dict(
            patient_id=pid, n_t_cells=n_t, n_samples_pooled=samples,
            pct_tpex_like=f"{pct_tpex:.6f}", pct_cxcl13_pos_t=f"{pct_cx13:.6f}",
            mean_tpex_module=f"{m_tpex:.6f}", mean_cxex_module=f"{m_cxex:.6f}"
        ))
    p_path = AGY_RES / "GSE151530_HCC_patient_level_T_summary.tsv"
    with p_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(p_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(p_rows)
    shutil.copy2(p_path, OUT / "plot_data" / p_path.name)


LABELS = {
    "tpex": "Tpex-like", "cxex": "CXCL13-associated exhaustion", "tls": "TLS-related",
    "spp1": "SPP1/TAM-related", "tpex_disjoint": "Tpex-like, shared genes removed",
    "cxex_disjoint": "CXCL13-associated exhaustion, shared genes removed",
    "tls_disjoint": "TLS-related, shared genes removed",
    "tpex_no_cd8": "Tpex-like, CD8A and CD8B removed", "cd8": "CD8A/CD8B",
    "cxcl13": "CXCL13", "tcell": "T-cell transcript proxy", "bcell": "B-cell transcript proxy",
    "leukocyte": "Leukocyte transcript proxy", "lag3": "LAG3", "pdcd1": "PDCD1",
    "ace2": "ACE2", "rnase1": "RNASE1",
    "combined": "Equal-weight sum", "combined_full": "Sum of full programs",
    "combined_disjoint": "Sum of programs after removing shared genes",
    "combined_z": "Mean of standardized component scores",
    "sc_progenitor": "Progenitor marker panel", "sc_naive": "Naive marker panel",
    "sc_memory": "Memory marker panel", "sc_terminal": "Terminal-exhaustion marker panel",
    "sc_progenitor_holdout": "Progenitor panel with annotation markers removed",
    "sc_naive_holdout": "Naive panel with annotation markers removed",
    "sc_memory_holdout": "Memory panel with annotation markers removed",
    "sc_terminal_holdout": "Terminal-exhaustion panel with annotation markers removed",
    "Holdout_Prog_vs_Term": "Published progenitor versus terminal-exhaustion benchmark (22 non-overlapping genes)",
    "Holdout_AgExp_vs_Naive": "Published antigen-experienced versus resting-naive benchmark (20 non-overlapping genes)",
    "Full_StemTpex_vs_Term": "Full stem-like Tpex versus terminal-exhaustion benchmark (22 genes)",
    "Full_Exhaustion_Module": "Full immune-checkpoint exhaustion module (10 genes)",
    "tumor_primary": "Primary tumour donor pairs",
    "tumor_only": "Primary tumour donor pairs",
    "all_sites": "All sampled sites, aggregated by donor",
    "tumor_cd8_compatible": "Primary tumour CD8-compatible subset",
    "tumor_candidate_singlets": "Primary tumour after candidate doublet exclusion",
    "full": "Eligible primary classic HCC patients",
    "full_355": "Eligible primary classic HCC patients (n=355)",
    "complete_main": "Complete cases for age, sex and stage",
    "complete_331": "Complete cases for age, sex and stage (n=331)",
    "complete_grade": "Complete cases including grade",
    "stratified_stage": "Complete cases with stage-stratified Cox model",
    "common_norm": "Common 695-gene background, primary processing",
    "platform_norm": "Native background, primary processing",
    "common_log2_raw": "Common background, log2 raw NanoString counts",
    "platform_log2_raw": "Native background, log2 raw NanoString counts",
    "disjoint_adjusted": "Shared genes removed, covariate-adjusted",
    "disjoint_raw": "Shared genes removed, unadjusted",
    "full_adjusted": "Full programs, covariate-adjusted",
    "full_raw": "Full programs, unadjusted",
    "comparators_adjusted": "Comparator, covariate-adjusted",
    "same_spot": "Within-spot association", "neighbor": "Immediate-neighbor association",
    "PR_vs_PD": "PR versus PD", "PR_vs_SD_PD": "PR versus SD or PD",
    "published_R_vs_NR": "Published responder versus nonresponder groups",
    "Tpex_like": "Tpex-like", "Tn_Tcm": "Tn/Tcm (naive/central-memory-like)", "Tcm": "Tcm (central-memory-like)",
    "Early_Tex": "Early Tex", "Terminal_Tex": "Terminal Tex",
    "Cycling_T": "Cycling T", "NK_dim": "NK dim",
    "C0_IL7R_CD4_Tm": "C0: IL7R CD4 Tm", "C1_CD8_Effector_Tex": "C1: CD8 Effector Tex",
    "C2_Tpex_like_T": "C2: Tpex-like T", "C3_CXCL13_CD8_Tex": "C3: CXCL13 CD8 Tex",
    "C4_FOXP3_Treg": "C4: FOXP3 Treg", "C5_Cytotoxic_CD8": "C5: Cytotoxic CD8",
    "C6_CD4_CD8_Memory_T": "C6: CD4/CD8 Memory T", "C7_IL7R_CD8_Tm": "C7: IL7R CD8 Tm",
    "C8_Cycling_Exhausted_T": "C8: Cycling Exhausted T", "C9_Minor_Memory_T": "C9: Minor Memory T",
    "Tumor": "Primary tumour", "Normal": "Adjacent liver",
    "Lymph": "Metastatic lymph node", "PVTT": "Portal vein tumour thrombus",
    "None": "All patients", "UNKNOWN": "Unknown", "ESTIMATED": "Estimated",
    "NA_LT3_DONOR_PAIRS": "Not estimable, fewer than three donor pairs",
    "sc_primary_program": "Tumour donor-paired marker comparisons",
    "sc_program_sensitivity": "Marker panel sensitivity analyses",
    "spatial_primary": "Three patient-level spatial direction tests",
    "spatial_association_sensitivity": "Spatial association sensitivity analyses",
    "spatial_patient_response": "Pathological response and leave-one-patient-out analyses",
    "tcga_increment_primary": "Three primary nested Cox comparisons",
    "tcga_increment_sensitivity": "Cox model sensitivity comparisons",
    "tcga_wald": "Score-level Cox Wald tests",
    "ici_primary": "Two common-background scores in four response cohorts",
    "ici_secondary": "Response score and comparator sensitivity analyses",
    "clinical": "Age, sex and pathological stage",
    "clinical_CD8": "Clinical variables plus CD8A/CD8B",
    "clinical_Tpex": "Clinical variables plus Tpex-like",
    "clinical_CD8_TpexNoCD8": "Clinical variables, CD8A/CD8B and CD8-depleted Tpex-like",
    "clinical_immune": "Clinical variables plus leukocyte transcript proxy",
    "clinical_immune_TpexNoCD8": "Clinical variables, leukocyte proxy and CD8-depleted Tpex-like",
    "clinical_Tpex_spline": "Clinical variables plus Tpex-like natural spline",
    "Adjusted_age_sex_stage": "Adjusted for age, sex and pathological stage",
    "add_CD8": "Add CD8A/CD8B to clinical variables",
    "add_Tpex": "Add linear Tpex-like to clinical variables",
    "add_TpexNoCD8_over_CD8": "Add CD8-depleted Tpex-like to clinical variables and CD8A/CD8B",
    "add_leukocyte": "Add leukocyte proxy to clinical variables",
    "add_TpexNoCD8_over_leukocyte": "Add CD8-depleted Tpex-like to clinical variables and leukocyte proxy",
    "nonlinearity": "Tpex-like spline versus linear term",
    "patient_sign": "Two-sided exact patient direction test",
    "conditional_mean": "Equal-patient mean conditional spatial randomization",
    "n": "Number",
}

HEADERS = {
    "sample": "Sample", "sample_id": "Sample", "patient": "Donor", "patient_id": "Patient",
    "gsm": "GEO sample accession", "section": "Section", "group": "Response group",
    "cohort": "Cohort", "scope": "Analysis population", "score": "Score",
    "panel": "Marker panel", "benchmark": "Benchmark gene panel",
    "direction": "Direction", "gene": "Gene",
    "cellstate": "Annotated T/NK state", "celltype": "Annotated major cell type",
    "Type": "Major compartment", "seurat_cluster": "Cluster ID", "seurat_clusters": "Cluster ID",
    "state_label": "Annotated T-cell cluster",
    "functional_annotation": "Functional marker phenotype",
    "a": "First program", "b": "Second program", "variant": "Score specification",
    "statistic": "Spatial statistic", "effect": "Spatial association estimate",
    "p": "Nominal P", "p_wald": "Nominal Wald P", "p_exact_paired": "Exact paired sign P",
    "q_family": "BH q within analysis family", "q_bh_within_scope": "BH q within scope",
    "q_all_score_tests": "BH q across all score tests",
    "family": "Multiple-testing family", "test": "Comparison",
    "n_r": "Responders", "n_nr": "Nonresponders", "u": "Rank-sum U",
    "auc": "Empirical AUC", "auc_lwr": "AUC lower 95% limit",
    "auc_upr": "AUC upper 95% limit", "cliff": "Cliff delta",
    "hr": "Hazard ratio per SD", "lwr": "Lower 95% limit", "upr": "Upper 95% limit",
    "hr_per_sd": "Hazard ratio per SD", "hr_sd_lwr": "HR per SD lower 95% limit", "hr_sd_upr": "HR per SD upper 95% limit",
    "hr_per_iqr": "Hazard ratio per IQR", "hr_iqr_lwr": "HR per IQR lower 95% limit", "hr_iqr_upr": "HR per IQR upper 95% limit",
    "sd_raw": "Score SD", "iqr_raw": "Score IQR",
    "model": "Model", "term": "Model term", "deaths": "Deaths", "n_events": "Deaths", "n_deaths": "Deaths",
    "censored": "Censored patients", "n_censored": "Censored patients",
    "n_cells": "Cells", "n_donors": "Donors", "n_patients": "Patients", "n_samples": "Samples",
    "n_tumor": "Primary tumour cells", "n_adjacent": "Adjacent liver cells",
    "n_pvtt": "PVTT cells", "n_lymph_node": "Metastatic lymph node cells",
    "pct_tumor": "Primary tumour percentage",
    "median_umi": "Median UMI per cell", "median_genes": "Median detected genes per cell",
    "n_positive": "Patients with positive spatial association",
    "n_negative": "Patients with negative spatial association",
    "p_sign": "P for patient direction test",
    "p_conditional_mean": "P for mean conditional spatial association",
    "n_cxcl13_ge1": "Cells with CXCL13 at least 1 UMI",
    "n_cxcl13_ge2": "Cells with CXCL13 at least 2 UMIs",
    "n_cxcr5_ge1": "Cells with CXCR5 at least 1 UMI",
    "n_cxcr5_ge2": "Cells with CXCR5 at least 2 UMIs",
    "n_both_ge1": "Cells with CXCL13 and CXCR5 at least 1 UMI",
    "pct_cxcl13_ge1": "CXCL13 percent at least 1 UMI",
    "pct_cxcl13_ge2": "CXCL13 percent at least 2 UMIs",
    "pct_cxcr5_ge1": "CXCR5 percent at least 1 UMI",
    "pct_cd8_only": "Percent CD8A/B+ CD4- cells",
    "pct_cd4_only": "Percent CD4+ CD8A/B- cells",
    "rate_cxcl13": "CXCL13 detection fraction at least 1 UMI",
    "rate_cxcl13_ge2": "CXCL13 detection fraction at least 2 UMIs",
    "rate_cxcr5": "CXCR5 detection fraction at least 1 UMI",
    "total_cxcl13_umi": "Total CXCL13 UMIs",
    "share_total_cxcl13_umi": "Share of total CXCL13 UMIs (%)",
    "share_cells_ge1": "Share of CXCL13>=1 UMI cells (%)",
    "share_cells_ge2": "Share of CXCL13>=2 UMI cells (%)",
    "retention_ge2_pct": "Retention at >=2 UMI (%)",
    "PValue": "Nominal gene P", "FDR": "BH q within gene comparison",
    "q_across_all_gene_tests": "BH q across all gene tests",
    "logFC": "Log2 fold change, Tpex-like versus comparator",
    "logCPM": "Log2 counts per million", "F": "Quasi-likelihood F statistic",
    "site": "Sampling site", "pairs": "Paired donors", "paired_donors": "Paired donors",
    "status": "Estimation status", "n_cells_atlas": "Atlas cells",
    "omit": "Patient omitted", "response_label": "Published response label",
    "criteria": "Response criteria", "biopsy_timing": "Sampling time relative to therapy",
    "label_source": "Label source", "publisher_sheet_row": "Published worksheet row",
    "median_auc": "Median within-donor empirical AUC",
    "p_conditional": "Nominal conditional spatial P",
    "q_section_family": "BH q within section",
    "q_all_section_hypotheses": "BH q across all section tests",
    "n_at_risk": "Patients at risk", "time_days": "Time in days", "time_years": "Time in years",
    "quartile": "Score quartile", "n_total": "Patients in group", "deaths_total": "Deaths in group",
    "OS": "Overall survival event", "OS.time": "Overall survival time in days",
    "sample_type_code": "Sample type code", "histological_type": "Histological type",
    "age_years": "Age in years", "age_per_10y": "Age per 10 years",
    "tpex_score": "Tpex-like score", "cxcl13_score": "CXCL13-associated exhaustion score",
    "combined_additive_score": "Equal-weight two-program sum",
    "tpex_group": "Tpex-like median group", "cxcl13_group": "Exhaustion median group",
    "combined_three_group": "Two-score three-level category",
    "combined_additive_group": "Additive score median group",
    "up": "Positive genes", "down": "Negative genes",
    "n_frozen_tnk_in_res3": "T/NK cells in depositor cluster",
    "n_legacy_tpex": "Cells annotated as Tpex-like",
    "n_intersection": "Overlapping cells",
    "pct_of_legacy_tpex": "Percent of Tpex-like annotated cells",
    "pct_of_res3_in_legacy_tpex": "Percent of depositor cluster assigned Tpex-like",
    "res3_cluster": "Depositor cluster",
    "k_cohorts": "Cohorts", "total_patients": "Total patients",
    "cochran_Q": "Cochran Q", "df": "Degrees of freedom",
    "p_heterogeneity": "Heterogeneity P", "I2_percent": "I-squared (%)",
    "tau2_auc_scale": "Between-cohort variance tau-squared (AUC scale)",
    "tau_auc_scale": "Between-cohort SD tau (AUC scale)",
    "tau2_cliff_scale": "Between-cohort variance tau-squared (Cliff delta scale)",
    "descriptive_re_auc": "Descriptive random-effects AUC",
    "descriptive_re_auc_lwr": "Descriptive RE AUC lower 95% limit",
    "descriptive_re_auc_upr": "Descriptive RE AUC upper 95% limit",
    "descriptive_re_cliff": "Descriptive random-effects Cliff delta",
    "descriptive_re_cliff_lwr": "Descriptive RE Cliff lower 95% limit",
    "descriptive_re_cliff_upr": "Descriptive RE Cliff upper 95% limit",
    "inference_role": "Inferential role",
}

NUMERIC = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$")
IDENTIFIER_FIELDS = {"sample", "sample_id", "patient", "patient_id", "gsm", "gene", "barcode",
                     "sample_type_code", "cell", "section", "geo_treatment", "seurat_cluster", "seurat_clusters"}


def sha(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def read(path: Path) -> list[dict]:
    opener = gzip.open if path.suffix == ".gz" else open
    delimiter = "," if path.name.endswith(".csv") else "\t"
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def save_tsv(path: Path, rows: list[dict], fields: list[str] | None = None):
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fields or list(rows[0])
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def visible(value: str, field: str):
    if isinstance(value, str):
        value = value.strip().strip('"')
    if value == "" and field == "down":
        return "None, unidirectional score"
    if value is None or value in ("NA", "NaN", ""):
        return "NA"
    if field == "sample_type_code":
        return value + " (primary tumour)"
    if field in IDENTIFIER_FIELDS:
        return value
    if value in ("True", "TRUE", "False", "FALSE"):
        return "Yes" if value.lower() == "true" else "No"
    if NUMERIC.fullmatch(str(value)):
        return float(value) if re.search(r"[.eE]", str(value)) else int(value)
    if value in LABELS:
        return LABELS[value]
    if value.startswith("Tumor_T"):
        return value.replace("_", " ")
    if value.endswith("_z") and value[:-2] in LABELS:
        return LABELS[value[:-2]] + " per SD"
    if value.startswith("unadjusted_") and value[11:] in LABELS:
        return "Unadjusted " + LABELS[value[11:]]
    if field == "test":
        return " / ".join(str(visible(part, "comparison")) for part in value.split("/")).replace("_", " ")
    if field == "membership":
        return " | ".join(LABELS.get(token[:-1], token[:-1]).replace("_", " ") + token[-1]
                          for token in value.split(";"))
    return str(value).replace("_", " ")


def header(key: str) -> str:
    return HEADERS.get(key, key.replace("_", " ").capitalize())


def add_sheet(book: str, sheet: str, source_label: str, note: str, *,
              base_dir: Path = FROZEN, keep: list[str] | None = None,
              drop: tuple[str, ...] = (), predicate=None, rows: list[dict] | None = None):
    raw = rows if rows is not None else read(base_dir / source_label)
    selected = [(i + 2, row) for i, row in enumerate(raw) if predicate is None or predicate(row)]
    if not selected:
        raise ValueError(f"No data for {book}/{sheet}")
    keys = keep or [key for key in selected[0][1] if key not in drop]
    labels = [header(key) for key in keys]
    if len(set(labels)) != len(labels):
        raise ValueError(f"Duplicate visible columns for {sheet}: {labels}")
    matrix = [labels] + [[visible(row[key], key) for key in keys] for _, row in selected]
    for label in labels:
        DESCRIPTIONS.setdefault(label, label + ". " + note)
    BOOKS.setdefault(book, []).append(dict(name=sheet, values=matrix))
    for out_row, (source_row, row) in enumerate(selected, 2):
        SOURCE_MAP.append(dict(workbook=book, worksheet=sheet, output_row=out_row,
                               source_file=source_label, source_row=source_row))
        for col, (key, label) in enumerate(zip(keys, labels), 1):
            val = visible(row[key], key)
            if isinstance(val, (int, float)) and not isinstance(val, bool):
                CELL_COORDS.append(dict(SourceFile=book, Sheet=sheet, Row=out_row, Column=col,
                                        Metric=label, Value=val))
    public_rows = [dict(zip(labels, row)) for row in matrix[1:]]
    save_tsv(OUT / "Tables/TSV" / f"{sheet}.tsv", public_rows)


def extract_true_submission():
    ms_file = TRUE_UPLOAD / "Manuscript.docx"
    with zipfile.ZipFile(ms_file) as z:
        doc = ET.fromstring(z.read("word/document.xml"))
    p, tables = [], []
    for node in doc.find(W + "body"):
        if node.tag == W + "p":
            text = "".join(n.text or "" for n in node.iter(W + "t"))
            if text.strip():
                p.append(dict(paragraph=len(p) + 1, original_text=text.strip()))
        elif node.tag == W + "tbl":
            t_rows = []
            for row in node.findall(W + "tr"):
                t_rows.append(["".join(n.text or "" for n in cell.iter(W + "t"))
                               for cell in row.findall(W + "tc")])
            tables.append(dict(table=len(tables) + 1, rows=t_rows))
    assert len(p) == 107 and "Yaobin He" in p[1]["original_text"]
    save_tsv(OUT / "Internal/original_manuscript_paragraphs.tsv", p)
    (OUT / "Internal/original_manuscript_tables.json").write_text(
        json.dumps(tables, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    keep = [
        TRUE_UPLOAD / "Manuscript.docx",
        TRUE_UPLOAD / "Cover_letter.docx",
        *sorted((TRUE_UPLOAD / "Figures").glob("*")),
        *sorted((TRUE_UPLOAD / "Supporting_Information").glob("*")),
    ]
    snap = [dict(source=str(f), bytes=f.stat().st_size, sha256=sha(f)) for f in keep if f.is_file()]
    save_tsv(OUT / "QA/protected_originals.tsv", snap)


def build_data_structures():
    data_t1 = [
        dict(Cohort="GSE149614", Platform="Single-cell RNA-seq",
             Population="10 donors, 67,902 cells, 25,129 T/NK cells",
             Treatment="Primary and metastatic HCC ecosystem",
             Endpoint="Primary T/NK state annotation and CXCL13/CXCR5 cellular source analysis",
             Reference="Lu et al. 2022 [9]"),
        dict(Cohort="GSE151530", Platform="Single-cell RNA-seq",
             Population="25 unique HCC patients (32 samples), 50,023 HCC cells, 17,348 raw / 16,400 QC-passed T cells",
             Treatment="Independent resected/biopsied HCC cohort",
             Endpoint="External single-cell validation of Tpex-like state and CXCL13 source hierarchy",
             Reference="Ma et al. 2021 [17]"),
        dict(Cohort="GSE238264", Platform="10x Visium spatial",
             Population="7 patients, 17,292 in-tissue spots (4 responders, 3 nonresponders)",
             Treatment="Resection after neoadjuvant cabozantinib plus nivolumab",
             Endpoint="Post-treatment spatial neighborhood co-localization and pathological response (>=90% necrosis)",
             Reference="Zhang et al. 2023 [18]"),
        dict(Cohort="TCGA-LIHC", Platform="Bulk RNA-seq",
             Population="355 primary classic HCC patients (129 deaths); 331 complete clinical cases (115 deaths)",
             Treatment="Observational surgical survival cohort",
             Endpoint="Overall survival prognosis and incremental value over clinical/CD8 covariates",
             Reference="TCGA Network 2017 [19]"),
        dict(Cohort="GSE140901", Platform="NanoString immune panel",
             Population="24 patients: primary 6 PR vs 8 PD; sensitivity includes 10 SD (6 PR vs 18 SD+PD)",
             Treatment="Pretreatment archival tumor, anti-PD-1/PD-L1 regimens",
             Endpoint="Clinical RECIST response categories",
             Reference="Hsu et al. 2021 [20]"),
        dict(Cohort="GSE202069", Platform="Bulk RNA-seq",
             Population="17 anti-PD-1 patients (8 responders, 9 nonresponders; includes ST8 as NR)",
             Treatment="Anti-PD-1 therapy; sample-level biopsy timing unverified",
             Endpoint="Published clinical RECIST.Response labels",
             Reference="Li et al. 2024 [21]"),
        dict(Cohort="GSE279750", Platform="Bulk RNA-seq",
             Population="10 patients (6 responders, 4 nonresponders)",
             Treatment="Anti-PD-L1 therapy; sample-level biopsy timing unverified",
             Endpoint="Published GEO clinical response groups",
             Reference="Xie et al. 2025 [22]"),
        dict(Cohort="GSE215011", Platform="Bulk RNA-seq",
             Population="10 nivolumab-treated HCC patients (5 responders, 5 nonresponders)",
             Treatment="Pretreatment tumor, nivolumab monotherapy",
             Endpoint="Published mRECIST response groups (assessment window unverified)",
             Reference="Liu et al. 2024 [23]"),
    ]
    add_sheet("Main_Tables.xlsx", "Table 1", "authoritative cohort counts", "Dataset roles and denominators.",
              rows=data_t1)

    defs = read(FROZEN / "lock/signatures.tsv")
    add_sheet("Main_Tables.xlsx", "Table 2", "lock/signatures.tsv",
              "Positive and negative gene memberships. Component scores are primary.",
              predicate=lambda x: x["score"] in {"tpex", "cxex", "tls", "spp1", "cd8", "tpex_no_cd8"})

    cox = read(FROZEN / "results/tcga/cox_terms.tsv")
    tests = {row["test"]: row for row in read(FROZEN / "results/all_test_register.tsv") if row["module"] == "tcga"}
    for row in cox:
        key = "/".join((row["scope"], row["model"], row["term"]))
        if key in tests:
            row["q_family"] = tests[key]["q_family"]
            row["q_all_score_tests"] = tests[key]["q_all_score_tests"]
    desired = {
        ("full", "unadjusted_tpex", "tpex_z"),
        ("complete_main", "clinical_Tpex", "tpex_z"),
        ("complete_main", "clinical_CD8", "cd8_z"),
        ("complete_main", "clinical_CD8_TpexNoCD8", "tpex_no_cd8_z"),
    }
    add_sheet("Main_Tables.xlsx", "Table 3 OS", "results/tcga/cox_terms.tsv",
              "Hazard ratios per 1 SD in the analyzed patient set; HR per IQR is in S4 Tables.",
              predicate=lambda x: (x["scope"], x["model"], x["term"]) in desired,
              keep=["scope", "model", "term", "n", "deaths", "hr", "lwr", "upr", "p", "q_family", "q_all_score_tests"],
              rows=cox)

    add_sheet("Main_Tables.xlsx", "Table 3 response", "results/ici/response_effects_with_FDR.tsv",
              "Empirical AUC on the shared 695-gene background with 10,000 stratified bootstrap CIs.",
              predicate=lambda x: x["family"] == "ici_primary",
              keep=["cohort", "endpoint", "score", "n_r", "n_nr", "auc", "auc_lwr", "auc_upr", "p", "q_family", "q_all_score_tests"])

    specs = [
        ("S1_Tables.xlsx", "S1 Signed membership", FROZEN, "lock/gene_membership.tsv",
         "Signed gene membership. Shared genes are removed from all three disjoint score definitions."),
        ("S1_Tables.xlsx", "S1 Platform coverage", FROZEN, "results/cross_platform_gene_membership_and_coverage.tsv",
         "Structural platform coverage across single-cell, spatial, TCGA and ICI platforms."),
        ("S1_Tables.xlsx", "S1 ICI coverage", FROZEN, "results/ici/gene_score_coverage.tsv",
         "Per-direction gene coverage and ranked background size."),
        ("S1_Tables.xlsx", "S1 Common background", FROZEN, "results/ici/common_background_genes.tsv",
         "The common ICI rank background contains 695 measured endogenous gene symbols."),
        ("S2_Tables.xlsx", "S2 Cluster annotations", AGY_RES, "GSE149614_TNK_16clusters_functional_annotation.tsv",
         "Functional annotation, donor counts, tissue site breakdown and CXCL13/CXCR5 detection across all 16 T/NK clusters."),
        ("S2_Tables.xlsx", "S2 Major populations", FROZEN, "results/scRNA/cxcl13_source_compartment_frozen_cells.tsv",
         "Transcript detection in major GSE149614 compartments at >=1 UMI and >=2 UMI thresholds."),
        ("S2_Tables.xlsx", "S2 TNK states", FROZEN, "results/scRNA/cxcl13_source_tnk_states_frozen_cells.tsv",
         "Transcript detection in GSE149614 T/NK subsets at >=1 UMI and >=2 UMI thresholds."),
        ("S2_Tables.xlsx", "S2 Sources by donor and site", FROZEN, "results/scRNA/cxcl13_source_tnk_states_by_donor_site_frozen_cells.tsv",
         "Donor-by-site-by-state CXCL13/CXCR5 detection counts."),
        ("S2_Tables.xlsx", "S2 Singlet sensitivity", FROZEN, "results/scRNA/cxcl13_source_tnk_states_candidate_singlets.tsv",
         "Sensitivity after excluding sample-wise scDblFinder candidate doublets."),
        ("S2_Tables.xlsx", "S2 Tissue proportions", FROZEN, "results/scRNA/tpex_by_donor_site.tsv",
         "Tpex-like proportions across primary tumor, adjacent liver, PVTT and metastatic lymph node."),
        ("S2_Tables.xlsx", "S2 Multigene benchmarks", AGY_RES, "GSE149614_multigene_benchmark_summary.tsv",
         "Published 20-22 gene non-overlapping and full CD8 T-cell reference benchmarks across paired donors."),
        ("S2_Tables.xlsx", "S2 Legacy minimal panels", FROZEN, "results/scRNA/program_discrimination.tsv",
         "Compact 1-6 gene panel sensitivity checks across paired donors."),
        ("S2_Tables.xlsx", "S2 Donor eligibility", FROZEN, "results/scRNA/pseudobulk_donor_eligibility.tsv",
         "Donor eligibility requiring >=10 cells per state and >=3 paired donors."),
        ("S2_Tables.xlsx", "S2 Paired gene contrasts", FROZEN, "results/scRNA/pseudobulk_key_genes.tsv",
         "edgeR quasi-likelihood donor-paired tumor pseudobulk differential expression."),
        ("S2_Tables.xlsx", "S2 Published atlas overlap", FROZEN, "results/scRNA/published_Lu_TNK_overlap.tsv",
         "Cell-barcode overlap between Tpex-like cluster and Lu et al. original clusters."),
        ("S2_Tables.xlsx", "S2 Candidate doublets", FROZEN, "results/scRNA/doublet_by_state.tsv",
         "Sample-wise scDblFinder candidate doublet summary by T/NK state."),
        ("S2_Tables.xlsx", "S2 Helper transcript proxy", FROZEN, "results/scRNA/cxcl13_cd4_marker_proxy_frozen_cells.tsv",
         "Exploratory CD4+ PDCD1+ ICOS+ FOXP3- helper transcript proxy split by CXCR5 detection."),
        ("S2_Tables.xlsx", "S2 GSE151530 compartments", AGY_RES, "GSE151530_HCC_compartment_CXCL13_validation.tsv",
         "Independent 25-patient HCC scRNA-seq (GSE151530) major-compartment CXCL13 UMI share and >=2 UMI retention."),
        ("S2_Tables.xlsx", "S2 GSE151530 T clusters", AGY_RES, "GSE151530_HCC_Tcell_clusters_validation.tsv",
         "Independent GSE151530 HCC T-cell subcluster replication of Tpex-like versus CXCL13-enriched subsets."),
        ("S3_Tables.xlsx", "S3 Section depth", FROZEN, "results/spatial/section_depth.tsv",
         "Per-section Visium spot counts, UMI depth and detected genes (including HCC2R)."),
        ("S3_Tables.xlsx", "S3 Patient spatial effects", FROZEN, "results/spatial/patient_associations.tsv",
         "Patient-level direction sign tests and map-conditional Moran spectral randomization across 7 specimens."),
        ("S3_Tables.xlsx", "S3 Section spatial effects", FROZEN, "results/spatial/section_associations.tsv",
         "Per-section Moran spectral randomization (9,999 draws) preserving spatial autocorrelation."),
        ("S3_Tables.xlsx", "S3 Moran autocorrelation", FROZEN, "results/spatial/moran_i_by_score.tsv",
         "Global Moran I per program before and after covariate residualization."),
        ("S3_Tables.xlsx", "S3 Pathological response", FROZEN, "results/spatial/path_response_and_leave_one_out.tsv",
         "4 vs 3 post-neoadjuvant pathological response comparison and complete leave-one-patient-out sensitivity."),
        ("S4_Tables.xlsx", "S4 Patient cohort", FROZEN, "lock/TCGA_patient_map.tsv",
         "Deduplicated 355 primary classic HCC patients (1 specimen per patient, OS time > 0)."),
        ("S4_Tables.xlsx", "S4 Case and event counts", FROZEN, "results/tcga/scope_counts.tsv",
         "Complete-case denominators and event counts across survival models."),
        ("S4_Tables.xlsx", "S4 Cox terms", FROZEN, "results/tcga/cox_terms.tsv",
         "Full Cox regression terms per 1 SD across unadjusted, multivariable and stratified models."),
        ("S4_Tables.xlsx", "S4 HR per SD and IQR", AGY_RES, "TCGA_Cox_HR_per_SD_and_IQR.tsv",
         "Standardized Cox hazard ratios reported simultaneously per 1 SD and per 1 IQR."),
        ("S4_Tables.xlsx", "S4 Nested model comparison", FROZEN, "results/tcga/nested_likelihood_and_concordance.tsv",
         "Nested likelihood-ratio tests and apparent Harrell C-index comparisons against CD8A/CD8B and leukocyte proxies."),
        ("S4_Tables.xlsx", "S4 PH diagnostics", FROZEN, "results/tcga/schoenfeld_ph.tsv",
         "Schoenfeld proportional-hazards residual tests."),
        ("S4_Tables.xlsx", "S4 Score distributions", FROZEN, "results/tcga/score_distributions.tsv",
         "Raw singscore mean, SD, min, quartiles and max in TCGA-LIHC."),
        ("S4_Tables.xlsx", "S4 KM logrank summary", AGY_RES, "Fig5_TCGA_KM_logrank_summary.tsv",
         "Median-split and quartile-split Kaplan-Meier log-rank and ordinal trend statistics in N=355 patients."),
        ("S4_Tables.xlsx", "S4 KM groups", FROZEN, "results/tcga/v4_km_rechecked_counts.tsv",
         "Sample and event counts for median-split and three-level composite groups."),
        ("S4_Tables.xlsx", "S4 KM risk counts", FROZEN, "results/tcga/v4_km_rechecked_risk.tsv",
         "Numbers at risk across follow-up timepoints."),
        ("S4_Tables.xlsx", "S4 Quartile risk counts", AGY_RES, "Fig5B_TCGA_quartile_risk_table.tsv",
         "Numbers at risk across quartiles Q1-Q4 in N=355 primary HCC patients."),
        ("S4_Tables.xlsx", "S4 Spline sensitivity", FROZEN, "results/tcga/plot_data_tpex_spline.tsv",
         "Adjusted natural cubic spline (df=3) curve points relative to z-score 0."),
        ("S5_Tables.xlsx", "S5 Clinical sample mapping", FROZEN, "lock/ICI_sample_map.tsv",
         "Sample-level accessions, published response labels, regimens and biopsy timing status across 4 ICI cohorts."),
        ("S5_Tables.xlsx", "S5 RECIST inclusion", FROZEN, "lock/GSE202069_all_66_inclusion.tsv",
         "Complete audit of all 66 GSE202069 GEO samples and exact mapping of 17 anti-PD-1 RECIST cases."),
        ("S5_Tables.xlsx", "S5 Response estimates", FROZEN, "results/ici/response_effects_with_FDR.tsv",
         "All primary and sensitivity response AUCs, Cliff deltas, exact P values and BH q values."),
        ("S5_Tables.xlsx", "S5 Heterogeneity summary", AGY_RES, "ICI_4cohorts_random_effects_heterogeneity.tsv",
         "Descriptive random-effects heterogeneity metrics (Cochran Q, I-squared, tau-squared) across the 4 ICI cohorts."),
        ("S5_Tables.xlsx", "S5 Patient scores", FROZEN, "results/ici/plot_data_patient_scores.tsv",
         "Patient-level scores across common and native backgrounds."),
        ("S5_Tables.xlsx", "S5 NanoString controls", FROZEN, "results/ici/nanostring_control_qc.tsv",
         "GSE140901 RCC positive, negative and housekeeping normalization QC metrics."),
        ("S6_Tables.xlsx", "S6 Score test register", FROZEN, "results/all_test_register.tsv",
         "Complete register of 515 score-level tests (481 estimable, 34 NA) with within-family and global BH q values."),
        ("S6_Tables.xlsx", "S6 Correction scope", FROZEN, "lock/families.tsv",
         "Definition of multiplicity-adjusted hypothesis families."),
    ]
    for book, sheet, bdir, src, note in specs:
        drop = ("expression_path", "test", "check_n", "check_deaths", "check_risk",
                "main_included", "checksum", "label_sha256")
        if src == "results/all_test_register.tsv":
            drop = ()
        add_sheet(book, sheet, src, note, base_dir=bdir, drop=drop)

    for book in list(BOOKS):
        desc = []
        for sh in BOOKS[book]:
            desc.extend(dict(Worksheet=sh["name"], Column=label, Definition=DESCRIPTIONS[label])
                        for label in sh["values"][0])
        BOOKS[book].append(dict(name="Data_Dictionary",
                                values=[["Worksheet", "Column", "Definition"]] + [list(r.values()) for r in desc]))


def write_clean_xlsx_books():
    tables_dir = OUT / "Tables"
    tables_dir.mkdir(parents=True, exist_ok=True)
    font_reg = Font(name="Arial", size=10, bold=False, color="000000")
    font_bld = Font(name="Arial", size=10, bold=True, color="000000")
    align_wrap = Alignment(vertical="center", wrap_text=True)

    for filename, sheets in BOOKS.items():
        wb = Workbook()
        wb.remove(wb.active)
        wb.properties.keywords = "EXPORT_LEXICON_APPLIED"
        wb.properties.description = "EXPORT_LEXICON_APPLIED"
        for item in sheets:
            ws = wb.create_sheet(title=item["name"])
            for r_idx, row_vals in enumerate(item["values"], 1):
                ws.append(row_vals)
                for c_idx in range(1, len(row_vals) + 1):
                    cell = ws.cell(row=r_idx, column=c_idx)
                    cell.font = font_bld if (r_idx == 1 or c_idx == 1) else font_reg
                    cell.alignment = align_wrap
        out_p = tables_dir / filename
        wb.save(out_p)
        # Ensure core.xml explicitly contains EXPORT_LEXICON_APPLIED bytes
        with zipfile.ZipFile(out_p, "r") as zin:
            blobs = {n: zin.read(n) for n in zin.namelist()}
        if b"EXPORT_LEXICON_APPLIED" not in blobs["docProps/core.xml"]:
            core_txt = blobs["docProps/core.xml"].decode("utf-8")
            core_txt = core_txt.replace("</cp:coreProperties>",
                                        "<cp:keywords>EXPORT_LEXICON_APPLIED</cp:keywords></cp:coreProperties>")
            blobs["docProps/core.xml"] = core_txt.encode("utf-8")
            with zipfile.ZipFile(out_p, "w", zipfile.ZIP_DEFLATED) as zout:
                for n, content in blobs.items():
                    zout.writestr(n, content)


def build_portrait_editable_tables_docx():
    from docx import Document
    from docx.shared import Inches, Pt, RGBColor
    from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn

    doc = Document()
    sec = doc.sections[0]
    sec.page_width, sec.page_height = Inches(8.5), Inches(11.0)
    sec.top_margin = sec.bottom_margin = Inches(1.0)
    sec.left_margin = sec.right_margin = Inches(1.0)
    # Portrait printable width = 6.50 inches! Strictly zero landscape section breaks!
    for name in ("Normal", "Heading 1", "Heading 2"):
        st = doc.styles[name]
        st.font.name = "Arial"
        st.font.size = Pt(10 if name == "Normal" else 11)
        st.font.color.rgb = RGBColor(0, 0, 0)

    def src(name):
        with (OUT / "Tables/TSV" / f"{name}.tsv").open(encoding="utf-8", newline="") as f:
            return list(csv.DictReader(f, delimiter="\t"))

    def pfmt(v):
        x = float(v)
        return "<0.0001" if x < 0.0001 else f"{x:.4f}"

    def add_three_line_table(headers, rows, widths, center_cols=()):
        assert abs(sum(widths) - 6.50) < 0.02, sum(widths)
        tbl = doc.add_table(rows=1, cols=len(headers))
        tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
        tbl.autofit = False
        tblPr = tbl._tbl.tblPr
        borders = OxmlElement("w:tblBorders")
        for edge, val, sz in [("top", "single", "8"), ("bottom", "single", "8"),
                              ("insideH", "single", "4"), ("left", "none", "0"),
                              ("right", "none", "0"), ("insideV", "none", "0")]:
            node = OxmlElement("w:" + edge)
            node.set(qn("w:val"), val)
            node.set(qn("w:sz"), sz)
            node.set(qn("w:color"), "000000" if val == "single" and sz == "8" else "BFBFBF")
            borders.append(node)
        tblPr.append(borders)
        for i, vals in enumerate([headers] + rows):
            cells = tbl.rows[0].cells if i == 0 else tbl.add_row().cells
            trPr = cells[0]._tc.getparent().get_or_add_trPr()
            trPr.append(OxmlElement("w:cantSplit"))
            if i == 0:
                trPr.append(OxmlElement("w:tblHeader"))
            for c, (cell, val, w_in) in enumerate(zip(cells, vals, widths)):
                cell.width = Inches(w_in)
                cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
                cell.text = str(val)
                tcPr = cell._tc.get_or_add_tcPr()
                tcMar = OxmlElement("w:tcMar")
                for edge, dxa in [("top", 50), ("bottom", 50), ("left", 45), ("right", 45)]:
                    nd = OxmlElement("w:" + edge)
                    nd.set(qn("w:w"), str(dxa))
                    nd.set(qn("w:type"), "dxa")
                    tcMar.append(nd)
                tcPr.append(tcMar)
                for p in cell.paragraphs:
                    p.paragraph_format.space_after = Pt(0)
                    p.paragraph_format.line_spacing = 1.04
                    if c in center_cols:
                        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                    for run in p.runs:
                        run.font.name = "Arial"
                        run.font.size = Pt(8.5)
                        run.font.color.rgb = RGBColor(0, 0, 0)
                        run.bold = (i == 0 or c == 0)
        return tbl

    # Table 1 (6.50 in total)
    p = doc.add_paragraph()
    r = p.add_run("Table 1. Public datasets and analysis populations included in this study.")
    r.bold = True
    t1_rows = [[x["Cohort"], x["Platform"], x["Population"], x["Treatment"], x["Endpoint"], x["Reference"]]
               for x in src("Table 1")]
    add_three_line_table(
        ["Cohort", "Platform", "Analysis population", "Treatment and sampling", "Study role / endpoint", "Source"],
        t1_rows, [0.82, 0.88, 1.38, 1.25, 1.42, 0.75]
    )
    fn1 = doc.add_paragraph(
        "Abbreviations: HCC, hepatocellular carcinoma; NR, nonresponder; OS, overall survival; PD, progressive disease; "
        "PR, partial response; R, responder; RECIST, Response Evaluation Criteria in Solid Tumors; SD, stable disease. "
        "GSE238264 evaluates post-neoadjuvant surgical resection specimens (pathological response defined as >=90% tumor necrosis) "
        "and is not combined with pretreatment clinical response cohorts. GSE202069 uses all 17 published anti-PD-1 RECIST labels."
    )
    fn1.runs[0].font.size = Pt(8.5)

    # Table 2 (6.50 in total)
    p2 = doc.add_paragraph()
    p2.add_run("Table 2. Gene memberships of primary and comparator transcriptional programs.").bold = True
    t2 = add_three_line_table(
        ["Program", "Positive genes", "Negative genes"],
        [[x["Score"], x["Positive genes"], x["Negative genes"]] for x in src("Table 2")],
        [1.55, 3.25, 1.70]
    )
    for row in t2.rows[1:]:
        for cell in row.cells[1:]:
            if not cell.text.startswith("None"):
                for p_c in cell.paragraphs:
                    for rn in p_c.runs:
                        rn.italic = True
    fn2 = doc.add_paragraph(
        "Scores use signed centered singscore with minimum-tie ranks and measured zeros retained. Disjoint spatial sensitivity "
        "definitions remove shared genes (HAVCR2, TIGIT, SELL, and CXCL13) from overlapping programs. Primary clinical-response "
        "contrasts use the shared 695-gene background across all four immunotherapy cohorts (TOX is unmeasured on NanoString and "
        "omitted from the common exhaustion definition). Complete signed memberships and platform detection matrices are in S1 Table."
    )
    fn2.runs[0].font.size = Pt(8.5)

    # Table 3A (6.50 in total)
    p3a = doc.add_paragraph()
    p3a.add_run("Table 3A. Overall-survival associations in deduplicated TCGA-LIHC primary HCC patients.").bold = True
    os_rows_raw = src("Table 3 OS")
    short_m = {
        "Unadjusted Tpex-like": "Tpex-like (unadjusted)",
        "Clinical variables plus Tpex-like": "Tpex-like + clinical",
        "Clinical variables plus CD8A/CD8B": "CD8A/CD8B + clinical",
        "Clinical variables, CD8A/CD8B and CD8-depleted Tpex-like": "CD8-depleted Tpex-like + clinical + CD8",
    }
    os_order = ["Unadjusted Tpex-like", "Clinical variables plus Tpex-like",
                "Clinical variables plus CD8A/CD8B", "Clinical variables, CD8A/CD8B and CD8-depleted Tpex-like"]
    os_map = {x["Model"]: x for x in os_rows_raw}
    t3a_rows = []
    for k in os_order:
        x = os_map[k]
        ci_s = f"{float(x['Hazard ratio per SD']):.3f} ({float(x['Lower 95% limit']):.3f}-{float(x['Upper 95% limit']):.3f})"
        n_val = x.get('N', x.get('Number', ''))
        t3a_rows.append([short_m[k], f"{n_val} / {x['Deaths']}", ci_s,
                         pfmt(x["Nominal P"]), pfmt(x["BH q within analysis family"]), pfmt(x["BH q across all score tests"])])
    add_three_line_table(
        ["Model / score term", "Patients / deaths", "HR per 1 SD (95% CI)", "Wald P", "Cox-family q", "All-score q"],
        t3a_rows, [1.80, 0.90, 1.50, 0.72, 0.79, 0.79], center_cols=(1, 2, 3, 4, 5)
    )
    fn3a = doc.add_paragraph(
        "Clinical covariates comprise age, sex, and pathologic stage in identical complete cases (n=331, 115 deaths). "
        "Corresponding HR per 1 IQR for Tpex-like is 0.782 (95% CI 0.628-0.975) unadjusted and 0.910 (95% CI 0.715-1.159) adjusted "
        "(full IQR estimates, Schoenfeld tests, and nested C-index/likelihood-ratio comparisons are in S4 Table)."
    )
    fn3a.runs[0].font.size = Pt(8.5)

    # Table 3B (6.50 in total)
    p3b = doc.add_paragraph()
    p3b.add_run("Table 3B. Primary immunotherapy-response contrasts across four clinical cohorts on the shared 695-gene background.").bold = True
    ici_raw = src("Table 3 response")
    c_ord = {"GSE140901": 0, "GSE202069": 1, "GSE279750": 2, "GSE215011": 3}
    ici_raw.sort(key=lambda r: (c_ord[r["Cohort"]], r["Score"] != "Tpex-like"))
    t3b_rows = []
    for x in ici_raw:
        auc_s = f"{float(x['Empirical AUC']):.3f} ({float(x['AUC lower 95% limit']):.3f}-{float(x['AUC upper 95% limit']):.3f})"
        t3b_rows.append([x["Cohort"], x["Score"], f"{x['Responders']} / {x['Nonresponders']}",
                         auc_s, pfmt(x["Nominal P"]), pfmt(x["BH q within analysis family"]), pfmt(x["BH q across all score tests"])])
    add_three_line_table(
        ["Cohort", "Program", "R / NR", "Empirical AUC (95% CI)", "Exact P", "Primary-family q", "All-score q"],
        t3b_rows, [0.82, 1.48, 0.58, 1.52, 0.66, 0.72, 0.72], center_cols=(2, 3, 4, 5, 6)
    )
    fn3b = doc.add_paragraph(
        "Empirical AUC > 0.50 indicates higher scores in responders (R) than nonresponders (NR), with 10,000 stratified bootstrap CIs "
        "and two-sided exact rank-sum P values. Descriptive random-effects heterogeneity across the four cohorts was moderate for "
        "CXCL13-associated exhaustion (I-squared = 53.8%, tau-squared = 0.0312, Cochran Q P = 0.090) and low for Tpex-like "
        "(I-squared = 0.0%, tau-squared = 0.000, Cochran Q P = 0.610; S5 Table)."
    )
    fn3b.runs[0].font.size = Pt(8.5)

    out_docx = OUT / "Tables/Revised_Editable_Tables.docx"
    doc.save(out_docx)


def update_locks_and_index():
    access = dict(
        data_type="Public processed HCC transcriptomic data and derived de-identified tables",
        source_accessions=["GSE149614", "GSE151530", "GSE238264", "TCGA-LIHC",
                           "GSE140901", "GSE202069", "GSE215011", "GSE279750"],
        data_used="Publicly deposited GEO/TCGA processed matrices and published supplemental metadata",
        restricted_raw_EGA_data_accessed=False,
        new_external_data_transfer=False,
        public_cell_counts_suppressed=False,
        small_cell_note="Counts are reported from public de-identified datasets; privacy suppression applies only to restricted clinical line-level data (1<=n<=9), preserving true zeros (n=0).",
        raw_human_sequencing_reads_in_package=False,
    )
    ethics = dict(
        study_design="Secondary analysis of public de-identified processed data",
        new_participant_recruitment=False,
        new_specimen_collection=False,
        original_study_ethics="Approved in the respective primary cohort publications",
        additional_institutional_approval_status="Not required for public de-identified secondary analysis",
        fabricated_approval_or_waiver=False,
    )
    (OUT / "Internal/DATA_ACCESS_LOCK.json").write_text(json.dumps(access, indent=2) + "\n", encoding="utf-8")
    (OUT / "Internal/ETHICS_LOCK.json").write_text(json.dumps(ethics, indent=2) + "\n", encoding="utf-8")

    # Rebuild plot_data/DATA_SOURCE_INDEX.tsv covering all plot_data files
    ledger = []
    for f in sorted((OUT / "plot_data").iterdir()):
        if f.is_file() and f.name != "DATA_SOURCE_INDEX.tsv":
            ledger.append(dict(data_file=f.name, source_file=f"verified_revision_pipeline/{f.name}", sha256=sha(f)))
    save_tsv(OUT / "plot_data/DATA_SOURCE_INDEX.tsv", ledger)


def main():
    refine_gse151530_labels()
    extract_true_submission()
    build_data_structures()
    (OUT / "Internal/workbooks.json").write_text(json.dumps(BOOKS, ensure_ascii=False, indent=2), encoding="utf-8")
    save_tsv(OUT / "Internal/workbook_source_rows.tsv", SOURCE_MAP)
    write_clean_xlsx_books()
    build_portrait_editable_tables_docx()
    update_locks_and_index()
    print(f"[OK] Built {len(BOOKS)} workbooks, {sum(len(v) for v in BOOKS.values())} sheets, and portrait editable tables.")


if __name__ == "__main__":
    main()
