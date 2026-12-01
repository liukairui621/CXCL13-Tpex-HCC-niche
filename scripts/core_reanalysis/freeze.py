from collections import Counter
from datetime import datetime, timezone
import csv
import gzip

import h5py
import openpyxl
import pandas as pd

from common import (BASE, EXTERNAL, LOCK, PROJECT, QA, TCGA, json_dump, read_geo_series,
                    read_geo_soft, sha256, signatures, tsv)


def expression_columns(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        return next(csv.reader(handle, delimiter="\t"))[1:]


def make_label(cohort, sample, geo, original, group, primary, source, **terms):
    return dict(cohort=cohort, sample_id=sample, gsm=geo, response_label=original,
                group=group, primary_included=primary, label_source=source, **terms)


def recist_labels():
    workbook = BASE / "inputs/Li2023_publisher_S1.xlsx"
    source = openpyxl.load_workbook(workbook, read_only=True, data_only=True)
    table = source["Table S1"]
    header = next(table.values)
    assert header[0].startswith("Table S1")
    assert next(table.iter_rows(min_row=2, max_row=2, values_only=True))[4] == "RECIST.Response"
    geo = read_geo_soft(EXTERNAL / "meta/GSE202069_family.soft.gz")
    by_sample = {v["title"]: (gsm, v) for gsm, v in geo.items()}
    series = read_geo_series(PROJECT / "data/GSE202069/GSE202069_series_matrix.txt.gz")
    expr = expression_columns(PROJECT / "data/GSE202069/GSE202069_tpm.txt.gz")
    assert len(by_sample) == len(geo) == len(expr) == len(set(expr)) == len(series) == 66
    assert set(expr) == set(by_sample)
    assert dict(zip(series["!Sample_title"], series["!Sample_geo_accession"])) == {
        sid: record[0] for sid, record in by_sample.items()
    }
    pub = {}
    for rownum, row in enumerate(table.iter_rows(min_row=3, values_only=True), 3):
        sample, recist, pd1 = row[0], row[4], row[6]
        assert sample in by_sample and sample not in pub
        pub[sample] = (rownum, recist, pd1)
        assert (pd1 == "Yes") == (recist in {"Responders", "Non-responders"})
    source.close()
    selected = []
    ledger = []
    for sid in expr:
        gsm, record = by_sample[sid]
        excel_row, label, pd1 = pub.get(sid, (None, "UNKNOWN", "UNKNOWN"))
        included = pd1 == "Yes"
        assert included == (record.get("treatment") == "PD1")
        reason = "INCLUDED" if included else ("NON_TUMOR" if record["tissue"] == "Nontumor"
                                              else "NO_PUBLISHED_PD1_RECIST")
        ledger.append(dict(sample_id=sid, gsm=gsm, tissue=record["tissue"],
                           geo_treatment=record.get("treatment", "UNKNOWN"),
                           publisher_sheet_row=excel_row, publisher_label=label,
                           publisher_pd1=pd1, reason=reason))
        if included:
            assert record["tissue"] == "Tumor"
            selected.append(make_label("GSE202069", sid, gsm, label,
                                       "R" if label == "Responders" else "NR", True,
                                       "Li et al. Supplemental Table S1 RECIST.Response, confirmed GEO PD1 and TPM",
                                       treatment="anti-PD-1", biopsy_timing="UNKNOWN",
                                       criteria="RECIST group from publication", publisher_sheet_row=excel_row))
    assert Counter(row["group"] for row in selected) == {"R": 8, "NR": 9}
    assert next(row["gsm"] for row in selected if row["sample_id"] == "ST8") == "GSM6093820"
    tsv(pd.DataFrame(ledger), LOCK / "GSE202069_all_66_inclusion.tsv")
    return selected


def ici_labels():
    selected = recist_labels()
    root = PROJECT / "data/GSE140901"
    series = read_geo_series(root / "GSE140901_series_matrix.txt.gz")
    rcc = {x.name.split("_")[0]: x for x in root.rglob("*.RCC.gz")}
    assert len(rcc) == len(series) == 24 and set(rcc) == set(series["!Sample_geo_accession"])
    assert Counter(series["best_response"]) == {"PR": 6, "PD": 8, "SD": 10}
    for _, row in series.iterrows():
        geo, label = row["!Sample_geo_accession"], row["best_response"]
        selected.append(make_label("GSE140901", row["!Sample_title"].split()[-1], geo, label,
                                   "R" if label == "PR" else "NR", label != "SD",
                                   "GEO best_response and RCC GSM",
                                   treatment="anti-PD-1/PD-L1 based ICI, potentially combination",
                                   biopsy_timing="pretreatment", criteria="GEO best response PR/SD/PD",
                                   expression_path=str(rcc[geo].relative_to(PROJECT))))
    for cohort in ["GSE215011", "GSE279750"]:
        meta = read_geo_soft(EXTERNAL / f"meta/{cohort}_family.soft.gz")
        cols = expression_columns(EXTERNAL / f"processed/{cohort}_expression_matrix.tsv")
        assert len(cols) == len(meta) == 10
        for gsm, record in meta.items():
            if cohort == "GSE215011":
                label, sample = record["title"].split(", ")
                assert label.lower().replace("-", "") == record["group"].lower() and record["tissue"] == "tumor"
                label = record["group"]
                treatment, timing, criteria = "nivolumab", "pretreatment", "mRECIST, interval UNKNOWN"
                source = "GEO group/title; Liu et al. clinical cohort"
            else:
                label = record["patient"]
                assert label == record["title"] and record["tissue"] == "HCC"
                sample = label.replace("Nonresponder", "NR").replace("Responder", "R")
                treatment, timing, criteria = "anti-PD-L1", "UNKNOWN", "GEO response class"
                source = "GEO patient/title; drug from study"
            assert sample in cols and label.lower().startswith(("responder", "nonresponder"))
            selected.append(make_label(cohort, sample, gsm, label,
                                       "R" if label.startswith("Responder") else "NR", True,
                                       source, treatment=treatment, biopsy_timing=timing, criteria=criteria))
    labels = pd.DataFrame(selected).sort_values(["cohort", "sample_id"])
    assert labels["gsm"].is_unique and not labels.duplicated(["cohort", "sample_id"]).any()
    assert labels[labels["primary_included"]].groupby(["cohort", "group"]).size().to_dict() == {
        ("GSE140901", "NR"): 8, ("GSE140901", "R"): 6, ("GSE202069", "NR"): 9,
        ("GSE202069", "R"): 8, ("GSE215011", "NR"): 5, ("GSE215011", "R"): 5,
        ("GSE279750", "NR"): 4, ("GSE279750", "R"): 6}
    tsv(labels, LOCK / "ICI_sample_map.tsv")
    return rcc


def spatial_lock():
    sections = dict(HCC1R=3006, HCC2R=2766, HCC3R=2170, HCC4R=3002,
                    HCC5NR=1320, HCC6NR=2575, HCC7NR=2453)
    items = []
    paths = []
    for section, n in sections.items():
        root = PROJECT / f"data/GSE238264/{section}"
        counts = root / "filtered_feature_bc_matrix.h5"
        coords = root / "spatial/tissue_positions_list.csv"
        with h5py.File(counts) as f:
            barcodes = set(f["matrix/barcodes"].asstr()[:])
        pos = pd.read_csv(coords, header=None, names=["barcode", "in_tissue", "row", "col", "pixel_row", "pixel_col"])
        pos = pos[pos["barcode"].isin(barcodes)].copy()
        assert len(pos) == len(barcodes) == n and pos["in_tissue"].eq(1).all()
        assert not pos.duplicated(["row", "col"]).any()
        pos.insert(0, "section", section)
        pos.insert(1, "group", "NR" if section.endswith("NR") else "R")
        items.append(pos)
        paths += [counts, coords]
    combined = pd.concat(items, ignore_index=True)
    assert not combined.duplicated(["section", "barcode"]).any() and len(combined) == 17292
    tsv(combined, LOCK / "spatial_spot_map.tsv")
    return paths


def clinical_lock():
    cohort = pd.read_csv(TCGA / "cohort/main_classic_HCC_patient_cohort.csv", dtype={"sample_type_code": str})
    survival = pd.read_csv(PROJECT / "data/TCGA_LIHC/TCGA_LIHC_survival.txt", sep="\t")
    data = cohort.merge(survival[["sample", "_PATIENT", "OS", "OS.time"]], on="sample",
                        suffixes=("", "_source"), validate="one_to_one")
    assert len(data) == len(cohort) == 355 and data["patient_id"].is_unique
    assert data["sample_type_code"].eq("01").all()
    assert data["histological_type"].eq("Hepatocellular Carcinoma").all()
    assert data["OS.time"].gt(0).all() and data["OS"].sum() == 129
    assert data["sample"].str[:12].eq(data["patient_id"]).all()
    assert data["patient_id"].eq(data["_PATIENT"]).all() and data["OS"].eq(data["OS_source"]).all()
    assert data["OS.time"].eq(data["OS.time_source"]).all()
    assert set(data["sample"]) <= set(expression_columns(PROJECT / "data/TCGA_LIHC/TCGA_LIHC_expression.gz"))
    data["eligible_main"] = data[["age_per_10y", "sex", "stage"]].notna().all(axis=1)
    data["eligible_grade"] = data["eligible_main"] & data["grade"].notna()
    assert data.groupby("eligible_main")["OS"].agg(["size", "sum"]).loc[True].tolist() == [331, 115]
    assert data.groupby("eligible_grade")["OS"].agg(["size", "sum"]).loc[True].tolist() == [329, 113]
    tsv(data.drop(columns=["_PATIENT", "OS_source", "OS.time_source"]), LOCK / "TCGA_patient_map.tsv")


def main():
    receipt = LOCK / "LOCK_RECEIPT.json"
    if receipt.exists():
        raise FileExistsError(receipt)
    rcc = ici_labels()
    spatial_paths = spatial_lock()
    clinical_lock()
    defs = signatures()
    programs = [set(sum(defs[name], [])) for name in ("tpex", "cxex", "tls")]
    counts = Counter(gene for genes in programs for gene in genes)
    shared = {gene for gene in counts if counts[gene] > 1}
    assert shared == {"HAVCR2", "TIGIT", "SELL", "CXCL13"}
    for program in ("tpex", "cxex", "tls"):
        assert tuple([gene for gene in v if gene not in shared] for v in defs[program]) == defs[program + "_disjoint"]
    membership = [(gene, score, sign) for score, parts in defs.items()
                  for sign, genes in zip(("+", "-"), parts) for gene in genes]
    tsv(pd.DataFrame(membership, columns=["gene", "score", "sign"]), LOCK / "gene_membership.tsv")
    inputs = [BASE / "inputs/Li2023_publisher_S1.xlsx", *spatial_paths, *rcc.values(),
              PROJECT / "seurat_clustered.rds", PROJECT / "tnk_annotated.rds",
              PROJECT / "Q1_tpex.R", PROJECT / "Q1_final.R", PROJECT / "Q3_all_scores.csv",
              PROJECT / "data/GSE149614/GSE149614_HCC.metadata.updated.txt.gz",
              PROJECT / "data/GSE140901/GSE140901_series_matrix.txt.gz",
              PROJECT / "data/GSE202069/GSE202069_series_matrix.txt.gz",
              PROJECT / "data/GSE202069/GSE202069_tpm.txt.gz",
              *(EXTERNAL / f"meta/{s}_family.soft.gz" for s in ("GSE202069", "GSE215011", "GSE279750")),
              *(EXTERNAL / f"processed/{s}_expression_matrix.tsv" for s in ("GSE215011", "GSE279750")),
              *sorted((EXTERNAL / "raw/GSE279750").glob("*.xlsx")),
              EXTERNAL / "raw/GSE215011_gene_description_human_samples.txt.gz",
              *(PROJECT / "data/TCGA_LIHC" / s for s in ("TCGA_LIHC_expression.gz", "TCGA_LIHC_survival.txt", "LIHC_clinicalMatrix.txt")),
              TCGA / "cohort/main_classic_HCC_patient_cohort.csv",
              TCGA / "cohort/frozen_score_thresholds.csv", TCGA / "config/analysis_rules.md",
              *sorted((TCGA / "tables").glob("*.csv"))]
    old_results = [PROJECT / "new/tables/GSE202069_rerun_scores.csv",
                   PROJECT / "new/tables/GSE202069_label_audit.csv",
                   PROJECT / "new/plos_export/Q3_all_scores.csv"]
    files = [*inputs, *old_results, *sorted(LOCK.iterdir())]
    record = pd.DataFrame([dict(path=str(path), bytes=path.stat().st_size, sha256=sha256(path))
                           for path in files if path.is_file()])
    tsv(record, LOCK / "input_sha256.tsv")
    json_dump(dict(status="LOCKED", utc=datetime.now(timezone.utc).isoformat(),
                   source_s1_url="https://cdn-links.lww.com/permalink/hep/h/hep_2023_08_01_yu_hep-22-2164r1_sdc1.xlsx",
                   input_manifest_sha256=sha256(LOCK / "input_sha256.tsv"),
                   tcga_n=355, tcga_events=129, spatial_n=7, spots=17292, shared_genes=sorted(shared),
                   ici_primary={"GSE140901": [6, 8], "GSE202069": [8, 9],
                                "GSE215011": [5, 5], "GSE279750": [6, 4]}), receipt)
    print(receipt.read_text())


if __name__ == "__main__":
    main()
