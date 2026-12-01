import csv
import gzip
import re

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

from common import (EXTERNAL, LOCK, PROJECT, QA, RESULTS, gene_scores, rank_effect,
                    read_tsv, signatures, tsv)


SECONDARY = ("tpex", "cxex", "tpex_disjoint", "cxex_disjoint", "tls", "tls_disjoint",
             "tpex_no_cd8", "cxcl13", "cd8", "combined", "combined_disjoint", "combined_z")
AUTHOR_MARKERS = {"GSE140901": ("lag3", "pdcd1"), "GSE215011": ("rnase1",),
                  "GSE279750": ("ace2",), "GSE202069": ()}


def geo_rcc(path):
    lines = gzip.open(path, "rt").read().splitlines()
    code = lines[lines.index("<Code_Summary>") + 1:lines.index("</Code_Summary>")]
    counts = pd.DataFrame(csv.DictReader(code))
    counts["Count"] = counts["Count"].astype(int)
    qc = {}
    for i in range(lines.index("<Lane_Attributes>") + 1, lines.index("</Lane_Attributes>")):
        key, val = lines[i].split(",", 1)
        qc[key] = val
    assert counts.groupby("CodeClass").size().to_dict() == {
        "Endogenous": 730, "Housekeeping": 40, "Negative": 8, "Positive": 6}
    counts = counts.set_index(["CodeClass", "Name"])
    assert counts.index.is_unique and (counts["Count"] >= 0).all()
    return counts["Count"], qc


def nano_inputs(labels, out):
    runs, controls = {}, []
    for row in labels.itertuples():
        counts, details = geo_rcc(PROJECT / row.expression_path)
        runs[row.sample_id] = counts
        pos = counts.loc["Positive"]
        assert np.all(pos > 0)
        # Probe names encode the concentration in fM, e.g. POS_A(128).
        keys = [re.fullmatch(r"POS_([A-F])\(([0-9.]+)\)", name) for name in pos.index]
        if any(key is None for key in keys):
            raise ValueError(f"Unrecognized positive controls for {row.sample_id}: {pos.index}")
        concentration = np.array([float(key.group(2)) for key in keys])
        assert np.array_equal(np.sort(concentration), [.125, .5, 2, 8, 32, 128])
        linearity = stats.linregress(np.log(concentration), np.log(pos))
        assert np.isfinite(linearity.rvalue)
        negative = counts.loc["Negative"].to_numpy(dtype=float)
        background = negative.mean() + 2 * negative.std(ddof=1)
        controls.append(dict(sample_id=row.sample_id, gsm=row.gsm, fov_counted=int(details["FovCounted"]),
                             fov_total=int(details["FovCount"]), binding_density=float(details["BindingDensity"]),
                             input_cartridge=details["CartridgeID"], pos_gm=stats.gmean(pos),
                             pos_linearity_r2=linearity.rvalue**2,
                             negative_background=background, pos_F_count=int(pos.iloc[concentration.argmin()]),
                             pos_F_at_or_below_background=pos.iloc[concentration.argmin()] <= background))
    assert len({frozenset(s.index) for s in runs.values()}) == 1
    raw = pd.DataFrame(runs)
    qc = pd.DataFrame(controls).set_index("sample_id").loc[raw.columns]
    assert len(qc) == 24
    qc["fov_fraction"] = qc["fov_counted"]/qc["fov_total"]
    qc["pos_factor"] = stats.gmean(qc["pos_gm"]) / qc["pos_gm"]
    corrected = raw.sub(qc["negative_background"], axis=1).clip(lower=1)
    scaled = corrected.mul(qc["pos_factor"], axis=1)
    qc["hk_gm_pos_scaled"] = stats.gmean(scaled.loc["Housekeeping"], axis=0)
    qc["hk_factor"] = stats.gmean(qc["hk_gm_pos_scaled"]) / qc["hk_gm_pos_scaled"]
    endo = raw.loc["Endogenous"]
    norm = scaled.loc["Endogenous"].mul(qc["hk_factor"], axis=1)
    qc["endogenous_at_floor"] = corrected.loc["Endogenous"].eq(1).sum(axis=0)
    qc["endogenous_raw_zero"] = endo.eq(0).sum(axis=0)
    qc["norm_factor_product"] = qc["pos_factor"] * qc["hk_factor"]
    qc["fov_below_0.75"] = qc["fov_fraction"] < 0.75
    qc["binding_outside_0.1_2.25"] = ~qc["binding_density"].between(0.1, 2.25)
    qc["positive_r2_below_0.95"] = qc["pos_linearity_r2"] < 0.95
    qc["pos_factor_outside_0.3_3"] = ~qc["pos_factor"].between(0.3, 3)
    qc["hk_factor_outside_0.3_3_diagnostic"] = ~qc["hk_factor"].between(0.3, 3)
    # Recompute threshold and floor in the positive-normalized scale for equivalence.
    alternative = endo.mul(qc["pos_factor"]).sub(qc["negative_background"] * qc["pos_factor"])
    alternative = pd.DataFrame(np.maximum(alternative, qc["pos_factor"].to_numpy()), index=endo.index, columns=endo.columns)
    qc["max_scale_equivalence_error"] = (norm - alternative.mul(qc["hk_factor"])).abs().max(axis=0)
    assert qc["max_scale_equivalence_error"].max() < 1e-7
    tsv(qc.rename_axis("sample_id").reset_index(), out / "nanostring_control_qc.tsv")
    tsv(norm.rename_axis("gene").reset_index(), out / "nanostring_primary_norm_matrix.tsv.gz")
    return norm, np.log2(endo + 1), endo


def original_215011(expected):
    raw = pd.read_csv(EXTERNAL / "raw/GSE215011_gene_description_human_samples.txt.gz", sep="\t", low_memory=False)
    call = raw.iloc[:, 1:raw.columns.get_loc("gene_name")]
    genes = raw["gene_name"].fillna("")
    use = ~genes.isin(["", "-"])
    assert set(call.columns) == set(expected.columns) and not call.loc[use].isna().any().any()
    reproduced = call.loc[use].groupby(genes[use]).max().loc[:, expected.columns]
    assert set(reproduced.index) == set(expected.index)
    delta = np.max(np.abs(reproduced.loc[expected.index] - expected).to_numpy())
    assert delta < 1e-8, delta
    return delta, int(genes[use].duplicated().sum())


def original_279750(labels, expected):
    columns = {}
    duplicates = 0
    for row in labels.itertuples():
        file, = (EXTERNAL / "raw/GSE279750").glob(f"{row.gsm}_*.xlsx")
        wb = openpyxl.load_workbook(file, read_only=True, data_only=True)
        vals = {}
        for symbol, value, *_ in wb.active.iter_rows(min_row=2, values_only=True):
            if not symbol or not isinstance(value, (int, float, type(None))):
                continue
            duplicates += symbol in vals
            vals[symbol] = max(vals.get(symbol, 0), value or 0)
        wb.close()
        columns[row.sample_id] = pd.Series(vals, dtype=float)
    frame = pd.DataFrame(columns).loc[:, expected.columns]
    assert set(frame.index) == set(expected.index)
    unmeasured = frame.isna().sum().sum()
    delta = (frame.fillna(0).loc[expected.index] - expected).abs().max().max()
    assert delta < 1e-8, delta
    # All columns came from whole-transcriptome XLSX exports. For new scoring,
    # exclude any structurally absent feature from the cohort-wide ranking universe.
    return frame.dropna(axis=0), delta, int(unmeasured), duplicates


def suite(matrix, names):
    score, coverage = gene_scores(matrix, names, block_size=32)
    score["combined"] = score["tpex"] + score["cxex"]
    score["combined_disjoint"] = score["tpex_disjoint"] + score["cxex_disjoint"]
    score["combined_z"] = (stats.zscore(score["tpex"], ddof=1, nan_policy="omit") +
                           stats.zscore(score["cxex"], ddof=1, nan_policy="omit")) / 2
    return score, coverage


def main():
    assert (LOCK / "LOCK_RECEIPT.json").exists()
    out = RESULTS / "ici"
    out.mkdir()
    meta = read_tsv(LOCK / "ICI_sample_map.tsv")
    m = {c: d.set_index("sample_id", drop=False) for c, d in meta.groupby("cohort")}
    for labels in m.values():
        assert labels["primary_included"].dtype == bool
    nano, nano_raw_log, nano_raw = nano_inputs(m["GSE140901"], out)
    platforms = {"GSE140901": nano}
    reproduced = []
    for cohort in ("GSE215011", "GSE279750"):
        expected = pd.read_csv(EXTERNAL / f"processed/{cohort}_expression_matrix.tsv", sep="\t", index_col=0)
        if cohort == "GSE215011":
            delta, duplicates = original_215011(expected)
            matrix, missing = expected, 0
        else:
            matrix, delta, missing, duplicates = original_279750(m[cohort], expected)
        reproduced.append(dict(cohort=cohort, max_abs_diff=delta,
                               raw_missing_cells_in_union=missing, duplicate_name_records=duplicates,
                               legacy_genes=len(expected), analysis_genes=len(matrix)))
        platforms[cohort] = matrix
    path = PROJECT / "data/GSE202069/GSE202069_tpm.txt.gz"
    platforms["GSE202069"] = pd.read_csv(path, sep="\t", index_col=0).loc[:, m["GSE202069"].index]
    common = sorted(set.intersection(*(set(d.index) for d in platforms.values())))
    assert len(common) > 500
    tsv(pd.DataFrame({"gene": common}), out / "common_background_genes.tsv")
    tsv(pd.DataFrame(reproduced), QA / "ici_FPKM_reproduction.tsv")
    effects, scores, coverage, tech, detection = [], [], [], [], []
    used = ["tpex", "cxex", "tpex_disjoint", "cxex_disjoint", "tls", "tls_disjoint",
            "tpex_no_cd8", "cxcl13", "cd8", "lag3", "pdcd1", "ace2", "rnase1"]
    all_genes = sorted({gene for score in used for genes in signatures()[score] for gene in genes})

    for cohort, source in platforms.items():
        labels = m[cohort]
        assert set(source.columns) == set(labels.index)
        source = source.loc[:, labels.index]
        raw = nano_raw.loc[:, labels.index] if cohort == "GSE140901" else source
        for gene in all_genes:
            presence = gene in raw.index
            detection.append(dict(cohort=cohort, gene=gene, measured=presence, shared_background=gene in common,
                                  n_samples=len(labels),
                                  n_detected=int(raw.loc[gene].gt(0).sum()) if presence else np.nan))
        variants = {"common_norm": source.loc[common], "platform_norm": source}
        if cohort == "GSE140901":
            variants["common_log2_raw"] = nano_raw_log.loc[common, labels.index]
            variants["platform_log2_raw"] = nano_raw_log.loc[:, labels.index]
        for variant, matrix in variants.items():
            values, cover = suite(matrix, used)
            coverage.append(cover.assign(cohort=cohort, variant=variant))
            assert len(matrix) == matrix.index.nunique()
            tech.extend(dict(cohort=cohort, variant=variant, sample_id=sample, n_genes=len(matrix),
                             n_unique_values=matrix[sample].nunique(), n_zero=matrix[sample].eq(0).sum(),
                             largest_tied_group=matrix[sample].value_counts().max())
                        for sample in matrix.columns)
            assert values[["tpex", "cxex"]].notna().all().all()
            for endpoint in (("PR_vs_PD", "PR_vs_SD_PD") if cohort == "GSE140901" else ("published_R_vs_NR",)):
                primary_ep = endpoint != "PR_vs_SD_PD"
                include = labels["primary_included"] if primary_ep else pd.Series(True, index=labels.index)
                observed = values.loc[include].copy()
                observed["combined_z"] = (stats.zscore(observed["tpex"], ddof=1) +
                                           stats.zscore(observed["cxex"], ddof=1)) / 2
                scores.append(observed.join(labels[["response_label", "group", "gsm"]])
                              .assign(cohort=cohort, variant=variant, endpoint=endpoint)
                              .rename_axis("sample_id").reset_index())
                for score in (*SECONDARY, *AUTHOR_MARKERS[cohort]):
                    is_primary = primary_ep and variant == "common_norm" and score in ("tpex", "cxex")
                    result = rank_effect(observed[score], labels.loc[include, "group"] == "R")
                    effects.append(dict(cohort=cohort, variant=variant, endpoint=endpoint, score=score,
                                        family="ici_primary" if is_primary else "ici_secondary", **result))

    tsv(pd.DataFrame(detection), out / "gene_detection.tsv")
    tsv(pd.concat(coverage, ignore_index=True), out / "gene_score_coverage.tsv")
    tsv(pd.DataFrame(tech), QA / "ici_rank_tie_report.tsv")
    tsv(pd.concat(scores, ignore_index=True), out / "plot_data_patient_scores.tsv")
    effects = pd.DataFrame(effects)
    tsv(effects, out / "response_effects.tsv")
    tests = effects[["family", "p"]].copy()
    tests["test"] = effects[["cohort", "variant", "endpoint", "score"]].agg("/".join, axis=1)
    tsv(tests[["family", "test", "p"]], out / "hypotheses.tsv")


if __name__ == "__main__":
    main()
