from collections import Counter
from hashlib import file_digest
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from common import BASE, LOCK, QA, RESULTS, bh, read_tsv, sha256, tsv


def output(subdir, name):
    return pd.read_csv(RESULTS / subdir / name, sep="\t")


def freeze_verification():
    manifest = read_tsv(LOCK / "input_sha256.tsv")
    checks = []
    for row in manifest.itertuples():
        src = Path(row.path)
        ok = src.exists() and src.stat().st_size == row.bytes and sha256(src) == row.sha256
        checks.append(dict(path=row.path, bytes=row.bytes, sha256_before=row.sha256, verified=ok))
    tsv(pd.DataFrame(checks), QA / "input_and_legacy_integrity.tsv")
    assert all(x["verified"] for x in checks)
    assert read_tsv(LOCK / "GSE202069_all_66_inclusion.tsv")["reason"].value_counts().to_dict() == {
        "NON_TUMOR": 25, "NO_PUBLISHED_PD1_RECIST": 24, "INCLUDED": 17}
    ledger = read_tsv(LOCK / "ICI_sample_map.tsv")
    recist = ledger[ledger["cohort"] == "GSE202069"].set_index("sample_id")
    assert set(recist[recist["group"] == "R"].index) == {"PT1", "PT2", "PT6", "PT7", "PT10", "PT15", "PT16", "PT19"}
    assert set(recist[recist["group"] == "NR"].index) == {"PT3", "PT4", "PT5", "PT8", "PT11", "PT14", "PT17", "PT18", "ST8"}
    assert recist.at["ST8", "gsm"] == "GSM6093820"
    return len(manifest)


def double_rank(x):
    # Integer doubled midranks calculated from sorted value multiplicities.
    counts = sorted(Counter(x).items())
    ranks, n = {}, 0
    for value, count in counts:
        ranks[value] = 2 * n + count + 1
        n += count
    return np.asarray([ranks[v] for v in x])


def direct_auc_exact(x, responder):
    valid = np.isfinite(x)
    x, responder = np.asarray(x)[valid], np.asarray(responder, dtype=bool)[valid]
    y, z = x[responder], x[~responder]
    n1, n2 = len(y), len(z)
    if not n1 or not n2:
        return np.nan, np.nan, 0
    # Count allocation scores by recursion rather than enumerating label permutations.
    ranks = double_rank(x)
    target = ranks[responder].sum()
    center = n1 * (n1 + n2 + 1)
    tot = comb(n1 + n2, n1)
    dist = np.zeros((n1 + 1, n1 * ranks.max() + 1), dtype=np.int64)
    dist[0, 0] = 1
    for i, rank in enumerate(ranks, 1):
        for k in range(min(i, n1), 0, -1):
            dist[k, rank:] += dist[k - 1, :-rank]
    support = np.arange(dist.shape[1])
    assert dist[n1].sum() == tot
    p = dist[n1, np.abs(support - center) >= abs(target - center)].sum() / tot
    auc = ((y[:, None] > z) + 0.5 * (y[:, None] == z)).mean()
    return auc, p, tot


def compare_observed(row, scores, module, tag):
    auc, p, n = direct_auc_exact(scores[row.score], scores["group"] == "R")
    equal = lambda a, b: np.isclose(a, b, atol=1e-10, equal_nan=True)
    return dict(module=module, test=tag, p_direct=p, p_reported=row.p, auc_direct=auc, auc_reported=row.auc,
                allocations_direct=n, allocations_reported=row.assignments,
                pass_exact=bool(equal(auc, row.auc) and equal(p, row.p) and n == row.assignments))


def exact_test_verification():
    checks = []
    icis = output("ici", "plot_data_patient_scores.tsv")
    ici = output("ici", "response_effects.tsv")
    for row in ici.itertuples():
        d = icis[(icis["cohort"] == row.cohort) & (icis["variant"] == row.variant) & (icis["endpoint"] == row.endpoint)]
        if row.score == "combined_z":
            # Scores were already standardized within the endpoint in the exported plot data.
            assert len(d) in (10, 14, 17, 24)
        checks.append(compare_observed(row, d, "ici", f"{row.cohort}/{row.variant}/{row.endpoint}/{row.score}"))
    patients = output("spatial", "plot_data_patient_scores.tsv")
    spatial = output("spatial", "path_response_and_leave_one_out.tsv")
    for row in spatial.itertuples():
        d = patients[patients["section"] != row.omit].copy()
        d["combined_z"] = d[["tpex_disjoint", "cxex_disjoint", "tls_disjoint"]].apply(
            lambda x: (x - x.mean()) / x.std()).mean(axis=1)
        checks.append(compare_observed(row, d, "spatial", f"{row.omit}/{row.score}"))
    final = pd.DataFrame(checks)
    tsv(final, QA / "exact_inference_independent.tsv")
    if not final["pass_exact"].all():
        raise AssertionError(final.loc[~final["pass_exact"], ["module", "test"]].to_string(index=False))
    return len(final)


def spatial_verification():
    spots = output("spatial", "plot_data_spot_scores_and_coordinates.tsv.gz")
    coordinates = read_tsv(LOCK / "spatial_spot_map.tsv")
    match = coordinates.merge(spots, on=["section", "group", "barcode", "row", "col", "pixel_row", "pixel_col"],
                              validate="one_to_one")
    assert len(match) == len(spots) == len(coordinates) == 17292
    check = output("spatial", "section_associations.tsv")
    check = check[(check["variant"] == "disjoint_adjusted") & (check["statistic"] == "neighbor")]
    qa = read_tsv(QA / "spatial_spectral_checks.tsv")
    assert qa.shape[0] == 14
    mo = [c for c in qa.columns if c.endswith("_error")]
    assert qa[mo].to_numpy().max() < 1e-9
    parity = read_tsv(QA / "spatial_legacy_score_parity.tsv")
    assert parity.shape[0] == 28 and parity["max_abs_diff"].max() < 1e-10
    effects = []
    for section, d in spots.groupby("section"):
        coords = d[["row", "col"]].to_numpy()
        displ = np.abs(coords[:, None] - coords)
        u, v = np.where(((displ[:, :, 0] == 0) & (displ[:, :, 1] == 2)) |
                        ((displ[:, :, 0] == 1) & (displ[:, :, 1] == 1)))
        assert len(u) == 2 * qa[(qa["section"] == section) & qa["adjusted"]]["n_edges"].iat[0]
        prior = d[["tcell", "bcell", "leukocyte", "total_umi", "detected_genes"]].to_numpy()
        design = np.column_stack((np.ones(len(d)), np.apply_along_axis(double_rank, 0, prior) / (2 * len(d))))
        for row in check[check["section"] == section].itertuples():
            y = np.apply_along_axis(double_rank, 0, d[[row.a, row.b]].to_numpy()) / (2 * len(d))
            fit, *_ = np.linalg.lstsq(design, y, rcond=None)
            res = y - design @ fit
            effect = (res[u, 0] * res[v, 1]).mean() * len(d) / np.prod(np.linalg.norm(res, axis=0))
            err = abs(effect - row.effect)
            assert err < 1e-9, (section, row.a, row.b, err)
            effects.append(dict(section=section, pair=f"{row.a}/{row.b}", direct_neighbor=effect,
                                reported_neighbor=row.effect, abs_error=err))
    tsv(pd.DataFrame(effects), QA / "spatial_neighbor_independent.tsv")
    return len(effects)


def sc_verification():
    led = output("scRNA", "source_cell_ledger.tsv.gz")
    assert len(led) == len(set(led["cell"])) == 67902 and led["patient"].nunique() == 10
    assert led["cellstate"].notna().sum() == 25129 and led["cellstate"].eq("Tpex_like").sum() == 2728
    cand = output("scRNA", "doublet_candidates.tsv.gz")
    assert cand["cell"].is_unique and set(cand["cell"]) == set(led["cell"])
    assert set(cand["candidate_class"]) == {"singlet", "doublet"}
    states = output("scRNA", "cxcl13_source_tnk_states_frozen_cells.tsv").set_index("cellstate")
    for key, d in led.groupby("cellstate"):
        assert states.loc[key, "n_cells"] == len(d)
        assert states.loc[key, "n_cxcl13_ge1"] == d["cxcl13_umi"].ge(1).sum()
        assert states.loc[key, "n_cxcr5_ge1"] == d["cxcr5_umi"].ge(1).sum()
    site = output("scRNA", "tpex_by_site.tsv").set_index("site")
    for key, d in led.groupby("site"):
        assert site.loc[key, "n_tpex"] == d["cellstate"].eq("Tpex_like").sum()
        assert site.loc[key, "n_tnk"] == d["cellstate"].notna().sum()
    de = output("scRNA", "pseudobulk_DE.tsv.gz")
    assert np.allclose(bh(de["PValue"]), de["q_across_all_gene_tests"], atol=1e-11)
    for _, tab in de.groupby(["scope", "comparator"]):
        assert np.allclose(bh(tab["PValue"]), tab["FDR"], atol=1e-11)
    return len(led), len(de)


def combine():
    module_tables = []
    for name in ("spatial", "scRNA", "tcga", "ici"):
        d = output(name, "hypotheses.tsv").assign(module=name)
        module_tables.append(d)
    tests = pd.concat(module_tables, ignore_index=True)
    families = read_tsv(LOCK / "families.tsv")["family"]
    assert not tests.duplicated(["module", "test"]).any()
    assert set(tests["family"]) == set(families)
    assert tests["p"].dropna().between(0, 1).all()
    tests["q_family"] = tests.groupby("family")["p"].transform(bh)
    tests["q_all_score_tests"] = bh(tests["p"])
    tests = tests[["module", "family", "test", "p", "q_family", "q_all_score_tests"]]
    tsv(tests, RESULTS / "all_test_register.tsv")
    report = tests.groupby("family", sort=False).agg(n_registered=("test", "size"),
                                                    n_estimated=("p", "count"),
                                                    n_nominal_lt_05=("p", lambda x: x.lt(0.05).sum()),
                                                    n_family_q_lt_05=("q_family", lambda x: x.lt(0.05).sum()),
                                                    n_all_q_lt_05=("q_all_score_tests", lambda x: x.lt(0.05).sum()))
    tsv(report.reset_index(), QA / "multiplicity_summary.tsv")
    return tests


def coverage_summary():
    sources = []
    ici = output("ici", "gene_detection.tsv")
    sources.append(ici[["cohort", "gene", "measured", "shared_background"]].rename(columns={"cohort": "platform"}))
    spatial = output("spatial", "gene_coverage.tsv")
    sp = spatial.groupby("gene").agg(measured=("measured", "all")).reset_index()
    sources.append(sp.assign(platform="GSE238264", shared_background="NA"))
    tcga = output("tcga", "gene_coverage.tsv").drop_duplicates("gene")
    sources.append(tcga[["gene", "measured"]].assign(platform="TCGA-LIHC", shared_background="NA"))
    tsv(pd.concat(sources, ignore_index=True), RESULTS / "cross_platform_structural_coverage.tsv")


def main():
    locked = freeze_verification()
    exact = exact_test_verification()
    spatial = spatial_verification()
    n_cells, n_genes = sc_verification()
    tests = combine()
    coverage_summary()
    qa = pd.DataFrame([dict(check="source_and_legacy_hashes", n=locked, status="PASS"),
                       dict(check="exact_permutation_and_direct_auc", n=exact, status="PASS"),
                       dict(check="independent_disjoint_edge_estimates", n=spatial, status="PASS"),
                       dict(check="scRNA_ledger_verification", n=n_cells, status="PASS"),
                       dict(check="scRNA_gene_level_FDR_verification", n=n_genes, status="PASS"),
                       dict(check="score_level_register", n=len(tests), status="PASS")])
    tsv(qa, QA / "qa_assertions.tsv")
    print(qa.to_string(index=False))


if __name__ == "__main__":
    main()
