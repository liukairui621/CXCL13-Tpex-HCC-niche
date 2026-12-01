import itertools

import h5py
import numpy as np
import pandas as pd
from scipy import linalg, sparse, stats

from common import (LOCK, PROJECT, QA, RESULTS, bh, rank_effect, read_tsv,
                    score_blocks, signatures, tsv)


CORE = ("tpex", "cxex", "tls")
DISJOINT = tuple(k + "_disjoint" for k in CORE)
CONTROLS = ("tcell", "bcell", "leukocyte", "spp1", "cxcl13")
VARIANTS = {
    "disjoint_adjusted": list(itertools.combinations(DISJOINT, 2)),
    "disjoint_raw": list(itertools.combinations(DISJOINT, 2)),
    "full_adjusted": list(itertools.combinations(CORE, 2)),
    "full_raw": list(itertools.combinations(CORE, 2)),
    "comparators_adjusted": [
        ("tpex_disjoint", "cxcl13"), ("tls_disjoint", "cxcl13"),
        ("tpex_disjoint", "spp1"), ("cxex_disjoint", "spp1"),
        ("tls_disjoint", "spp1"),
    ],
}
N_DRAWS = 9999


def spots_section(section, coords):
    with h5py.File(PROJECT / f"data/GSE238264/{section}/filtered_feature_bc_matrix.h5") as file:
        m = file["matrix"]
        counts = sparse.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:])
        symbols = m["features/name"].asstr()[:]
        barcodes = pd.Index(m["barcodes"].asstr()[:], name="barcode")
    # Match the Read10X_h5 naming convention and preserve all background rows.
    seen = set()
    original = set(symbols)
    names = []
    for gene in symbols:
        unique = gene
        if unique in seen:
            suffix = 1
            while f"{gene}.{suffix}" in original or f"{gene}.{suffix}" in seen:
                suffix += 1
            unique = f"{gene}.{suffix}"
        names.append(unique)
        seen.add(unique)
    names = pd.Index(names).str.replace("_", "-", regex=False)
    assert names.is_unique and barcodes.is_unique
    coords = coords.set_index("barcode").loc[barcodes].copy()
    assert len(coords) == counts.shape[1] and counts.data.min() > 0
    indices, cover = {}, []
    for score in CORE + DISJOINT + CONTROLS:
        indices[score] = []
        for direction, genes in zip(("up", "down"), signatures()[score]):
            if not genes:
                continue
            found = [g for g in genes if g in names]
            idx = names.get_indexer(found)
            valid = len(found) >= max(np.ceil(0.7 * len(genes)), min(2, len(genes)))
            if not valid:
                raise ValueError(f"Insufficient coverage for {section}, {score}, {direction}")
            indices[score].append((direction, idx, valid))
            cover.extend(dict(section=section, score=score, direction=direction, gene=g,
                              measured=g in found, background_n=len(names),
                              n_spots_nonzero=counts.getrow(names.get_loc(g)).getnnz() if g in names else np.nan)
                         for g in genes)
    scores = score_blocks(names, barcodes, lambda i, j: counts[:, i:j].toarray(),
                          indices, 96)
    coords = coords.join(scores)
    coords["total_umi"] = np.asarray(counts.sum(axis=0)).ravel()
    coords["detected_genes"] = counts.getnnz(axis=0)
    coords["combined_full"] = scores[list(CORE)].sum(axis=1)
    coords["combined_disjoint"] = scores[list(DISJOINT)].sum(axis=1)
    coords["combined_z_within_section"] = stats.zscore(scores[list(DISJOINT)], ddof=1).mean(axis=1)
    return coords.reset_index(), pd.DataFrame(cover), len(names), len(set(symbols))


def graph(pos):
    offsets = ((0, 2), (1, 1), (1, -1), (0, -2), (-1, -1), (-1, 1))
    pairs = list(zip(pos["row"], pos["col"]))
    index = {pair: i for i, pair in enumerate(pairs)}
    edges = [(i, index[rr, cc]) for i, (r, c) in enumerate(pairs) for dr, dc in offsets
             if (rr := r + dr, cc := c + dc) in index]
    src, dst = np.array(edges).T
    w = sparse.csr_matrix((np.ones(len(edges)), (src, dst)), shape=(len(index), len(index)))
    assert index and (w != w.T).nnz == 0 and np.all(w.diagonal() == 0)
    assert np.diff(w.indptr).max() <= 6
    return w


def association(spots, w, rng, adjusted):
    section = spots["section"].iloc[0]
    score_names = list(CORE + DISJOINT + CONTROLS)
    scores = stats.rankdata(spots[score_names], axis=0)
    n = len(scores)
    scale = n / w.nnz
    covars = np.ones((n, 1))
    if adjusted:
        d = spots[["tcell", "bcell", "leukocyte"]].copy()
        d[["log_umi", "log_detected"]] = np.log1p(spots[["total_umi", "detected_genes"]].to_numpy())
        z = stats.zscore(stats.rankdata(d, axis=0), axis=0)
        covars = np.column_stack((covars, z))
    q, r, _ = linalg.qr(covars, pivoting=True, mode="full", check_finite=False)
    rank = np.linalg.matrix_rank(r)
    assert rank == covars.shape[1]
    nuisance = q[:, :rank]
    basis = q[:, rank:]
    adj = basis.T @ (w @ basis)
    values, vectors = linalg.eigh((adj + adj.T) * 0.5, check_finite=False)
    coords = vectors.T @ (basis.T @ scores)
    norms = np.linalg.norm(coords, axis=0)
    estimable = norms > 1e-8
    coords[:, estimable] /= norms[estimable]
    coords[:, ~estimable] = 0
    residual = basis @ (vectors @ coords)
    assert np.isfinite(coords).all()
    moran = (residual * (w @ residual)).sum(axis=0) * scale
    spectral_moran = (values[:, None] * coords**2).sum(axis=0) * scale
    obs_error = float(np.max(np.abs(moran - spectral_moran)))
    nuisance_error = float(np.max(np.abs(nuisance.T @ residual)))
    # Reconstruct actual signed residual vectors for the technical preservation QA.
    flipped = rng.choice([-1, 1], size=(len(values), 16)) * coords[:, [score_names.index("cxex_disjoint")]]
    sim = basis @ (vectors @ flipped)
    moran_error = np.max(np.abs(scale * (sim * (w @ sim)).sum(axis=0) - moran[score_names.index("cxex_disjoint")]))
    norm_error = np.max(np.abs(np.sum(sim**2, axis=0) - 1))
    projection_error = np.max(np.abs(nuisance.T @ sim))
    assert max(obs_error, nuisance_error, moran_error, norm_error, projection_error) < 1e-9
    qa = dict(section=section, adjusted=adjusted, design_rank=rank, spectral_modes=len(values),
              observed_moran_error=obs_error, null_moran_error=moran_error, null_norm_error=norm_error,
              null_nuisance_error=projection_error, isolated_spots=int(np.sum(np.diff(w.indptr) == 0)),
              n_edges=w.nnz // 2, n_spots=n)
    variants = [v for v in VARIANTS if v.endswith("_adjusted" if adjusted else "_raw")]
    rows, coef = [], []
    for variant in variants:
        for a, b in VARIANTS[variant]:
            ia, ib = score_names.index(a), score_names.index(b)
            geom = coords[:, ia] * coords[:, ib]
            for statistic, weights, direct in (
                ("same_spot", 1, residual[:, ia] @ residual[:, ib]),
                ("neighbor", values * scale, residual[:, ia] @ (w @ residual[:, ib]) * scale)
            ):
                coefficients = geom * weights
                effect = coefficients.sum()
                assert abs(effect - direct) < 1e-9
                rows.append(dict(section=section, variant=variant, a=a, b=b, statistic=statistic,
                                 effect=effect, moran_a=moran[ia], moran_b=moran[ib], draws=N_DRAWS))
                coef.append(coefficients)
    # A common sign draw for the same target anchors same-spot and neighbor nulls.
    coefs = np.column_stack(coef)
    null = np.empty((N_DRAWS, len(rows)))
    for begin in range(0, N_DRAWS, 256):
        end = min(begin + 256, N_DRAWS)
        draws = 2 * rng.integers(0, 2, (end - begin, len(values)), dtype=np.int8) - 1
        null[begin:end] = draws @ coefs
    sims = {}
    for i, row in enumerate(rows):
        row["p_conditional"] = mc_p(row["effect"], null[:, i])
        row["null_median"] = np.median(null[:, i])
        row["null_lwr"], row["null_upr"] = np.quantile(null[:, i], [0.025, 0.975])
        sims[(row["variant"], row["a"], row["b"], row["statistic"])] = null[:, i]
    auto = [dict(section=section, adjusted=adjusted, score=s, moran_i=mi if valid else np.nan)
            for s, mi, valid in zip(score_names, moran, estimable)]
    return rows, sims, qa, auto


def mc_p(obs, null):
    return (1 + np.sum(np.abs(null) >= abs(obs) - 1e-12)) / (1 + len(null))


def main():
    assert (LOCK / "LOCK_RECEIPT.json").exists()
    out = RESULTS / "spatial"
    out.mkdir()
    align = read_tsv(LOCK / "spatial_spot_map.tsv")
    sections, diagnostics, coverages, slices, spatial_nulls, moran_rows = [], [], [], [], {}, []
    rng = np.random.default_rng(238264)
    for section, positions in align.groupby("section", sort=False):
        print(section, flush=True)
        scores, coverage, background, original_names = spots_section(section, positions)
        coverages.append(coverage)
        sections.append(scores)
        w = graph(scores)
        for adjusted in (True, False):
            rows, draws, diag, auto = association(scores, w, rng, adjusted)
            slices += rows
            moran_rows += auto
            diagnostics.append(dict(**diag, background_n=background, unique_original_gene_names=original_names))
            for key, val in draws.items():
                spatial_nulls.setdefault(key, []).append(val)
    spots = pd.concat(sections, ignore_index=True)
    cover = pd.concat(coverages, ignore_index=True)
    tsv(spots, out / "plot_data_spot_scores_and_coordinates.tsv.gz")
    tsv(cover, out / "gene_coverage.tsv")
    tsv(pd.DataFrame(diagnostics), QA / "spatial_spectral_checks.tsv")
    tsv(pd.DataFrame(moran_rows), out / "moran_i_by_score.tsv")
    slice_table = pd.DataFrame(slices)
    slice_table["q_section_family"] = slice_table.groupby("section")["p_conditional"].transform(bh)
    slice_table["q_all_section_hypotheses"] = bh(slice_table["p_conditional"])
    tsv(slice_table, out / "section_associations.tsv")
    aggregates, tests = [], []
    for key, table in slice_table.groupby(["variant", "a", "b", "statistic"], sort=False):
        variant, a, b, statistic = key
        effects = table["effect"].to_numpy()
        assert len(effects) == 7
        pos = np.sum(effects > 1e-12)
        neg = np.sum(effects < -1e-12)
        sign_p = stats.binomtest(pos, pos + neg, 0.5).pvalue if pos + neg else np.nan
        ci = stats.binomtest(pos, pos + neg, 0.5).proportion_ci() if pos + neg else None
        avg_p = mc_p(effects.mean(), np.mean(spatial_nulls[key], axis=0))
        row = dict(variant=variant, a=a, b=b, statistic=statistic, n_patients=len(effects),
                   n_positive=pos, n_negative=neg, mean=effects.mean(), median=np.median(effects),
                   min=effects.min(), max=effects.max(), p_sign=sign_p, p_conditional_mean=avg_p,
                   positive_fraction_ci_low=ci.low if ci else np.nan, positive_fraction_ci_high=ci.high if ci else np.nan)
        aggregates.append(row)
        tag = f"{variant}/{a}/{b}/{statistic}"
        family = ("spatial_primary" if (variant, statistic) == ("disjoint_adjusted", "neighbor")
                  else "spatial_association_sensitivity")
        tests.extend([dict(family=family, test=f"{tag}/patient_sign", p=sign_p),
                      dict(family="spatial_association_sensitivity",
                           test=f"{tag}/conditional_mean", p=avg_p)])
    tsv(pd.DataFrame(aggregates), out / "patient_associations.tsv")
    score_names = CORE + DISJOINT + CONTROLS + ("combined_full", "combined_disjoint")
    patients = spots.groupby(["section", "group"], sort=False)[list(score_names)].mean().reset_index()
    patient_qc = spots.groupby(["section", "group"], sort=False).agg(
        spots=("barcode", "size"), total_umi=("total_umi", "sum"), median_umi=("total_umi", "median"),
        median_detected=("detected_genes", "median"), q1_umi=("total_umi", lambda s: s.quantile(0.25)),
        q3_umi=("total_umi", lambda s: s.quantile(0.75))).reset_index()
    tsv(patient_qc, out / "section_depth.tsv")
    patients["combined_z"] = stats.zscore(patients[list(DISJOINT)], ddof=1).mean(axis=1)
    tsv(patients, out / "plot_data_patient_scores.tsv")
    contrasts = []
    for omit in ["None", *patients["section"]]:
        d = patients[patients["section"] != omit].copy()
        d["combined_z"] = stats.zscore(d[list(DISJOINT)], ddof=1).mean(axis=1)
        for score in score_names + ("combined_z",):
            effect = rank_effect(d[score], d["group"] == "R", ci=omit == "None")
            contrasts.append(dict(omit=omit, score=score, **effect))
            tests.append(dict(family="spatial_patient_response", test=f"omit_{omit}/{score}", p=effect["p"]))
    tsv(pd.DataFrame(contrasts), out / "path_response_and_leave_one_out.tsv")
    tsv(pd.DataFrame(tests), out / "hypotheses.tsv")
    legacy = pd.read_csv(PROJECT / "Q3_all_scores.csv")
    parity = spots.merge(legacy, left_on=["section", "barcode"], right_on=["sample", "spot"], validate="one_to_one")
    parity_rows = []
    for section, data in parity.groupby("section"):
        for now, previous in zip(CORE + ("spp1",), ("tpex_score", "cxcl13_score", "tls_score", "spp1_score")):
            delta = np.abs(data[now] - data[previous])
            parity_rows.append(dict(section=section, score=now, n_match=len(data),
                                    max_abs_diff=delta.max(), median_abs_diff=delta.median(),
                                    spearman=stats.spearmanr(data[now], data[previous]).statistic))
    assert len(parity) == len(spots) == 17292
    tsv(pd.DataFrame(parity_rows), QA / "spatial_legacy_score_parity.tsv")


if __name__ == "__main__":
    main()
