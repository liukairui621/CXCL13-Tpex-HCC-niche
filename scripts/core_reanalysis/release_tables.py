import csv
import gzip

import h5py
import pandas as pd

from common import EXTERNAL, LOCK, PROJECT, QA, RESULTS, read_tsv, tsv
from ici import geo_rcc


def first_field(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        rows = csv.reader(handle, delimiter="\t")
        next(rows)
        return {row[0] for row in rows}


def coverage():
    labels = read_tsv(LOCK / "ICI_sample_map.tsv")
    rcc = labels[labels["cohort"].eq("GSE140901")]["expression_path"].iat[0]
    panel, _ = geo_rcc(PROJECT / rcc)
    common = set(read_tsv(RESULTS / "ici/common_background_genes.tsv")["gene"])
    platforms = {
        "GSE140901_endogenous": set(panel.loc["Endogenous"].index),
        "GSE202069": first_field(PROJECT / "data/GSE202069/GSE202069_tpm.txt.gz"),
        "TCGA_LIHC": first_field(PROJECT / "data/TCGA_LIHC/TCGA_LIHC_expression.gz"),
        "GSE149614": set(read_tsv(QA / "GSE149614_structural_gene_universe.tsv.gz")["gene"]),
        "ICI_common_background": common,
    }
    for cohort in ("GSE215011", "GSE279750"):
        platforms[cohort] = first_field(EXTERNAL / f"processed/{cohort}_expression_matrix.tsv")
    for section in read_tsv(LOCK / "spatial_spot_map.tsv")["section"].unique():
        with h5py.File(PROJECT / f"data/GSE238264/{section}/filtered_feature_bc_matrix.h5") as handle:
            platforms[section] = {x.replace("_", "-") for x in handle["matrix/features/name"].asstr()[:]}
    membership = read_tsv(LOCK / "gene_membership.tsv")
    membership["signed_score"] = membership["score"] + membership["sign"]
    membership = membership.groupby("gene")["signed_score"].agg(";".join)
    result = pd.DataFrame({"gene": membership.index, "membership": membership.to_numpy()})
    for name, background in platforms.items():
        result[name] = result["gene"].isin(background)
    assert len(common) == 695 and not result.loc[result["gene"] == "TOX", "ICI_common_background"].any()
    tsv(result, RESULTS / "cross_platform_gene_membership_and_coverage.tsv")


def depositor_overlap():
    d = pd.read_csv(RESULTS / "scRNA/source_cell_ledger.tsv.gz", sep="\t")
    tnk = d[d["celltype"] == "T/NK"]
    # Published Fig. 2 uses the source res.3 cluster identifiers. Verify reference
    # cluster numbers agree with the expected main tissue annotation of the release.
    expected = {35: "T/NK", 11: "T/NK", 14: "T/NK", 40: "B", 23: "Myeloid"}
    for cluster, celltype in expected.items():
        assert set(d[d["author_cluster"] == cluster]["celltype"]) == {celltype}
    labels = {35: "CD4+ central memory T (TLS-associated)", 11: "T_Int (intermediate)",
              14: "CD8+ tissue-resident memory T", 13: "CD8+ effector memory T",
              1: "CTL", 2: "MAIT"}
    rows = []
    for scope, data in (("all_sites", tnk), ("primary_tumor", tnk[tnk["site"] == "Tumor"])):
        total = data["cellstate"].eq("Tpex_like").sum()
        for cluster, ds in data.groupby("author_cluster"):
            n = ds["cellstate"].eq("Tpex_like").sum()
            rows.append(dict(scope=scope, res3_cluster=cluster, published_label=labels.get(cluster, "UNMAPPED"),
                             n_frozen_tnk_in_res3=len(ds), n_legacy_tpex=total,
                             n_intersection=n, pct_of_legacy_tpex=100 * n / total,
                             pct_of_res3_in_legacy_tpex=100 * n / len(ds)))
    tab = pd.DataFrame(rows)
    assert tab.groupby("scope")["n_intersection"].sum().to_dict() == {"all_sites": 2728, "primary_tumor": 1271}
    tsv(tab, RESULTS / "scRNA/published_Lu_TNK_overlap.tsv")


def main():
    coverage()
    depositor_overlap()
    registry = pd.read_csv(RESULTS / "all_test_register.tsv", sep="\t")
    q_fields = ["family", "test", "q_family", "q_all_score_tests"]
    ici = pd.read_csv(RESULTS / "ici/response_effects.tsv", sep="\t")
    ici["test"] = ici[["cohort", "variant", "endpoint", "score"]].agg("/".join, axis=1)
    tsv(ici.merge(registry[q_fields], on=["family", "test"], validate="one_to_one"),
        RESULTS / "ici/response_effects_with_FDR.tsv")
    matches = []
    for module, test_prefix in (
        ("ici", "ici_primary"),
        ("tcga", "tcga_increment_primary"),
        ("spatial", "spatial_primary"),
        ("scRNA", "sc_primary_program"),
    ):
        matches.append(registry[(registry["module"] == module) & (registry["family"] == test_prefix)])
    tsv(pd.concat(matches, ignore_index=True), RESULTS / "primary_test_index.tsv")


if __name__ == "__main__":
    main()
