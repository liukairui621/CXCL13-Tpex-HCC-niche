from pathlib import Path
import csv
import gzip
import hashlib
import itertools
import json
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy import stats


BASE = Path(__file__).resolve().parents[1]
PROJECT = BASE.parents[1]
LOCK = BASE / "lock"
EXTERNAL = PROJECT / "new/external_validation"
TCGA = PROJECT / "new/tcga_patient_level_20260906_v4"
RESULTS = BASE / "results"
QA = BASE / "qa"


def signatures():
    with (LOCK / "signatures.tsv").open() as handle:
        definitions = {
            row["score"]: (row["up"].split(), row["down"].split())
            for row in csv.DictReader(handle, delimiter="\t")
        }
    # Single-gene Hsu comparison from the locked exhaustion membership.
    for marker in ("LAG3", "PDCD1"):
        assert marker in definitions["cxex"][0]
        definitions[marker.lower()] = ([marker], [])
    return definitions


def tsv(data, filename):
    data.to_csv(filename, index=False, sep="\t", na_rep="NA", float_format="%.12g")


def read_tsv(filename):
    return pd.read_csv(filename, sep="\t", keep_default_na=False)


def json_dump(data, filename):
    filename.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def sha256(file):
    with file.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def bh(values):
    values = np.asarray(values, dtype=float)
    ix = np.flatnonzero(np.isfinite(values))
    ordered = ix[np.argsort(values[ix], kind="stable")]
    adjusted = np.full(values.shape, np.nan)
    ranks = np.arange(1, len(ix) + 1)
    adjusted[ordered] = np.minimum(
        1, np.minimum.accumulate((values[ordered] * len(ix) / ranks)[::-1])[::-1]
    )
    return adjusted


def gene_scores(matrix, selected, block_size=128):
    if not matrix.index.is_unique:
        raise ValueError("The ranking background must have unique feature names")
    definitions = signatures()
    size = len(matrix)
    indices = {}
    coverage = []
    for key in selected:
        indices[key] = []
        for direction, genes in zip(["up", "down"], definitions[key]):
            if not genes:
                continue
            found = [g for g in genes if g in matrix.index]
            coverage.append(dict(score=key, direction=direction, n_expected=len(genes),
                                 n_measured=len(found), measured=" ".join(found),
                                 missing=" ".join(g for g in genes if g not in matrix.index),
                                 background_n=size))
            valid = len(found) >= max(np.ceil(0.7 * len(genes)), min(2, len(genes)))
            indices[key].append((direction, matrix.index.get_indexer(found), valid))
    return score_blocks(matrix.index, matrix.columns, lambda a, b: matrix.iloc[:, a:b].to_numpy(),
                        indices, block_size), pd.DataFrame(coverage)


def score_blocks(genes, samples, get_block, indices, block_size):
    size = len(genes)
    answer = {key: np.full(len(samples), np.nan) for key in indices}
    for start in range(0, len(samples), block_size):
        end = min(start + block_size, len(samples))
        block = get_block(start, end)
        if not np.isfinite(block).all():
            raise ValueError("Ranking inputs must be finite")
        ranks = stats.rankdata(block, axis=0, method="min")
        for key, parts in indices.items():
            if not all(valid for _, _, valid in parts):
                continue
            total = np.zeros(end - start)
            for direction, index, _ in parts:
                mean_rank = ranks[index].mean(axis=0)
                if direction == "down":
                    mean_rank = size + 1 - mean_rank
                total += (mean_rank - (len(index) + 1) / 2) / (size - len(index)) - 0.5
            answer[key][start:end] = total
    return pd.DataFrame(answer, index=samples)


def read_geo_series(path):
    metadata = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if not line.startswith("!Sample_"):
                continue
            tag, *values = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
            if tag in ("!Sample_geo_accession", "!Sample_title"):
                metadata[tag] = values
            if tag == "!Sample_characteristics_ch1":
                key = values[0].split(":", 1)[0]
                if all(v.startswith(key + ":") for v in values):
                    metadata[key] = [v.split(":", 1)[1].strip() for v in values]
    return pd.DataFrame(metadata)


def read_geo_soft(path):
    result = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("^SAMPLE = "):
                gsm = line.strip().split(" = ", 1)[1]
                result[gsm] = {}
            elif line.startswith("!Sample_title = "):
                result[gsm]["title"] = line.strip().split(" = ", 1)[1]
            elif line.startswith("!Sample_characteristics_ch1 = "):
                field = line.strip().split(" = ", 1)[1]
                if ": " in field:
                    key, val = field.split(": ", 1)
                    result[gsm][key.lower()] = val
    return result


@lru_cache(maxsize=16)
def allocations(n, n_r):
    return np.asarray(list(itertools.combinations(range(n), n_r)), dtype=np.int32)


def rank_effect(values, group, seed=44485, ci=True):
    values = np.asarray(values, dtype=float)
    group = np.asarray(group, dtype=bool)
    measured = np.isfinite(values)
    values, group = values[measured], group[measured]
    responders, others = values[group], values[~group]
    n_r, n_nr = len(responders), len(others)
    result = dict(n_r=n_r, n_nr=n_nr, u=np.nan, auc=np.nan, cliff=np.nan,
                  auc_lwr=np.nan, auc_upr=np.nan, p=np.nan, assignments=0,
                  median_r=np.median(responders) if n_r else np.nan,
                  median_nr=np.median(others) if n_nr else np.nan)
    if not n_r or not n_nr:
        return result
    ranks = stats.rankdata(values)
    observed = ranks[group].sum()
    null = ranks[allocations(len(values), n_r)].sum(axis=1)
    center = n_r * (len(values) + 1) / 2
    p = np.mean(np.abs(null - center) >= abs(observed - center) - 1e-10)
    u = observed - n_r * (n_r + 1) / 2
    auc = u / (n_r * n_nr)
    result.update(u=u, auc=auc, cliff=2 * auc - 1, p=p, assignments=len(null))
    if ci:
        rng = np.random.default_rng(seed)
        r = rng.choice(responders, (10000, n_r, 1), replace=True)
        nr = rng.choice(others, (10000, 1, n_nr), replace=True)
        aucs = ((r > nr) + 0.5 * (r == nr)).mean(axis=(1, 2))
        result["auc_lwr"], result["auc_upr"] = np.quantile(aucs, [0.025, 0.975])
    return result
