"""Independently check supplied derived data; no model fitting or source-file changes."""
import csv
import gzip
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]


def read(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def bh(rows, column):
    selected = [(i, float(row[column])) for i, row in enumerate(rows) if row[column] not in ('NA', '', 'NaN')]
    ordered = sorted(selected, key=lambda item:item[1])
    n = len(ordered)
    output = {}
    running = 1.
    for rank in range(n, 0, -1):
        i, p = ordered[rank-1]
        running = min(running, p*n/rank)
        output[i] = running
    return output


def close(a, b):
    assert math.isclose(float(a), float(b), rel_tol=2e-10, abs_tol=1e-11), (a, b)


def verify():
    patient = read(BASE/'plot_data/Fig5_patient_scores_OS.tsv')
    key = 'patient_id' if 'patient_id' in patient[0] else 'patient'
    assert len(patient) == len({r[key] for r in patient}) == 355
    assert sum(int(r['OS']) for r in patient) == 129
    assert {r['sample_type_code'] for r in patient} <= {'01', '1'}
    labels = read(BASE/'Tables/GSE202069_RECIST_17_samples.tsv')
    assert len(labels) == len({r['sample_id'] for r in labels}) == len({r['gsm'] for r in labels}) == 17
    assert Counter(r['group'] for r in labels) == {'R':8, 'NR':9}
    st8 = [r for r in labels if r['sample_id'] == 'ST8']
    assert len(st8) == 1 and st8[0]['gsm'] == 'GSM6093820' and st8[0]['group'] == 'NR'

    tests = read(BASE/'plot_data/All_score_tests_P_and_FDR.tsv')
    assert len(tests) == 515
    all_q = bh(tests, 'p')
    assert len(all_q) == 481
    for index, q in all_q.items():
        close(q, tests[index]['q_all_score_tests'])
    families = defaultdict(list)
    for row in tests:
        families[row['family']].append(row)
    for rows in families.values():
        for index, q in bh(rows, 'p').items():
            close(q, rows[index]['q_family'])
    assert sum(r['p'] == 'NA' for r in tests) == 34

    scores = read(BASE/'plot_data/Fig6_patient_scores.tsv')
    primary = read(BASE/'plot_data/Fig6_primary_common_background.tsv')
    assert len(primary) == 8
    pairs = []
    for effect in primary:
        rows = [r for r in scores if r['cohort'] == effect['cohort'] and r['variant'] == 'common_norm'
                and r['endpoint'] == effect['endpoint']]
        assert len(rows) == len({r['sample_id'] for r in rows})
        responders = [float(r[effect['score']]) for r in rows if r['group'] == 'R']
        others = [float(r[effect['score']]) for r in rows if r['group'] == 'NR']
        assert len(responders) == int(effect['n_r']) and len(others) == int(effect['n_nr'])
        auc = sum((a>b)+.5*(a==b) for a in responders for b in others)/(len(responders)*len(others))
        close(auc, effect['auc'])
        pairs.append({'cohort':effect['cohort'], 'score':effect['score'], 'n_r':len(responders),
                      'n_nr':len(others), 'auc_recomputed':auc})
    return {'status':'PASS', 'checks':{
        'TCGA_unique_primary_patients':355, 'TCGA_deaths':129, 'RECIST_cases':17,
        'RECIST_R':8, 'RECIST_NR':9, 'ST8_NR':True,
        'registered_tests':515, 'estimated_tests':481, 'not_estimable_tests':34,
        'all_BH_values_independently_recomputed':True, 'eight_primary_AUCs_recomputed':pairs},
        'scope':'Derived-data verification; no expression processing, model refitting or figure rendering'}


if __name__ == '__main__':
    report = verify()
    print(json.dumps(report, indent=2))
    path = BASE/'QA/DERIVED_DATA_QA.json'
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
