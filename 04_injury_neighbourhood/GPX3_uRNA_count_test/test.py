"""Paired tests of the unexplained uRNA count per neighbourhood centre (Supplementary Results S7.3).

Compares injured with reference neighbourhoods within each patient, for the 960
shared genes combined and for GPX3. Two-sided exact Wilcoxon signed-rank test,
Holm correction across the two cohorts for each measure.
Run from this folder: python test.py
"""
from pathlib import Path

import pandas as pd
from scipy.stats import wilcoxon

source = Path(__file__).resolve().parent.parent / 'GPX3_PT_BH960'
pairs = pd.read_csv(source / 'inputs/all_gene_patient_pairs.csv')
shared = set(pd.read_csv(source / 'results/pairs.csv').gene)
assert len(shared) == 960
pairs = pairs[pairs.gene.isin(shared)]

rows = []
for measure, data in [('960 shared genes', pairs), ('GPX3', pairs[pairs.gene == 'GPX3'])]:
    tests = []
    for cohort, d in data.groupby('study'):
        t = d.groupby('sample').agg(
            ref=('ref_observed', 'sum'), inj=('inj_observed', 'sum'),
            ref_centers=('ref_centers', 'first'), inj_centers=('inj_centers', 'first'))
        ref, inj = t.ref / t.ref_centers, t.inj / t.inj_centers
        change = 100 * (inj / ref - 1)
        tests.append(dict(
            measure=measure, cohort=cohort, patients=len(t),
            median_change_pct=change.median(), min_change_pct=change.min(),
            max_change_pct=change.max(), patients_lower=int((change < 0).sum()),
            p=wilcoxon(inj - ref, method='exact').pvalue))
    tests.sort(key=lambda r: r['p'])
    adjusted = 0
    for k, r in enumerate(tests):
        adjusted = max(adjusted, min(1, (len(tests) - k) * r['p']))
        r['p_holm'] = adjusted
    rows += tests

result = pd.DataFrame(rows).sort_values(['measure', 'cohort'])
result.to_csv(Path(__file__).resolve().parent / 'results.csv', index=False)
print(result.to_string(index=False))
