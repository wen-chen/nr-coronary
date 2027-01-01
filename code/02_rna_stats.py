#!/usr/bin/env python3
"""Step 2b (Figure 2c, 2d): donor-level tests. Donors, not nuclei, are the unit of analysis.

Input:  results/rna_donor_level.csv, results/rna_donors.csv
Output: results/rna_smc_vs_modulated_smc.csv, results/rna_sex.csv
"""
import numpy as np, pandas as pd
from scipy import stats
from lib import bh, result

d = pd.read_csv(result('rna_donor_level.csv')).merge(pd.read_csv(result('rna_donors.csv')), on='sample')


def paired(d):
    p = d[d.celltype.isin(['SMC', 'modSMC'])].pivot_table(index=['gene', 'sample'], columns='celltype', values='detection_rate').dropna()
    r = [dict(gene=g, n_donors=len(q), median_change_pp=np.median(q.modSMC - q.SMC) * 100,
              p=stats.wilcoxon(q.modSMC, q.SMC).pvalue if (q.modSMC != q.SMC).any() else 1.0) for g, q in p.groupby('gene')]
    r = pd.DataFrame(r); r['q'] = bh(r.p)                        # test family: all 50 panel and marker genes
    return r


def by_sex(d):
    s, r = d[d.celltype == 'SMC'], []
    for g in ['PGR', 'AR', 'ESR1', 'ESR2', 'NR3C1', 'THRB']:
        f, m = (s[(s.gene == g) & (s.sex == x)].detection_rate for x in 'FM')
        r.append(dict(gene=g, n_female=len(f), n_male=len(m), median_female=f.median(), median_male=m.median(), p=stats.mannwhitneyu(f, m).pvalue))
    return pd.DataFrame(r)


for f, name in ((paired, 'rna_smc_vs_modulated_smc.csv'), (by_sex, 'rna_sex.csv')):
    t = f(d).merge(f(d[d.under_18 == 0]), on='gene', suffixes=('', '_adults_only'))
    t.to_csv(result(name), index=False)
    print(t.round(4).to_string())
