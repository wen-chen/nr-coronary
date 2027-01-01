#!/usr/bin/env python3
"""Step 1 (Figure 1): nuclear-receptor ChIP experiments in ChIP-Atlas and ReMap 2022.

Input:  raw/census/experimentList.tab; ReMap REST API (only with --remap)
Output: results/census_*.csv
"""
import csv, json, re, sys, urllib.error, urllib.request
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
from lib import config, raw, result

NR = set(open(config('nuclear_receptors.txt')).read().split())
assert len(NR) == 48
# Applied within the class "Cardiovascular": endothelial, arterial, vascular smooth muscle, and pericyte samples; heart tissue is left out.
VASCULAR = re.compile(r'HUVEC|HAEC|HPAEC|HMVEC|HBMEC|^BEC$|EA\.hy|endothel|aort|AoAF|HPAF|arter|SMC|smooth muscle|pericyte', re.I)

rows, total, tf, tfv = [], Counter(), Counter(), Counter()
with open(raw('census', 'experimentList.tab'), encoding='utf-8', errors='replace') as f:
    for line in f:
        p = line.rstrip('\n').split('\t')
        if p[1] not in ('hg38', 'mm10'): continue
        total[p[1]] += 1
        if p[2] != 'TFs and others': continue
        vascular = p[4] == 'Cardiovascular' and bool(VASCULAR.search(p[5]))
        tf[p[1]] += 1; tfv[p[1]] += vascular
        # Case-insensitive on purpose: mouse antigens are written "Esr1" and would otherwise be lost.
        if p[3].upper() in NR:
            rows.append((p[0], p[1], p[3].upper(), p[4], p[5], vascular))
d = pd.DataFrame(rows, columns=['experiment', 'genome', 'receptor', 'cell_type_class', 'cell_type', 'vascular'])
d.to_csv(result('census_chipatlas_nr_experiments.csv'), index=False)
h = d[d.genome == 'hg38']
h.cell_type_class.value_counts().rename_axis('cell_type_class').rename('experiments').reset_index() \
    .sort_values(['experiments', 'cell_type_class'], ascending=False).to_csv(result('census_by_tissue.csv'), index=False)
h.groupby('receptor').agg(experiments=('experiment', 'size'), vascular=('vascular', 'sum')).reset_index() \
    .sort_values(['experiments', 'receptor'], ascending=[False, True]).to_csv(result('census_by_receptor.csv'), index=False)
pd.DataFrame([dict(genome=g, all_records=total[g], tf_records=tf[g], tf_vascular=tfv[g], nr_experiments=int((d.genome == g).sum()),
                   nr_vascular=int(d[d.genome == g].vascular.sum())) for g in ('hg38', 'mm10')]) \
    .to_csv(result('census_totals.csv'), index=False)
print(open(result('census_totals.csv')).read())

if '--remap' in sys.argv:
    WANT = ['ESR1', 'AR', 'NR3C1', 'PGR', 'VDR', 'PPARG', 'NR2F2', 'ESR2', 'THRA', 'THRB', 'NR3C2']
    CELL = re.compile(r'HUVEC|HAEC|HCAEC|HUAEC|HMVEC|HPAEC|endothel|aort|arter|vascul|coronar|SMC|umbilical', re.I)

    def query(t):
        u = f'https://remap.univ-amu.fr/api/v1/datasets/findByTarget/target={t[0]}&taxid={t[1]}'
        try:
            with urllib.request.urlopen(u, timeout=90) as r: j = json.load(r)
        except urllib.error.HTTPError as e:                      # ReMap answers 401 or 500 when it has no dataset for a target
            m = e.read()
            if b'no experiment for target' not in m and b'target_id' not in m: raise
            j = {}
        ds = [x['dataset_name'] for x in j.get(t[0], {}).get('datasets', [])]
        v = [x for x in ds if CELL.search(x.split('.')[2] if x.count('.') > 1 else x)]
        return dict(receptor=t[0], taxid=t[1], datasets=len(ds), vascular=len(v), vascular_datasets=';'.join(sorted(v)))
    with ThreadPoolExecutor(4) as ex:
        r = pd.DataFrame(ex.map(query, [(g, t) for t in ('9606', '10090') for g in WANT]))
    r.to_csv(result('census_remap.csv'), index=False, quoting=csv.QUOTE_MINIMAL)
    print(r.to_string())
