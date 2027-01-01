#!/usr/bin/env python3
"""Step 9 (Figure 5): parse the enrichment tables published by the two source studies.

Input:  Turner et al 2022, Supplementary Data 3; Amrute et al 2026, Supplementary Table 38
Output: work/turner_motif_enrichment.csv, work/amrute_target_sets.csv
        These are rearranged copies of publisher material, so they stay in work/ and are not redistributed.
        results/published_enrichment_summary.csv   summary counts and tests reported in the paper
"""
import io, re, zipfile
import numpy as np, pandas as pd
from scipy import stats
from lib import config, raw, result, work

# ---- Turner et al: -log10 P for 332 HOMER motifs in 9 cell types
k = pd.read_excel(raw('published', 'Turner_2022_Supplementary_Data_3.xlsx'), header=3).dropna(subset=['Motif'])
types = [c for c in k.columns if c != 'Motif']
k['isNR'] = k.Motif.str.contains(r'\.NR(?:\.|_)')                 # HOMER family annotation "NR"
for t in types: k['rank_' + t] = k[t].rank(ascending=False, method='min').astype(int)


def label(m):
    s = re.sub(r'_\d+$', '', m).replace('.NR..', '.').replace('.NR', '')
    if '.' in s and s.split('.')[0] not in ('AP', 'PU1', 'RAR', 'AR', 'FOXA1'): s = s.split('.')[0]
    return s.upper().replace('..', '.')


k['name'] = k.Motif.map(label)
k.to_csv(work('turner_motif_enrichment.csv'), index=False)

# ---- Amrute et al: enrichment of 100 transcription-factor target sets
with zipfile.ZipFile(raw('published', 'Amrute_2026_Supplementary_Tables.zip')) as z:
    n = [x for x in z.namelist() if 'Supplementary_Table_38_' in x]
    t = pd.read_csv(io.BytesIO(z.read(n[0])), sep='\t')
MONTH = {m: i + 1 for i, m in enumerate('Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec'.split())}
# A spreadsheet turned three overlaps into dates ("4/76" -> "Apr-76"); the gene lists confirm the restored counts.
t['Overlap'] = t.Overlap.str.replace(r'^([A-Z][a-z]{2})-(\d+)$', lambda m: f'{MONTH[m[1]]}/{m[2]}', regex=True)
t[['overlap', 'set_size']] = t.Overlap.str.split('/', expand=True).astype(int)
assert (t.overlap == t.Genes.str.count(';') + 1).all()
t['TF'] = t.Term.str.split().str[0]
t['isNR'] = t.TF.isin(set(open(config('nuclear_receptors.txt')).read().split()))
t = t.sort_values('Adjusted P-value', kind='stable').reset_index(drop=True)
t['rank'] = np.arange(1, len(t) + 1)
t['nlq'] = -np.log10(t['Adjusted P-value'])
t[['Term', 'TF', 'isNR', 'rank', 'overlap', 'set_size', 'P-value', 'Adjusted P-value', 'nlq']].to_csv(work('amrute_target_sets.csv'), index=False)

nr, rho = k[k.isNR], stats.spearmanr(t.set_size, t.nlq)
s = {'HOMER motifs scored': len(k), 'HOMER nuclear-receptor motifs': len(nr),
     **{f'nuclear-receptor motifs in top 11, {c}': int((nr['rank_' + c] <= 11).sum()) for c in ['Pericyte']},
     **{f'nuclear-receptor motifs in top 20, {c}': int((nr['rank_' + c] <= 20).sum()) for c in types},
     'target sets tested': len(t), 'rank of AR target set': int(t.loc[t.TF == 'AR', 'rank'].iloc[0]),
     'rank of ESR1 target set': int(t.loc[t.TF == 'ESR1', 'rank'].iloc[0]),
     'median set size, nuclear receptors': t[t.isNR].set_size.median(), 'median set size, others': t[~t.isNR].set_size.median(),
     'set size vs significance, Spearman rho': round(rho[0], 3), 'set size vs significance, P': round(rho[1], 2)}
pd.Series(s).rename_axis('quantity').rename('value').to_csv(result('published_enrichment_summary.csv'))
print(open(result('published_enrichment_summary.csv')).read())
