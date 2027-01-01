#!/usr/bin/env python3
"""Step 4 (Figure 3a): dimension reduction, clustering, and cell-type annotation of coronary nuclei.

Clusters are labeled from marker-peak accessibility: log2 fold change against the all-cluster mean, z-scored
across clusters. Marker sets covering fewer than 30 peaks are not used. SMC, pericyte, fibromyocyte, and
fibroblast clusters form a continuum and are merged as "Mesenchymal". UMAP is for display only.

The clusters, labels, and UMAP used in the paper are shipped as config/coronary_annotation.csv.gz and are used by
default. --rebuild derives them again. Rounding in the decomposition can then move a few nuclei between clusters
(2 of 52,058 mesenchymal nuclei in our test), and the UMAP layout differs, so the last digits of rho can change.

Output: work/coronary_lsi.npy, work/coronary_annotation.csv
"""
import sys
import numpy as np, pandas as pd, scipy.sparse as sp
from lib import config, lsi, marker_peaks, read_peaks, result, work

MERGED = {'SMC', 'Pericyte', 'Fibromyocyte', 'Fibroblast'}
M = sp.load_npz(work('coronary_matrix.npz'))
nuclei = pd.read_csv(work('coronary_nuclei_qc.csv'))
L = lsi(M); np.save(work('coronary_lsi.npy'), L)
print('LSI', L.shape, flush=True)
paper = pd.read_csv(config('coronary_annotation.csv.gz'))
if '--rebuild' not in sys.argv:
    n = len(nuclei)
    nuclei = nuclei.merge(paper, on=['sample', 'barcode'])
    assert len(nuclei) == n
    nuclei.to_csv(work('coronary_annotation.csv'), index=False)
    print(nuclei.cell_type.value_counts().to_string())
    sys.exit()

from sklearn.cluster import KMeans
K = 22
cl = KMeans(n_clusters=K, n_init=10, random_state=0).fit(L).labels_

B = np.asarray((M @ sp.csr_matrix((np.ones(cl.size), (np.arange(cl.size), cl)), shape=(cl.size, K))).todense())
B = B / B.sum(0, keepdims=True) * 1e6                             # pseudobulk CPM: peaks x clusters
lfc = np.log2((B + 1) / (B.mean(1, keepdims=True) + 1))
mk = {t: i for t, i in marker_peaks(read_peaks(result('coronary_peaks.bed.gz'))).items() if i.size >= 30}
types = list(mk)
S = np.column_stack([lfc[mk[t]].mean(0) for t in types])
Z = (S - S.mean(0)) / (S.std(0) + 1e-9)
name = []
for k in range(K):
    o = np.argsort(-Z[k]); t, z, gap = types[o[0]], Z[k, o[0]], Z[k, o[0]] - Z[k, o[1]]
    name.append('Mesenchymal' if t in MERGED and z > 0.4 else t if t not in MERGED and z > 1.2 and gap > 0.3 else 'Unassigned')
    print(f'  cluster {k:2d}  n={(cl == k).sum():5d}  {name[-1]:12s} best={t} z={z:.2f}')
nuclei['cluster'], nuclei['cell_type'] = cl, np.array(name)[cl]
print(nuclei.cell_type.value_counts().to_string(), flush=True)

import umap
nuclei[['umap1', 'umap2']] = umap.UMAP(n_neighbors=30, min_dist=0.3, random_state=0).fit_transform(L)
same = (nuclei.merge(paper, on=['sample', 'barcode']).eval('cell_type_x == cell_type_y')).mean()
print(f'cell-type labels identical to the paper: {same:.3%}')
nuclei.to_csv(work('coronary_annotation.csv'), index=False)
