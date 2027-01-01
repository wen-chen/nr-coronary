#!/usr/bin/env python3
"""Step 11 (optional): compare our deviation scores with the R package chromVAR in 5,000 random mesenchymal nuclei.

    python3 code/11_chromvar_check.py export      # writes work/chromvar/
    Rscript code/11_chromvar_run.R work/chromvar  # needs Bioconductor chromVAR (we used 1.32.0)
    python3 code/11_chromvar_check.py compare     # writes results/chromvar_comparison.csv
"""
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from scipy.io import mmwrite
from lib import load_nuclei, main_motifs, result, work

D = work('chromvar'); os.makedirs(D, exist_ok=True)
N, Z, ids = load_nuclei('coronary_nuclei')
use = np.sort(np.random.default_rng(11).choice(np.where(N.cell_type == 'Mesenchymal')[0], 5000, replace=False))
if sys.argv[1] == 'export':
    M = sp.load_npz(work('coronary_matrix.npz')).tocsr()[:, use]; k = np.asarray(M.sum(1)).ravel() > 0
    mmwrite(D + '/counts.mtx', M[k].tocoo()); mmwrite(D + '/hits.mtx', sp.load_npz(result('motif_hits.npz')).tocsr()[k].astype(int).tocoo())
    pd.DataFrame(dict(gc=np.load(work('peak_gc.npy'))[k])).to_csv(D + '/gc.csv', index=False)
else:
    R, ours, pt = pd.read_csv(D + '/chromvar_z.csv', index_col=0).to_numpy(), Z[:, use], N.pseudotime.to_numpy()[use]
    t = main_motifs()[0][['motif_id', 'motif_name', 'group']]
    ok = np.isfinite(R)
    t['r_z'] = [np.corrcoef(a[i], b[i])[0, 1] for a, b, i in zip(ours, R, ok)]
    t['rho_ours'] = [stats.spearmanr(pt[i], a[i])[0] for a, i in zip(ours, ok)]
    t['rho_chromvar'] = [stats.spearmanr(pt[i], b[i])[0] for b, i in zip(R, ok)]
    t.to_csv(result('chromvar_comparison.csv'), index=False, float_format='%.6g')
    print(f'r of z scores by motif: median {t.r_z.median():.3f}, minimum {t.r_z.min():.3f}; r of 64 trajectory correlations {np.corrcoef(t.rho_ours, t.rho_chromvar)[0, 1]:.3f}')
