#!/usr/bin/env python3
"""Compare a rerun with the results shipped in this repository.

    python3 code/check_results.py rerun/results [tolerance]

Prints the largest difference per table. Exit status 1 if a table is missing, has other rows or labels, or
differs by more than the tolerance (default 0.002, absolute or relative, whichever is more lenient). In the
per-nucleus tables, up to 0.1% of nuclei may differ by more, because nearest-neighbor smoothing can pick another
neighbor when the linear algebra library rounds differently; their number is printed. Percentiles in
all_motif_trajectory.csv and depth_sensitivity.csv may shift by up to two ranks
(one rank for the peak-matched percentiles, which have only 100 references).
"""
import glob, os, sys
import numpy as np, pandas as pd
import scipy.sparse as sp
from lib import ROOT

new, tol, bad = sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 2e-3, 0
for f in sorted(glob.glob(os.path.join(ROOT, 'results', '*.[cbn]*'))):
    n = os.path.basename(f); g = os.path.join(new, n)
    if n == 'chromvar_comparison.csv' and not os.path.exists(g): print(f'skipped  {n} (optional step 11)'); continue
    if not os.path.exists(g): print(f'MISSING  {n}'); bad = 1; continue
    if n == 'motif_hits.npz': worst, where = abs(sp.load_npz(f).astype(int) - sp.load_npz(g).astype(int)).max(), 'matches'
    elif n.endswith('.npz'):
        a, b = np.load(f)['z'], np.load(g)['z']
        worst, where = (np.abs(a - b).max(), 'z') if a.shape == b.shape else (np.inf, 'shape')
    else:
        kw = dict(sep='\t', header=None) if '.bed' in n else {}
        a, b = pd.read_csv(f, **kw), pd.read_csv(g, **kw)
        if '.bed' not in n:                                    # row order may differ only between tied values
            key = [c for c in a if not pd.api.types.is_float_dtype(a[c])]
            if not n.endswith('_nuclei.csv.gz'): a, b = (x.sort_values(key).reset_index(drop=True) for x in (a, b))
        worst, where, off = 0.0, '', np.zeros(len(a), bool)
        if a.shape != b.shape: worst, where = np.inf, f'shape {a.shape} vs {b.shape}'
        else:
            for c in a:
                x, y = a[c], b[c]
                if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
                    x, y = x.to_numpy(float, na_value=np.nan), y.to_numpy(float, na_value=np.nan)
                    if (np.isnan(x) != np.isnan(y)).any(): d = np.inf
                    else:
                        e = np.minimum(np.abs(x - y), np.abs(x - y) / np.maximum(np.abs(x), 1e-300))
                        if n in ('all_motif_trajectory.csv', 'depth_sensitivity.csv') and 'percentile' in c and '95th' not in c: e = np.where(np.abs(x - y) < (1.01 if 'peak_matched' in c else .25), 0, e)   # one rank of 100, or two of 808
                        if n.endswith('_nuclei.csv.gz'): off |= np.nan_to_num(e) > tol; e = e[~off]
                        d = np.nanmax(e, initial=0)
                else: d = 0 if x.fillna('').astype(str).equals(y.fillna('').astype(str)) else np.inf
                if d > worst: worst, where = d, str(c)
            if off.any(): where += f'; {off.sum()} of {len(off):,} nuclei differ by more'
            if off.mean() > 1e-3: worst = np.inf
    ok = worst <= tol; bad |= not ok
    print(f"{'ok      ' if ok else 'DIFFERS '} {n:42s} {worst:.2g} {where}")
sys.exit(int(bad))
