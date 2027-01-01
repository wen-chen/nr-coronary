#!/usr/bin/env python3
"""Step 5: match motif matrices to the coronary peaks (both strands of hg38).

64 main matrices, 77 alternative matrices of 18 factors, and the other 815 JASPAR 2024 CORE vertebrate matrices.

A peak matches if its best score reaches the score exceeded by 5 in 100,000 positions of 3000 random peaks.

Output: results/motif_thresholds.csv, results/motif_hits.npz, work/motif_hits_alternative.npz,
        work/motif_hits_background.npz, work/peak_gc.npy
"""
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd, scipy.sparse as sp
from lib import PEAK_WIDTH as W, THREADS, alternative_motifs, background_motifs, best_score, encode, main_motifs, raw, read_peaks, result, scan, work
from twobit import TwoBit


def codes(p):
    g = TwoBit(raw('genome', 'hg38.2bit'))
    return encode([g.seq(c, s, e) for c, s, e in zip(p.chrom, p.start, p.end)], W)


def threshold(cal, lo):
    v = np.concatenate([scan(cal, lo).ravel(), scan(cal, lo[::-1, ::-1]).ravel()])
    return float(np.quantile(v[v > -1e8], 1 - 5e-5))


def block(p, los, thr):
    c = codes(p)
    return np.column_stack([best_score(c, lo) >= t for lo, t in zip(los, thr)]), \
        (((c == 1) | (c == 2)).sum(1) / np.maximum((c < 4).sum(1), 1)).astype(np.float32)


if __name__ == '__main__':
    peaks = read_peaks(result('coronary_peaks.bed.gz'))
    main, lo_main = main_motifs(); alt, lo_alt = alternative_motifs(); other, lo_other = background_motifs()
    ids = list(main.motif_id) + list(alt.matrix_id) + list(other.motif_id)
    los = [lo_main[i] for i in main.motif_id] + [lo_alt[i] for i in alt.matrix_id] + [lo_other[i] for i in other.motif_id]
    cal = codes(peaks.iloc[np.random.default_rng(0).choice(len(peaks), 3000, replace=False)])
    with ProcessPoolExecutor(THREADS) as ex:
        thr = list(ex.map(threshold, [cal] * len(los), los))
        parts = [peaks.iloc[i:i + 2500] for i in range(0, len(peaks), 2500)]
        out = list(ex.map(block, parts, [los] * len(parts), [thr] * len(parts)))
    H, n, m = np.vstack([o[0] for o in out]), len(main), len(main) + len(alt)
    np.save(work('peak_gc.npy'), np.concatenate([o[1] for o in out]))
    sp.save_npz(result('motif_hits.npz'), sp.csc_matrix(H[:, :n]))
    sp.save_npz(work('motif_hits_alternative.npz'), sp.csc_matrix(H[:, n:m]))
    sp.save_npz(work('motif_hits_background.npz'), sp.csc_matrix(H[:, m:]))
    pd.DataFrame(dict(motif_id=ids, set=['main'] * n + ['alternative'] * len(alt) + ['background'] * len(other), threshold=thr, matched_peaks=H.sum(0))) \
        .to_csv(result('motif_thresholds.csv'), index=False)
    print(f'{H.shape[0]:,} peaks x {H.shape[1]} matrices; matched peaks per main motif: median {int(np.median(H[:, :n].sum(0))):,}')
