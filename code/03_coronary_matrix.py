#!/usr/bin/env python3
"""Step 3 (Figure 3): common peak set, joint peak-by-nucleus matrix, and quality control for GSE175621.

Peaks:   sample peak midpoints -> 250-bp bins -> 500-bp windows accepted in order of decreasing sample
         support (at least 3 samples), without overlap or adjacency.
Nuclei:  at least 500 peaks and 1000 counts.  Peaks kept: present in at least 0.5% of those nuclei.

The consensus peak set used in the paper is shipped as config/consensus_peaks.bed.gz and is used by default.
--rebuild derives it again from the sample peaks. Windows with equal support are then ordered by NumPy's sort,
which can differ between processors, so a rebuilt set may not be identical on another machine.

Output: work/coronary_matrix.npz, work/coronary_nuclei_qc.csv, results/coronary_peaks.bed.gz
"""
import sys
from concurrent.futures import ProcessPoolExecutor
import h5py, numpy as np, pandas as pd, scipy.sparse as sp
from lib import PEAK_WIDTH as W, THREADS, config, index_peaks, raw, read_peaks, result, work

SAMPLES = pd.read_csv(config('coronary_samples.csv'))


def load(i, counts=True):
    s = SAMPLES.iloc[i]
    with h5py.File(raw('coronary', f'{s["sample"]}_{s.library}_filtered_peak_bc_matrix.h5')) as h:
        m = h['matrix']
        ids = pd.Series(m['features']['id'].asstr()[:]).str.extract(r'^(.+):(\d+)-(\d+)$')
        ids.columns = ['chrom', 'start', 'end']; ids = ids.astype({'start': np.int64, 'end': np.int64})
        if not counts: return ids
        X = sp.csc_matrix((m['data'][:], m['indices'][:], m['indptr'][:]), shape=tuple(m['shape'][:]))
        return ids, m['barcodes'].asstr()[:], X.tocsr()


def rebuild(ex):
    p = pd.concat([d.assign(sample=i, bin=(d.start + d.end) // 2 // 250) for i, d in enumerate(ex.map(load, range(len(SAMPLES)), [False] * len(SAMPLES)))])
    p = p[~p.chrom.str.contains('_')]
    out = []
    for c, g in p.groupby('chrom'):
        n = g.drop_duplicates(['bin', 'sample']).groupby('bin').size()
        bins, support, used = n.index.to_numpy(), n.to_numpy(np.int32), set()
        for i in np.argsort(-support):
            if support[i] < 3: break
            mid = int(bins[i]) * 250 + 125; k = mid // W
            if used & {k - 1, k, k + 1}: continue
            used.add(k); out.append((c, mid - W // 2, mid + W // 2, int(support[i])))
    return pd.DataFrame(sorted(out), columns=['chrom', 'start', 'end', 'n_samples'])


def assign(i, peaks):
    """Counts of one sample on the consensus peaks (largest overlap, at least 100 bp)."""
    ids, barcodes, X = load(i)
    idx, target = index_peaks(peaks), np.full(len(ids), -1)
    for j, (c, a, b) in enumerate(zip(ids.chrom, ids.start, ids.end)):
        if c not in idx: continue
        s, e, r = idx[c]
        lo, hi = np.searchsorted(e, a, 'right'), np.searchsorted(s, b, 'left')
        if hi <= lo: continue
        ov = np.minimum(e[lo:hi], b) - np.maximum(s[lo:hi], a); k = int(np.argmax(ov))
        if ov[k] >= 100: target[j] = r[lo + k]
    ok = np.where(target >= 0)[0]
    P = sp.csr_matrix((np.ones(ok.size, np.int32), (target[ok], ok)), shape=(len(peaks), len(ids)))
    return (P @ X).astype(np.int32).tocsc(), barcodes


if __name__ == '__main__':
    with ProcessPoolExecutor(THREADS) as ex:
        shipped = read_peaks(config('consensus_peaks.bed.gz'))
        peaks = shipped
        if '--rebuild' in sys.argv:
            peaks = rebuild(ex)
            print('rebuilt peak set identical to the shipped one:', peaks.equals(shipped))
        print(f'consensus peaks: {len(peaks):,}', flush=True)
        parts = list(ex.map(assign, range(len(SAMPLES)), [peaks] * len(SAMPLES)))
    M = sp.hstack([p[0] for p in parts], format='csc')
    nuclei = pd.concat([pd.DataFrame(dict(sample=s, barcode=p[1])) for s, p in zip(SAMPLES['sample'], parts)], ignore_index=True)
    print(f'joint matrix: {M.shape[0]:,} peaks x {M.shape[1]:,} nuclei', flush=True)
    del parts
    ok = (np.diff(M.indptr) >= 500) & (np.asarray(M.sum(0)).ravel() >= 1000)
    M, nuclei = M[:, ok].tocsr(), nuclei[ok].merge(SAMPLES, on='sample')
    keep = np.diff(M.indptr) >= max(10, int(0.005 * M.shape[1]))
    M, peaks = M[keep], peaks[keep]
    print(f'after quality control: {M.shape[0]:,} peaks x {M.shape[1]:,} nuclei, {nuclei["sample"].nunique()} samples')
    print('samples removed:', sorted(set(SAMPLES['sample']) - set(nuclei['sample'])))
    sp.save_npz(work('coronary_matrix.npz'), M, compressed=False)
    nuclei.to_csv(work('coronary_nuclei_qc.csv'), index=False)
    peaks.to_csv(result('coronary_peaks.bed.gz'), sep='\t', header=False, index=False, compression={'method': 'gzip', 'mtime': 0})
