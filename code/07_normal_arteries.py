#!/usr/bin/env python3
"""Step 7 (Figure S2): the same analysis in normal aorta and tibial artery (GSE184462, CATlas).

Fragments are requantified on the coronary peaks and scored with the same motif matches. The main analysis
counts cut sites (both fragment ends); overlap counting and binarization are sensitivity analyses.

Output: results/aorta_nuclei*, results/tibial_nuclei*         per-nucleus data
        results/normal_artery_comparison.csv                  rho by vessel, effect retention
        results/count_convention_sensitivity.csv              rho by counting convention
"""
import glob, os, re
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd, scipy.sparse as sp
from lib import (STRONG_RHO, THREADS, deviations, index_peaks, lsi, main_motifs, marker_peaks, pseudotime, raw,
                 read_peaks, result, save_nuclei, spearman, work)

# GEO does not state donor identity; it was resolved from the parallel ENCODE records.
DONOR = {'CR89M': 1, 'CHLWW': 1, 'JF1NU': 2, 'C1MLC': 3, 'IOBHK': 3, 'C1PX3': 4}
TYPES = [('Mesenchymal', r'Smooth Muscle|Pericyte|Fibroblast|Myofibroblast|Stromal'),
         ('Macrophage', r'Macrophage|Monocyte|Dendritic|Microglia'), ('EC', r'Endothel'),
         ('Tcell', r'T [Ll]ymphocyte|T cell|Natural Killer')]


def coarse(t): return next((n for n, p in TYPES if re.search(p, t, re.I)), 'Other')


def quantify(path, cells, peaks):
    """Two count matrices for one fragment file: cut sites, and overlapping fragments."""
    idx, row = index_peaks(peaks), pd.Series(np.arange(len(cells)), index=cells)
    shape, out = (len(peaks), len(cells)), [0, 0]
    for d in pd.read_csv(path, sep='\t', header=None, usecols=[0, 1, 2, 3], names=['chrom', 'start', 'end', 'barcode'],
                         dtype={'chrom': 'category', 'start': np.int64, 'end': np.int64, 'barcode': 'category'}, chunksize=6_000_000):
        cell = d.barcode.cat.categories.map(row).to_numpy(dtype=float, na_value=np.nan)[d.barcode.cat.codes]
        ok = ~np.isnan(cell)
        code, a, b, cell = d.chrom.cat.codes.to_numpy()[ok], d.start.to_numpy()[ok], d.end.to_numpy()[ok], cell[ok].astype(np.int64)
        P, C = ([], []), ([], [])
        for k, c in enumerate(d.chrom.cat.categories):
            if c not in idx: continue
            m = code == k
            s, e, i = idx[c]; x, y, z = a[m], b[m], cell[m]
            for pos in (x, y - 1):
                j = np.searchsorted(s, pos, 'right') - 1
                hit = (j >= 0) & (pos < e[np.maximum(j, 0)])
                P[0].append(i[j[hit]]); C[0].append(z[hit])
            lo = np.searchsorted(e, x, 'right'); n = np.maximum(np.searchsorted(s, y, 'left') - lo, 0)
            off = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
            P[1].append(i[np.repeat(lo, n) + off]); C[1].append(np.repeat(z, n))
        for v in (0, 1):
            p, c = np.concatenate(P[v]), np.concatenate(C[v])
            out[v] = out[v] + sp.csr_matrix((np.ones(p.size, np.int32), (p, c)), shape=shape)
    return out


def analyze(M, meta, markers, hits, gc):
    ok = (np.asarray((M > 0).sum(0)).ravel() >= 500) & (np.asarray(M.sum(0)).ravel() >= 1000)
    M, meta = M[:, ok], meta[ok].reset_index(drop=True)
    mes = (meta.cell_type == 'Mesenchymal').to_numpy()
    out = {}
    L = lsi(M)
    for name, X in (('count', M), ('binary', (M > 0).astype(np.int32))):
        pt, six, score = pseudotime(X, L, markers, mes)
        Z = deviations(X, hits, gc)
        out[name] = (spearman(pt, Z[:, mes])[0], pt, six, score, Z)
    return meta, mes, out


if __name__ == '__main__':
    peaks = read_peaks(result('coronary_peaks.bed.gz'))
    markers, gc, hits = marker_peaks(peaks), np.load(work('peak_gc.npy')), sp.load_npz(result('motif_hits.npz'))
    motifs, _ = main_motifs()
    cor = pd.read_csv(result('coronary_motif_trajectory.csv')).set_index('motif_id').rho.reindex(motifs.motif_id).to_numpy()
    rho = {'cut_coronary': cor, 'fragment_coronary': cor,
           'binary_coronary': pd.read_csv(work('coronary_rho_binary.csv')).rho.to_numpy()}
    cells = pd.read_csv(raw('arteries', 'GSE184462_metadata.tsv.gz'), sep='\t', usecols=['cellID', 'sample', 'tissue', 'cell type'])
    cells = cells[cells.tissue.str.contains('artery')].sort_values('cellID')
    files = sorted(glob.glob(raw('arteries', '*fragments.bed.gz')))
    assert len(files) == 6
    bed = [re.search('artery_(aorta|tibial)', f).group(1) for f in files]
    lib = [re.search(r'(artery_\w+_SM-\w+?)_rep1', os.path.basename(f)).group(1) + '_1' for f in files]
    part = [cells[cells['sample'] == s] for s in lib]
    assert all(map(len, part))
    with ProcessPoolExecutor(min(6, THREADS)) as ex:
        counts = list(ex.map(quantify, files, [p.cellID.str.split('+').str[1].to_numpy() for p in part], [peaks] * 6))
        print('fragments quantified', flush=True)
        jobs = {}
        for v in ('aorta', 'tibial'):
            k = [i for i in range(6) if bed[i] == v]
            m = pd.concat([part[i] for i in k])
            short = m['sample'].str.extract(r'SM-(\w+)_1$')[0]
            meta = pd.DataFrame(dict(sample=short, donor=short.map(DONOR), barcode=m.cellID.str.split('+').str[1],
                                     author_cell_type=m['cell type'], cell_type=m['cell type'].map(coarse)))
            for c, conv in enumerate(('cut', 'fragment')):
                jobs[v, conv] = ex.submit(analyze, sp.hstack([counts[i][c] for i in k], format='csr'), meta, markers, hits, gc)
        for (v, conv), j in jobs.items():
            meta, mes, out = j.result()
            rho[f'{conv}_{v}'] = out['count'][0]
            if conv == 'fragment': continue
            rho[f'binary_{v}'] = out['binary'][0]
            _, pt, six, score, Z = out['count']
            meta.loc[mes, 'pseudotime'], meta.loc[mes, 'sextile'] = pt, six + 1
            meta['sextile'] = meta.sextile.astype('Int64')
            meta['smc_marker_cp10k'], meta['fibromyocyte_marker_cp10k'] = score['SMC'], score['Fibromyocyte']
            save_nuclei(f'{v}_nuclei', meta, Z, motifs.motif_id)
            print(f'{v}: {len(meta):,} nuclei, {mes.sum():,} mesenchymal', flush=True)

    base = motifs[['motif_id', 'motif_name', 'class', 'group']]
    order = np.argsort(-np.abs(cor))
    t = base.assign(rho_coronary=cor, rho_aorta=rho['cut_aorta'], rho_tibial=rho['cut_tibial'])
    for v in ('aorta', 'tibial'):
        t[f'retention_{v}'] = np.where(np.abs(cor) > STRONG_RHO, np.abs(t[f'rho_{v}'] / t.rho_coronary), np.nan)
    t.iloc[order].to_csv(result('normal_artery_comparison.csv'), index=False, float_format='%.6g')
    s = base.assign(**{k: rho[k] for k in [f'{c}_{v}' for c in ('cut', 'binary', 'fragment') for v in ('coronary', 'aorta', 'tibial')]})
    s.iloc[order].to_csv(result('count_convention_sensitivity.csv'), index=False, float_format='%.6g')
    print(t.groupby('group')[['retention_aorta', 'retention_tibial']].median().round(2))
    for c in ('binary', 'fragment'):
        print(c, 'vs cut sites, Pearson r:', *(f"{v} {np.corrcoef(s['cut_' + v], s[f'{c}_{v}'])[0, 1]:.3f}" for v in ('coronary', 'aorta', 'tibial')))
