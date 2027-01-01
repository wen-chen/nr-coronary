#!/usr/bin/env python3
"""Step 10 (Figures 3 and S1): do nuclear-receptor motifs stand out, and does the answer depend on the cells or on the axis?

Three settings: (1) all mesenchymal nuclei, marker-defined axis (main trajectory of step 6);
(2) smooth muscle and fibromyocyte clusters only, same axis standardized again within these nuclei;
(3) the nuclei of (2) on an axis defined by genes that separate the two states in RNA data, marker genes excluded.

The 64 main motifs use the deviations of step 6; the other 815 JASPAR matrices are computed here in the same way.

Output: results/all_motif_trajectory.csv     rho of 879 matrices in the three settings, percentiles, motif cluster
        results/motif_background_tests.csv   nuclear-receptor motifs against all others, by motif cluster
        results/trajectory_validation.csv    RNA-derived genes along the marker-defined axis
        results/trajectory_sextiles.csv      mean accessibility of the gene sets by sextile
        results/axis_reliability*.csv        agreement between two axes built from random halves of the same genes
        results/cluster_comparison.csv       fibromyocyte minus smooth muscle clusters within samples, without any axis
        results/depth_sensitivity.csv        the first setting repeated in subsets of nuclei chosen by sequencing depth, and without the largest sample
        results/axis_sensitivity.csv         main motifs on the marker-defined axis and 7 alternatives, with and without adjustment for technical covariates
"""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.sparse.linalg import eigsh
from sklearn.neighbors import NearestNeighbors
from lib import (THREADS, _quantile_bin, background_motifs, bh, config, index_peaks, is_nuclear_receptor, load_nuclei,
                 main_motifs, marker_peaks, read_peaks, result, work)

KEY = ['MA0497.2', 'MA0083.3', 'MA0832.2', 'MA0688.2', 'MA1969.2', 'MA1576.2', 'MA0258.2', 'MA0066.2',
       'MA2323.1', 'MA0113.4', 'MA0727.2', 'MA0007.4']                       # shown in Figure 3
def z(x): return (x - x.mean()) / x.std()
def rank(x): return z(stats.rankdata(x))


N, Zmain, ids = load_nuclei('coronary_nuclei')
M = sp.load_npz(work('coronary_matrix.npz')).tocsr(); L = np.load(work('coronary_lsi.npy')); gc = np.load(work('peak_gc.npy'))
peaks = read_peaks(result('coronary_peaks.bed.gz')); index = index_peaks(peaks)
depth = np.asarray(M.sum(0)).ravel().astype(float)
near = NearestNeighbors(n_neighbors=30, n_jobs=THREADS).fit(L).kneighbors(L)[1]
def smooth(x): return x[near].mean(1)

# ---- sets of nuclei: each cluster is named after the marker set with the highest accessibility (as in step 4)
cl = N.cluster.to_numpy(); mes = (N.cell_type == 'Mesenchymal').to_numpy()
B = np.asarray((M @ sp.csr_matrix((np.ones(cl.size), (np.arange(cl.size), cl)), shape=(cl.size, cl.max() + 1))).todense()); B = B / B.sum(0) * 1e6
lfc = np.log2((B + 1) / (B.mean(1, keepdims=True) + 1))
s = pd.DataFrame({t: lfc[i].mean(0) for t, i in marker_peaks(peaks).items() if i.size >= 30})
label = ((s - s.mean()) / s.std(ddof=0)).idxmax(axis=1).reindex(cl).to_numpy()
smc = mes & np.isin(label, ['SMC', 'Fibromyocyte'])
print('mesenchymal nuclei by cluster label', dict(Counter(label[mes])), flush=True)

# ---- gene sets
genes = pd.read_csv(config('gene_bodies.csv.gz')).set_index('gene'); markers = pd.read_csv(config('marker_genes.csv'))


def rows_of(table, pad=2000):
    out = [np.zeros(0, int)]
    for c, a, b in table[['chrom', 'start', 'end']].itertuples(index=False):
        if c in index:
            x, y, i = index[c]; out.append(i[np.searchsorted(y, a - pad, 'right'):np.searchsorted(x, b + pad, 'left')])
    return np.unique(np.concatenate(out))


def access(rows): return np.asarray(M[rows].sum(0)).ravel() / depth * 1e4


rna = pd.read_csv(result('rna_state_genes.csv'))
rna = rna[(rna.q < .05) & rna.gene.isin(genes.index) & ~rna.gene.isin(markers.gene)]
def state_genes(n): return (genes.loc[rna[rna.share_up >= .8].nlargest(n, 'log2_fc').gene], genes.loc[rna[rna.share_up <= .2].nsmallest(n, 'log2_fc').gene])


def difference(up, down, use):
    a = np.full(len(N), np.nan); a[use] = z(smooth(up)[use]) - z(smooth(down)[use]); return a


pt = N.pseudotime.to_numpy()
marker_axis = np.full(len(N), np.nan)
marker_axis[smc] = z(N.fibromyocyte_marker_cp10k.to_numpy()[smc]) - z(N.smc_marker_cp10k.to_numpy()[smc])
up, down = (access(rows_of(g)) for g in state_genes(100))
rna_axis = difference(up, down, smc)
SETTINGS = {'all_marker': (mes, pt), 'smc_marker': (smc, marker_axis), 'smc_rna': (smc, rna_axis)}

# ---- deviations of the other JASPAR matrices (same method as lib.deviations; mesenchymal nuclei only)
other, _ = background_motifs(); H = sp.load_npz(work('motif_hits_background.npz')).tocsc()
peak = np.asarray(M.sum(1)).ravel().astype(float); frac = peak / depth.sum()
bins = _quantile_bin(gc) * 25 + _quantile_bin(np.log1p(peak)); pool = {b: np.where(bins == b)[0] for b in np.unique(bins)}
Mm = M[:, mes].astype(np.float32); cell = depth[mes]


def deviation(k):
    rng, idx = np.random.default_rng(1000 + k), H[:, k].indices; need = Counter(bins[idx])
    S = [idx] + [np.concatenate([rng.choice(pool[b], n, replace=pool[b].size < n) for b, n in need.items()]) for _ in range(30)]
    X = sp.csr_matrix((np.ones(sum(map(len, S)), np.float32), (np.repeat(np.arange(31), [len(x) for x in S]), np.concatenate(S))), shape=(31, Mm.shape[0]))
    d = (X @ Mm).toarray() / np.outer([frac[x].sum() for x in S], cell) - 1
    return ((d[0] - d[1:].mean(0)) / np.maximum(d[1:].std(0), 1e-6)).astype(np.float32)


main, _ = main_motifs(); assert list(main.motif_id) == list(ids)
Z = np.zeros((len(ids) + len(other), int(mes.sum())), np.float32); Z[:len(ids)] = Zmain[:, mes]
with ThreadPoolExecutor(THREADS) as ex:
    for k, v in enumerate(ex.map(deviation, range(len(other)))): Z[len(ids) + k] = v
T = pd.concat([main[['motif_id', 'motif_name']], other], ignore_index=True)
T['class'] = ['NR' if is_nuclear_receptor(x) else 'other' for x in T.motif_name]
T['matched_peaks'] = np.concatenate([np.asarray(sp.load_npz(result('motif_hits.npz')).sum(0)).ravel(), np.asarray(H.sum(0)).ravel()]).astype(int)
print(f'{len(T)} matrices, {(T["class"] == "NR").sum()} for nuclear receptors', flush=True)

# ---- rho in each setting, pooled and within samples
sample = N['sample'].to_numpy(); inm = np.cumsum(mes) - 1
for name, (use, axis) in SETTINGS.items():
    col, a = inm[use], axis[use]; ra = rank(a); sm = sample[use]
    groups = [(g, rank(a[g])) for g in (np.where(sm == x)[0] for x in np.unique(sm)) if g.size >= 100]
    def rho(k):
        x = Z[k][col]; return float((rank(x) * ra).mean()), [float((rank(x[g]) * r).mean()) for g, r in groups]
    with ThreadPoolExecutor(THREADS) as ex: r = list(ex.map(rho, range(len(T))))
    T[f'rho_{name}'] = [x[0] for x in r]; W = np.array([x[1] for x in r])
    T[f'within_{name}'] = np.median(W, 1); T[f'same_sign_{name}'] = (np.sign(W) == np.sign(T[f'rho_{name}'].to_numpy())[:, None]).sum(1); T[f'samples_{name}'] = W.shape[1]
    ref = T.loc[T['class'] == 'other', f'rho_{name}'].abs().to_numpy()
    T[f'percentile_{name}'] = [(ref < abs(x)).mean() * 100 for x in T[f'rho_{name}']]

# ---- the same percentile among the 100 other motifs closest in the number of matched peaks
o_ = np.where(T['class'] == 'other')[0]; lp = np.log(T.matched_peaks.to_numpy())
close = [[j for j in o_[np.argsort(np.abs(lp[o_] - lp[k]), kind='stable')] if j != k][:100] for k in range(len(T))]
for name in SETTINGS:
    a = T[f'rho_{name}'].abs().to_numpy(); T[f'peak_matched_percentile_{name}'] = [(a[c] < a[k]).mean() * 100 for k, c in enumerate(close)]

# ---- quality control: doublets were not removed, so repeat setting 1 in subsets of nuclei. Depth is ranked within samples.
# 37% is the share of our nuclei that the original study retained (28,316 of 77,536); the deepest nuclei include most doublets.
share = pd.Series(depth[mes]).groupby(sample[mes]).rank(pct=True).to_numpy(); nr = (T['class'] == 'NR').to_numpy(); out = []
for name, keep in (('all mesenchymal nuclei', share > 0), ('deepest 37% of each sample', share > .63), ('without the deepest 10% of each sample', share <= .9),
                   ('without the deepest 20% of each sample', share <= .8), ('without the largest sample (GSM5342800)', sample[mes] != 'GSM5342800')):
    ra = rank(pt[mes][keep])
    with ThreadPoolExecutor(THREADS) as ex: r = np.array(list(ex.map(lambda k: float((rank(Z[k][keep]) * ra).mean()), range(len(T)))))
    ref = np.abs(r[~nr]); pct = np.array([(ref < abs(x)).mean() * 100 for x in r[nr]]); by = dict(zip(T.motif_id, r))
    out.append(dict(nuclei_used=name, nuclei=int(keep.sum()), other_95th_percentile=np.quantile(ref, .95), nr_highest_percentile=pct.max(), nr_at_or_above_95th=int((pct >= 95).sum()),
                    **{main.set_index('motif_id').motif_name[k]: by[k] for k in KEY}))
out = pd.DataFrame(out); out.to_csv(result('depth_sensitivity.csv'), index=False, float_format='%.6g'); print(out.round(3).T.to_string(), flush=True)

# ---- groups of similar motifs, so that near-duplicate matrices do not count more than once
some = np.sort(np.random.default_rng(0).choice(Z.shape[1], 8000, replace=False)); D = 1 - np.corrcoef(Z[:, some])
T['cluster'] = fcluster(linkage(D[np.triu_indices(len(T), 1)], 'average'), .5, 'distance')
T.to_csv(result('all_motif_trajectory.csv'), index=False, float_format='%.6g')
out = []
for name in SETTINGS:
    x = T.assign(a=T[f'rho_{name}'].abs(), nr=T['class'] == 'NR'); o = x[~x.nr].a; g = x.groupby('cluster').agg(a=('a', 'mean'), nr=('nr', 'mean'))
    a, b = g[g.nr >= .5].a, g[g.nr < .5].a
    out.append(dict(setting=name, nr_motifs=int(x.nr.sum()), other_motifs=len(o), nr_median=x[x.nr].a.median(), other_median=o.median(), other_95th_percentile=o.quantile(.95),
                    nr_at_or_above_95th=int((x[x.nr][f'percentile_{name}'] >= 95).sum()), nr_clusters=len(a), other_clusters=len(b), nr_cluster_median=a.median(),
                    other_cluster_median=b.median(), p_clusters=stats.mannwhitneyu(a, b).pvalue))
out = pd.DataFrame(out); out.to_csv(result('motif_background_tests.csv'), index=False, float_format='%.6g'); print(out.round(3).T.to_string(), flush=True)

# ---- is the marker axis supported by genes that did not define it?
def corr(a, x, use):
    sm = sample[use]; w = [stats.spearmanr(a[use][sm == i], x[use][sm == i])[0] for i in np.unique(sm) if (sm == i).sum() >= 100]
    r = stats.spearmanr(a[use], x[use])[0]; return dict(rho=r, within_median=np.median(w), same_sign=int((np.sign(w) == np.sign(r)).sum()), samples=len(w))


V, S6 = [], []
gsets = {'contractile markers': access(rows_of(markers[markers.cell_type == 'SMC'])), 'fibromyocyte markers': access(rows_of(markers[markers.cell_type == 'Fibromyocyte'])),
         'RNA genes higher in contractile SMC': down, 'RNA genes higher in modulated SMC': up}
for sname, use, a in (('all mesenchymal', mes, pt), ('SMC and fibromyocyte', smc, marker_axis)):
    six = np.digitize(a[use], np.quantile(a[use], np.linspace(0, 1, 7))[1:-1])
    for g, x in gsets.items():
        if g.startswith('RNA'): V.append(dict(nuclei=sname, test=g, n_genes=100, **corr(a, x, use)))
        S6 += [dict(nuclei=sname, genes=g, sextile=b + 1, mean_cp10k=x[use][six == b].mean(), relative=x[use][six == b].mean() / x[use].mean()) for b in range(6)]
V = pd.DataFrame(V); V.to_csv(result('trajectory_validation.csv'), index=False, float_format='%.6g'); print(V.round(3).to_string(), flush=True)
pd.DataFrame(S6).to_csv(result('trajectory_sextiles.csv'), index=False, float_format='%.6g')

# ---- reliability: each half of the defining genes gives its own axis; held-out genes are those of the other half
def split(job):
    (up, down), seed = job; rng = np.random.default_rng(seed)
    a, b = up.iloc[rng.permutation(len(up))], down.iloc[rng.permutation(len(down))]
    h = [(access(rows_of(a.iloc[i::2])), access(rows_of(b.iloc[i::2]))) for i in (0, 1)]; ax = [difference(u, d, smc)[smc] for u, d in h]
    return [stats.spearmanr(x, y)[0] for x, y in ((ax[0], ax[1]), (ax[0], h[1][0][smc]), (ax[0], h[1][1][smc]))]


GENES = {'marker': (markers[markers.cell_type == 'Fibromyocyte'], markers[markers.cell_type == 'SMC']), 'RNA': state_genes(100)}; R_, SPLITS = [], []
for name, g in GENES.items():
    with ThreadPoolExecutor(THREADS) as ex: w = np.array(list(ex.map(split, [(g, 100 + i) for i in range(200)])))
    SPLITS.append(pd.DataFrame(w, columns=['rho_between_halves', 'rho_held_out_modulated_genes', 'rho_held_out_contractile_genes']).assign(axis=name))
    lo, hi = np.quantile(w[:, 0], [.025, .975])
    R_.append(dict(axis=name, genes_per_direction=len(g[0]), splits=len(w), rho_between_halves=np.median(w[:, 0]), percentile_2_5=lo, percentile_97_5=hi,
                   rho_held_out_modulated_genes=np.median(w[:, 1]), rho_held_out_contractile_genes=np.median(w[:, 2])))
pd.concat(SPLITS).to_csv(result('axis_reliability_splits.csv'), index=False, float_format='%.6g')
R_ = pd.DataFrame(R_); R_.to_csv(result('axis_reliability.csv'), index=False, float_format='%.6g'); print(R_.round(3).to_string(), flush=True)

# ---- no axis: mean deviation of fibromyocyte minus smooth muscle clusters within each sample that has 20 nuclei of both
cols = []
for x in np.unique(sample):
    a, b = ((sample == x) & mes & (label == t) for t in ('SMC', 'Fibromyocyte'))
    if min(a.sum(), b.sum()) >= 20: cols.append(Z[:, inm[b]].mean(1) - Z[:, inm[a]].mean(1))
W = np.array(cols).T.astype(float)
C_ = T[['motif_id', 'motif_name', 'class']].assign(samples=W.shape[1], median_difference=np.median(W, 1), t=W.mean(1) / (W.std(1, ddof=1) / W.shape[1] ** .5),
                                                 n_same_sign=(np.sign(W) == np.sign(np.median(W, 1))[:, None]).sum(1), p=[stats.wilcoxon(x).pvalue for x in W])
C_['q'] = bh(C_.p)
for c in ('median_difference', 't'):
    ref = C_.loc[C_['class'] == 'other', c].abs().to_numpy(); C_[f'percentile_{c}'] = [(ref < abs(x)).mean() * 100 for x in C_[c]]
C_.to_csv(result('cluster_comparison.csv'), index=False, float_format='%.6g')
x = C_[C_['class'] == 'NR']; y = C_[C_['class'] == 'other']
print(f"{W.shape[1]} samples; nuclear receptors: highest percentile {x.percentile_median_difference.max():.1f} (difference), {x.percentile_t.max():.1f} (t), {(x.percentile_t >= 95).sum()} at or above 95 (t); "
      f"q<0.05 in {(x.q < .05).mean():.1%} of nuclear-receptor and {(y.q < .05).mean():.1%} of other motifs")
print(C_.set_index('motif_id').loc[KEY].round(3).to_string(), flush=True)

# ---- other axes: number of genes, promoter peaks removed, diffusion pseudotime without markers; and technical covariates
promoter = np.zeros(len(peaks), bool); tss = np.where(genes.strand == '+', genes.start, genes.end)
promoter[rows_of(pd.DataFrame(dict(chrom=genes.chrom, start=tss, end=tss)), pad=1000)] = True
axes = {'marker': marker_axis}
for n in (50, 100, 200):
    for distal in (False, True):
        a, b = (rows_of(g) for g in state_genes(n))
        if distal: a, b = a[~promoter[a]], b[~promoter[b]]
        axes[f'RNA {n} genes' + (', distal peaks' if distal else '')] = difference(access(a), access(b), smc)
X = L[smc]; n = len(X); d, i = NearestNeighbors(n_neighbors=30, n_jobs=THREADS).fit(X).kneighbors(X); sg = d[:, -1]
A = sp.csr_matrix((np.exp(-d ** 2 / (sg[:, None] * sg[i])).ravel(), (np.repeat(np.arange(n), 30), i.ravel())), shape=(n, n)); A = A.maximum(A.T)
q = sp.diags(1 / np.asarray(A.sum(1)).ravel()); A = q @ A @ q; q = sp.diags(np.asarray(A.sum(1)).ravel() ** -.5)
e, v = eigsh(q @ A @ q, k=11, which='LA', v0=np.ones(n)); o = np.argsort(-e); e, v = e[o], v[:, o]
C = v[:, 1:] * (e[1:] / (1 - e[1:])); root = np.argsort(marker_axis[smc])[:50]
dpt = np.full(len(N), np.nan); dpt[smc] = np.sqrt(((C - C[root].mean(0)) ** 2).sum(1)); axes['diffusion pseudotime'] = dpt
cov = np.column_stack([rank(np.log(depth[smc])), rank((np.asarray(gc @ M).ravel() / depth)[smc]), rank((np.asarray(promoter.astype(float) @ M).ravel() / depth)[smc]), np.ones(n)])
def residual(y): return z(y - cov @ np.linalg.lstsq(cov, y, rcond=None)[0])
ZR = np.array([rank(Z[k][inm[smc]]) for k in range(len(ids))]); ZP = np.array([residual(x) for x in ZR]); out = []; base = ZR @ rank(marker_axis[smc]) / n
for name, a in axes.items():
    a = rank(a[smc])
    for adj, x, y in (('none', ZR, a), ('depth, GC, promoter share', ZP, residual(a))):
        r = pd.Series(x @ y / n, index=ids)
        out.append(dict(axis=name, adjusted_for=adj, rho_with_marker_axis=(a * rank(marker_axis[smc])).mean(), rho_with_depth=(a * cov[:, 0]).mean(), rho_with_gc=(a * cov[:, 1]).mean(),
                        rho_with_promoter_share=(a * cov[:, 2]).mean(), r_64_motifs_vs_marker_axis=np.corrcoef(r, base)[0, 1], **{main.set_index('motif_id').motif_name[k]: r[k] for k in KEY}))
out = pd.DataFrame(out); out.to_csv(result('axis_sensitivity.csv'), index=False, float_format='%.6g'); print(out.round(2).T.to_string())
print(T.set_index('motif_id').loc[KEY].filter(regex='name|^rho|perc|same').round(3).to_string())
