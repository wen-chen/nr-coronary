"""Shared paths, readers, and statistics for all analysis steps.

Locations can be changed with environment variables:
  NRC_RAW      downloaded input data     (default: <repo>/data/raw)
  NRC_WORK     large intermediate files  (default: <repo>/work)
  NRC_RESULTS  result tables             (default: <repo>/results)
  NRC_FIGURES  figures                   (default: <repo>/figures)
  NRC_THREADS  worker threads            (default: 8, or fewer on small machines)
"""
import os
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
CONFIG = os.path.join(ROOT, 'config')
MOTIFS = os.path.join(ROOT, 'data', 'motifs')
RAW = os.environ.get('NRC_RAW', os.path.join(ROOT, 'data', 'raw'))
WORK = os.environ.get('NRC_WORK', os.path.join(ROOT, 'work'))
RESULTS = os.environ.get('NRC_RESULTS', os.path.join(ROOT, 'results'))
FIGURES = os.environ.get('NRC_FIGURES', os.path.join(ROOT, 'figures'))
THREADS = int(os.environ.get('NRC_THREADS', min(8, os.cpu_count() or 1)))

PEAK_WIDTH = 500
KETOSTEROID = {'NR3C1', 'NR3C2', 'Ar', 'AR', 'Pgr', 'PGR'}   # receptors that share one palindrome
STRONG_RHO = 0.08                                            # motifs carried into effect-retention ratios


def raw(*p): return os.path.join(RAW, *p)
def config(*p): return os.path.join(CONFIG, *p)


def work(*p):
    os.makedirs(WORK, exist_ok=True)
    return os.path.join(WORK, *p)


def result(*p):
    os.makedirs(RESULTS, exist_ok=True)
    return os.path.join(RESULTS, *p)


# ---------------------------------------------------------------- motifs
def read_jaspar(path):
    """JASPAR text format -> {matrix_id: (name, 4 x L count matrix)}, rows A, C, G, T."""
    out, mid, name, rows = {}, None, None, []
    for line in open(path):
        line = line.rstrip('\n')
        if line.startswith('>'):
            if mid: out[mid] = (name, np.array(rows, float))
            q = line[1:].split('\t')
            mid, name, rows = q[0], q[1] if len(q) > 1 else q[0], []
        elif line.strip():
            rows.append([float(x) for x in line[line.index('[') + 1:line.index(']')].split()])
    if mid: out[mid] = (name, np.array(rows, float))
    return out


def read_hocomoco(path):
    """HOCOMOCO count matrices (one position per line) -> {name: 4 x L}."""
    out, name, rows = {}, None, []
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            if name and rows: out[name] = np.array(rows, float).T
            name, rows = line[1:].split()[0], []
        elif line:
            v = [float(x) for x in line.split()]
            if len(v) == 4: rows.append(v)
    if name and rows: out[name] = np.array(rows, float).T
    return out


def log_odds(counts):
    """Log2 odds against a uniform background, with a small pseudocount."""
    q = counts + 0.01 * counts.sum(0).mean() + 0.1
    return np.log2(q / q.sum(0, keepdims=True) / 0.25).astype(np.float32)


def main_motifs():
    """The 64 matrices of the main analysis: table (sorted by ID) and {ID: log-odds}."""
    t = pd.read_csv(config('motifs.csv')).sort_values('motif_id').reset_index(drop=True)
    t['group'] = ['control' if c == 'CTL' else 'ketosteroid' if n in KETOSTEROID else 'other_NR'
                  for c, n in zip(t['class'], t.motif_name)]
    m = read_jaspar(os.path.join(MOTIFS, 'JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt'))
    return t, {i: log_odds(m[i][1]) for i in t.motif_id}


def background_motifs():
    """Every other JASPAR 2024 CORE vertebrate matrix, for comparison: table and {ID: log-odds}."""
    m = read_jaspar(os.path.join(MOTIFS, 'JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt'))
    ids = sorted(set(m) - set(pd.read_csv(config('motifs.csv')).motif_id))
    return pd.DataFrame(dict(motif_id=ids, motif_name=[m[i][0] for i in ids])), {i: log_odds(m[i][1]) for i in ids}


def is_nuclear_receptor(name):
    """True if a JASPAR motif name contains a member of the nuclear-receptor superfamily."""
    nr = set(open(config('nuclear_receptors.txt')).read().split())
    return any(p.split('(')[0].upper() in nr for p in name.split('::'))


def alternative_motifs():
    """77 alternative matrices for 18 factors (JASPAR redundant set and HOCOMOCO v11)."""
    t = pd.read_csv(config('alternative_matrices.csv'))
    j = read_jaspar(os.path.join(MOTIFS, 'JASPAR2024_CORE_vertebrates_redundant_pfms_jaspar.txt'))
    h = read_hocomoco(os.path.join(MOTIFS, 'HOCOMOCOv11_core_pcms_HUMAN_mono.txt'))
    return t, {i: log_odds(j[i][1] if s == 'JASPAR' else h[i]) for i, s in zip(t.matrix_id, t.source)}


BASE = np.full(256, 4, np.int8)
for _i, _c in enumerate('ACGT'): BASE[ord(_c)] = _i


def encode(seqs, width):
    """List of equal-length sequences -> n x width codes (A, C, G, T = 0-3; anything else = 4)."""
    out = np.full((len(seqs), width), 4, np.int8)
    for i, s in enumerate(seqs):
        if s and len(s) == width: out[i] = BASE[np.frombuffer(s.encode(), np.uint8)]
    return out


def scan(codes, lo):
    """Score every start position on one strand; positions that overlap N score about -1e9."""
    L = lo.shape[1]
    n = codes.shape[1] - L + 1
    table = np.vstack([lo, np.full((1, L), -1e9, np.float32)])
    codes = codes.astype(np.intp)
    score = np.zeros((codes.shape[0], n), np.float32)
    for j in range(L): score += table[:, j].take(codes[:, j:j + n])
    return score


def best_score(codes, lo, chunk=100):
    """Best score over both strands for each sequence (in small chunks, which is faster)."""
    out = [np.maximum(scan(c, lo).max(1), scan(c, lo[::-1, ::-1]).max(1))
           for c in (codes[i:i + chunk] for i in range(0, len(codes), chunk))]
    return np.concatenate(out) if out else np.zeros(0, np.float32)


# ---------------------------------------------------------------- peaks
def read_peaks(path):
    return pd.read_csv(path, sep='\t', header=None, names=['chrom', 'start', 'end', 'n_samples'])


def index_peaks(peaks):
    """{chrom: (starts, ends, row numbers)} for non-overlapping sorted peaks."""
    out = {}
    for c, g in peaks.groupby('chrom', sort=False):
        g = g.sort_values('start')
        out[c] = (g.start.to_numpy(np.int64), g.end.to_numpy(np.int64), g.index.to_numpy(np.int64))
    return out


def marker_peaks(peaks, pad=2000):
    """{cell type: peak rows within the marker-gene bodies +/- pad}."""
    idx, m, out = index_peaks(peaks), pd.read_csv(config('marker_genes.csv')), {}
    for t, g in m.groupby('cell_type', sort=False):
        hit = []
        for c, s, e in zip(g.chrom, g.start, g.end):
            if c not in idx: continue
            a, b, i = idx[c]
            hit.append(i[np.searchsorted(b, s - pad, 'right'):np.searchsorted(a, e + pad, 'left')])
        out[t] = np.unique(np.concatenate(hit))
    return out


# ---------------------------------------------------------------- chromatin statistics
def lsi(M, k=32):
    """Binarize, TF-IDF, truncated SVD; drop component 1 (sequencing depth); L2-normalize nuclei."""
    from scipy.sparse.linalg import svds
    X = M.astype(np.float32).tocsr()
    X.data[:] = 1.0
    n = np.asarray(X.sum(0)).ravel(); n[n == 0] = 1
    idf = np.log1p(X.shape[1] / np.maximum(np.asarray(X.sum(1)).ravel(), 1))
    X = X.multiply(sp.csr_matrix(1.0 / n)).tocsr()
    X = sp.diags(idf).dot(X)
    X.data = np.log1p(X.data * 1e4)
    _, S, Vt = svds(X, k=k, v0=np.ones(min(X.shape), X.dtype))      # fixed start vector: deterministic
    o = np.argsort(-S)
    L = (Vt[o].T * S[o])[:, 1:]
    return L / np.linalg.norm(L, axis=1, keepdims=True)


def _quantile_bin(x, n=25):
    e = np.quantile(x, np.linspace(0, 1, n + 1)); e[0] -= 1e-9; e[-1] += 1e-9
    return np.clip(np.digitize(x, e) - 1, 0, n - 1)


def deviations(M, hits, gc, n_background=30, seed=0):
    """chromVAR-style deviation z scores (motifs x nuclei).

    Expected counts are the nucleus total times the fraction of all counts in motif-matched peaks.
    Background peak sets are matched on a 25 x 25 grid of GC content and accessibility.
    """
    M, hits = M.tocsr(), hits.tocsc()
    cell = np.asarray(M.sum(0)).ravel().astype(np.float64)
    peak = np.asarray(M.sum(1)).ravel().astype(np.float64)
    frac = peak / cell.sum()
    bins = _quantile_bin(gc) * 25 + _quantile_bin(np.log1p(peak))
    pool = defaultdict(list)
    for i, b in enumerate(bins): pool[b].append(i)
    pool = {b: np.array(v) for b, v in pool.items()}

    # Draw every background set first, in a fixed order, so results do not depend on thread scheduling.
    rng, jobs = np.random.default_rng(seed), []
    for k in range(hits.shape[1]):
        idx = hits[:, k].nonzero()[0]
        need = Counter(bins[idx])
        jobs.append([idx] + [np.concatenate([rng.choice(pool[b], size=n, replace=pool[b].size < n)
                                             for b, n in need.items()]) for _ in range(n_background)])

    def one(sets):
        rows = np.repeat(np.arange(len(sets)), [len(s) for s in sets])
        cols = np.concatenate(sets)
        B = sp.csr_matrix((np.ones(cols.size), (rows, cols)), shape=(len(sets), M.shape[0]))
        exp = np.outer([frac[s].sum() for s in sets], cell)
        exp[exp <= 0] = np.nan
        dev = ((B @ M).toarray() - exp) / exp
        bg = dev[1:].astype(np.float32)
        sd = np.nanstd(bg, 0); sd[sd < 1e-6] = 1e-6
        return ((dev[0] - np.nanmean(bg, 0)) / sd).astype(np.float32)

    with ThreadPoolExecutor(THREADS) as ex:
        return np.vstack(list(ex.map(one, jobs)))


def zscore(x): return (x - x.mean()) / (x.std() + 1e-9)


def pseudotime(M, L, markers, mesenchymal, k=30, bins=6):
    """Smoothed fibromyocyte score minus smoothed contractile SMC score, for mesenchymal nuclei.

    Returns (pseudotime, sextile 0-5, {marker set: smoothed counts per 10,000 of all nuclei}).
    """
    from sklearn.neighbors import NearestNeighbors
    depth = np.asarray(M.sum(0)).ravel().astype(float); depth[depth == 0] = 1
    near = NearestNeighbors(n_neighbors=k, n_jobs=THREADS).fit(L).kneighbors(L)[1]
    s = {t: (np.asarray(M[markers[t]].sum(0)).ravel() / depth * 1e4)[near].mean(1)
         for t in ('SMC', 'Fibromyocyte')}
    pt = (zscore(s['Fibromyocyte']) - zscore(s['SMC']))[mesenchymal]
    q = np.quantile(pt, np.linspace(0, 1, bins + 1)); q[0] -= 1e-9; q[-1] += 1e-9
    return pt, np.clip(np.digitize(pt, q) - 1, 0, bins - 1), s


def spearman(x, Y):
    """Spearman rho and P of x against each row of Y."""
    r = [stats.spearmanr(x, y, nan_policy='omit') for y in Y]
    return np.array([a[0] for a in r]), np.array([a[1] for a in r])


def bh(p): return stats.false_discovery_control(np.asarray(p, float))


def save_nuclei(name, table, z, motif_ids):
    """Per-nucleus table (CSV) and motif deviations (NPZ, rounded to 3 decimals)."""
    table.to_csv(result(name + '.csv.gz'), index=False, float_format='%.5g', compression={'method': 'gzip', 'mtime': 0})
    np.savez_compressed(result(name + '_motif_z.npz'), z=np.round(z, 3).astype(np.float32),
                        motif_id=np.array(motif_ids, dtype='U12'))


def load_nuclei(name):
    z = np.load(result(name + '_motif_z.npz'))
    return pd.read_csv(result(name + '.csv.gz')), z['z'], list(z['motif_id'])
