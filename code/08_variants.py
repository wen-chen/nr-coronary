#!/usr/bin/env python3
"""Step 8 (Figure 4): do smooth muscle caQTLs and CAD GWAS variants act through nuclear-receptor motifs?

Input:  Supplementary Tables 25 and 36 of Amrute et al (read from the downloaded archive), hg38
        config/common_snvs.csv.gz (common variants in the coronary peaks; see make_common_snvs.py)
Output: results/caqtl_*.csv, results/gwas_*.csv   (summary statistics by motif and motif class)
        The main GWAS test uses matched common variants (gwas_matched_*.csv). The test against random
        substitutions in the same peaks (gwas_class_enrichment.csv, gwas_motif_enrichment.csv) is a sensitivity analysis.
        results/variant_input_checks.csv          (input counts and reference-allele check)
        work/caqtl_scores.csv.gz, work/gwas_scores.csv.gz   (scores by variant; not redistributed)
"""
import io, zipfile
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
from scipy import stats
from lib import (THREADS, background_motifs, best_score, bh, config, encode, index_peaks, is_nuclear_receptor, main_motifs, raw,
                 read_peaks, result, work)
from twobit import TwoBit

motifs, LO = main_motifs()
IDS = list(motifs.motif_id)
THR = pd.read_csv(result('motif_thresholds.csv')).query('set == "main"').set_index('motif_id').threshold
LMAX = max(m.shape[1] for m in LO.values())
genome = TwoBit(raw('genome', 'hg38.2bit'))
CHECK = {}
GROUPS = ['control', 'ketosteroid', 'other_NR']


def table(prefix):
    with zipfile.ZipFile(raw('published', 'Amrute_2026_Supplementary_Tables.zip')) as z:
        n = [x for x in z.namelist() if x.split('/')[-1].startswith(prefix)]
        assert len(n) == 1, n
        return pd.read_csv(io.BytesIO(z.read(n[0])), sep='\t')


def _pair(job):
    lo, ref, alt = job
    a, b = LMAX - lo.shape[1], LMAX + lo.shape[1] - 1
    return best_score(ref[:, a:b], lo), best_score(alt[:, a:b], lo)


def score(v, ex):
    """Best score of both alleles for all motifs, over a window of +/-(motif length - 1) bases."""
    seq = [genome.seq(c, p - LMAX, p + LMAX - 1) for c, p in zip(v.chrom, v.pos)]
    ok = np.array([s is not None and len(s) == 2 * LMAX - 1 and s[LMAX - 1] == r for s, r in zip(seq, v.ref)])
    v = v[ok].reset_index(drop=True)
    ref = encode([s for s, k in zip(seq, ok) if k], 2 * LMAX - 1)
    alt = ref.copy(); alt[:, LMAX - 1] = ['ACGT'.index(a) for a in v.alt]
    s = list(ex.map(_pair, [(LO[m], ref, alt) for m in IDS]))
    print(f'  {len(v):,} variants scored, {(~ok).sum()} dropped (reference allele differs from hg38)', flush=True)
    return v, pd.DataFrame({m: x[0] for m, x in zip(IDS, s)}), pd.DataFrame({m: x[1] for m, x in zip(IDS, s)})


def caqtl(ex):
    t = table('Supplementary_Table_25_')
    CHECK['caQTL lead variants'] = len(t)
    CHECK['caQTL reference alleles that match hg38'] = sum(genome.seq(f'chr{c}', p - 1, p) == r for c, p, r in zip(t.chrom, t.pos, t.ref.str.upper()))
    p = t.fID.str.split('_', expand=True)
    start, end = p[1].astype(int), p[2].astype(int)
    inside = (p[0] == 'chr' + t.chrom.astype(str)) & (t.pos >= start) & (t.pos < end)
    dist = np.where(inside, 0, np.minimum((t.pos - start).abs(), (t.pos - end).abs()))
    n, edge = np.histogram(dist[dist > 0] / 1000, bins=40)
    pd.DataFrame(dict(bin_start_kb=edge[:-1], bin_end_kb=edge[1:], variants=n)).to_csv(result('caqtl_distance_histogram.csv'), index=False)
    pd.DataFrame([dict(lead_variants=len(t), inside_peak=int(inside.sum()), percent_inside=inside.mean() * 100, max_distance_kb=dist.max() / 1000)]) \
        .to_csv(result('caqtl_location.csv'), index=False)

    v = pd.DataFrame(dict(chrom='chr' + t.chrom.astype(str), pos=t.pos, ref=t.ref.str.upper(), alt=t.alt.str.upper(), effect=t.B - 0.5, inside=inside))
    # Keep in-peak records first, then unique positions: a variant can also be the lead variant of a peak it lies outside.
    v, r, a = score(v[v.inside].drop_duplicates(['chrom', 'pos']), ex)
    pd.concat([v, r.add_prefix('ref_'), a.add_prefix('alt_')], axis=1).to_csv(work('caqtl_scores.csv.gz'), index=False)
    d, present = (r - a).to_numpy(), ((r >= THR[IDS]) | (a >= THR[IDS])).to_numpy()
    eff = np.sign(v.effect.to_numpy())
    rows = []
    for k, m in enumerate(motifs.itertuples()):
        i = present[:, k] & (d[:, k] != 0) & (eff != 0)
        if i.sum() >= 5: rows.append((m.motif_id, m.motif_name, m.group, int(i.sum()), int((np.sign(d[i, k]) != eff[i]).sum())))
    o = pd.DataFrame(rows, columns=['motif_id', 'motif_name', 'group', 'variants', 'concordant'])
    o['percent'] = o.concordant / o.variants * 100
    o.sort_values(['percent', 'variants'], ascending=False, kind='stable').to_csv(result('caqtl_motif_concordance.csv'), index=False)
    rows = []
    for g in GROUPS:                                              # one observation per variant: largest allelic difference
        k = (motifs.group == g).to_numpy()
        x = np.where(present[:, k], d[:, k], 0)
        best = np.sign(x[np.arange(len(x)), np.abs(x).argmax(1)])
        i = (best != 0) & (eff != 0); n, c = int(i.sum()), int((best[i] != eff[i]).sum())
        lo, hi = stats.beta.ppf([.025, .975], c + .5, n - c + .5)
        rows.append((g, c, n, c / n * 100, lo * 100, hi * 100, stats.binomtest(c, n, 0.5).pvalue))
    c = pd.DataFrame(rows, columns=['group', 'concordant', 'variants', 'percent', 'ci_low', 'ci_high', 'p'])
    c.to_csv(result('caqtl_class_concordance.csv'), index=False); print(c.round(3).to_string())


    # ---- the same measure for every JASPAR matrix, to put reversed motifs in context
    other, lo_all = background_motifs(); lo_all.update(LO)
    tab = pd.concat([motifs[['motif_id', 'motif_name']], other], ignore_index=True)
    thr = pd.read_csv(result('motif_thresholds.csv')).query('set != "alternative"').set_index('motif_id').threshold
    w = max(m.shape[1] for m in lo_all.values())
    ref = encode([genome.seq(c, p - w, p + w - 1) for c, p in zip(v.chrom, v.pos)], 2 * w - 1)
    alt = ref.copy(); alt[:, w - 1] = ['ACGT'.index(a) for a in v.alt]
    rows = []
    for m in tab.itertuples():
        lo = lo_all[m.motif_id]; a, b = w - lo.shape[1], w + lo.shape[1] - 1
        x, y = best_score(ref[:, a:b], lo), best_score(alt[:, a:b], lo)
        i = ((x >= np.float32(thr[m.motif_id])) | (y >= np.float32(thr[m.motif_id]))) & (x != y) & (eff != 0)
        n, c = int(i.sum()), int((np.sign(x - y)[i] != eff[i]).sum())
        if n >= 5: rows.append((m.motif_id, m.motif_name, 'NR' if is_nuclear_receptor(m.motif_name) else 'other', n, c, c / n * 100, stats.binomtest(c, n, 0.5).pvalue))
    o = pd.DataFrame(rows, columns=['motif_id', 'motif_name', 'class', 'variants', 'concordant', 'percent', 'p']); o['q'] = bh(o.p)
    o.sort_values(['p', 'motif_id']).to_csv(result('caqtl_all_motifs.csv'), index=False)
    print(f'{len(o)} JASPAR motifs, median concordance {o.percent.median():.1f}%')


def enrichment(f, b):
    """Haldane-corrected odds ratio with Wald 95% CI, and Fisher exact P."""
    n = np.array([f.sum(), (~f).sum(), b.sum(), (~b).sum()]); w = n + 0.5
    l, se = np.log(w[0] * w[3] / (w[1] * w[2])), np.sqrt((1 / w).sum())
    return dict(cad_variants=int(n[0]), background_variants=int(n[2]), odds_ratio=np.exp(l), ci_low=np.exp(l - 1.96 * se),
                ci_high=np.exp(l + 1.96 * se), p=stats.fisher_exact([n[:2], n[2:]])[1])


def detectable(p0, n1, n0):
    """Smallest odds ratio (step 0.02) detectable with 80% power at a two-sided alpha of 0.05."""
    for o in np.arange(1.02, 12, 0.02):
        p1 = o * p0 / (1 - p0 + o * p0); pb = (p1 * n1 + p0 * n0) / (n1 + n0)
        se0, se1 = np.sqrt(pb * (1 - pb) * (1 / n1 + 1 / n0)), np.sqrt(p1 * (1 - p1) / n1 + p0 * (1 - p0) / n0)
        if stats.norm.cdf((abs(p1 - p0) - 1.96 * se0) / se1) >= 0.80: return o
    return np.nan


def gwas(ex):
    t = table('Supplementary_Table_36_')
    u = t.drop_duplicates(['chromosome', 'base_pair_location'])
    eff, oth = u.effect_allele.str.upper(), u.other_allele.str.upper()
    ref = pd.Series([genome.seq(c, p - 1, p) for c, p in zip(u.chromosome, u.base_pair_location)], index=u.index)
    fg = pd.DataFrame(dict(chrom=u.chromosome, pos=u.base_pair_location, ref=ref, alt=np.where(ref == oth, eff, oth), cad=True))
    CHECK.update({'CAD variant records': len(t), 'unique CAD variants': len(u), 'peaks with a CAD variant': len(t[['chr', 'start', 'end']].drop_duplicates()),
                  'unique CAD variants with an allele that matches hg38': int(((ref == eff) | (ref == oth)).sum())})
    known, rng, bg = set(zip(fg.chrom, fg.pos)), np.random.default_rng(0), []
    for c, s, e in t[['chr', 'start', 'end']].drop_duplicates().to_numpy():
        for _ in range(30):                                       # up to 30 random variants in the same peak
            p = int(rng.integers(s + LMAX, max(s + LMAX + 1, e - LMAX)))
            if (c, p) in known: continue
            r = genome.seq(c, p - 1, p)
            if r not in tuple('ACGT'): continue
            a = 'ACGT'[int(rng.integers(0, 4))]
            while a == r: a = 'ACGT'[int(rng.integers(0, 4))]
            bg.append((c, p, r, a, False))
    v, r, a = score(pd.concat([fg, pd.DataFrame(bg, columns=fg.columns)], ignore_index=True), ex)
    pd.concat([v, r.add_prefix('ref_'), a.add_prefix('alt_')], axis=1).to_csv(work('gwas_scores.csv.gz'), index=False)
    hit = ((r >= THR[IDS]) != (a >= THR[IDS])).to_numpy()          # disrupted: exactly one allele passes
    cad = v.cad.to_numpy(bool)
    rows = []
    for g in GROUPS + ['all_NR']:
        k = (motifs['class'] == 'NR') if g == 'all_NR' else (motifs.group == g)
        x = hit[:, k.to_numpy()].any(1)
        rows.append(dict(group=g, motifs=int(k.sum()), cad_total=int(cad.sum()), background_total=int((~cad).sum()), **enrichment(x[cad], x[~cad]),
                         background_rate=x[~cad].mean(), detectable_or=detectable(x[~cad].mean(), cad.sum(), (~cad).sum())))
    c = pd.DataFrame(rows); c.to_csv(result('gwas_class_enrichment.csv'), index=False); print(c.round(4).to_string())
    m = pd.DataFrame([dict(motif_id=x.motif_id, motif_name=x.motif_name, group=x.group, **enrichment(hit[cad, k], hit[~cad, k])) for k, x in enumerate(motifs.itertuples())])
    m['q'] = bh(m.p)                                              # test family fixed in advance: all 64 motifs
    m.sort_values('p', kind='stable').to_csv(result('gwas_motif_enrichment.csv'), index=False); print(m.sort_values('p').head(4).round(4).to_string())


def matched(ex, per_variant=50, boot=4000, draws=20000):
    """CAD variants against common variants matched on allele frequency, substitution type, and local GC content.

    Variants in linkage disequilibrium are not independent, so confidence intervals resample regions separated by at least
    500 kb. P values compare the CAD count with counts obtained by drawing one matched variant for each CAD variant.
    """
    rng = np.random.default_rng(3)
    t = table('Supplementary_Table_36_').drop_duplicates(['chromosome', 'base_pair_location'])
    ref = np.array([genome.seq(c, p - 1, p) for c, p in zip(t.chromosome, t.base_pair_location)])
    eff, oth = t.effect_allele.str.upper(), t.other_allele.str.upper()
    F = pd.DataFrame(dict(chrom=t.chromosome, pos=t.base_pair_location, ref=ref, alt=np.where(ref == oth, eff, oth),
                          maf=np.minimum(t.effect_allele_frequency, 1 - t.effect_allele_frequency))).sort_values(['chrom', 'pos']).reset_index(drop=True)
    F['region'] = ((F.chrom != F.chrom.shift()) | (F.pos.diff() > 5e5)).cumsum()
    ix = index_peaks(read_peaks(result('coronary_peaks.bed.gz')))
    def in_peak(c, p):
        if c not in ix: return False
        j = np.searchsorted(ix[c][0], p - 1, 'right') - 1
        return j >= 0 and p <= ix[c][1][j]
    F['in_coronary_peak'] = [in_peak(c, p) for c, p in zip(F.chrom, F.pos)]
    B = pd.read_csv(config('common_snvs.csv.gz')); near = np.zeros(len(B), bool)
    for g in F.groupby('region').agg(c=('chrom', 'first'), a=('pos', 'min'), b=('pos', 'max')).itertuples():
        near |= ((B.chrom == g.c) & (B.pos > g.a - 5e5) & (B.pos < g.b + 5e5)).to_numpy()
    B = B[~near].reset_index(drop=True)
    B = B.iloc[np.sort(rng.choice(len(B), 90000, replace=False))].reset_index(drop=True)

    def annotate(d):
        s = [genome.seq(c, p - 101, p + 100) for c, p in zip(d.chrom, d.pos)]
        d['gc'] = [(x.count('G') + x.count('C')) / 201 for x in s]
        ts = np.array([a + b in ('AG', 'GA', 'CT', 'TC') for a, b in zip(d.ref, d.alt)])
        cpg = np.array([any(x[99] + y == 'CG' or y + x[101] == 'CG' for y in (r, a)) for x, r, a in zip(s, d.ref, d.alt)])
        d['type'] = np.where(ts, np.where(cpg, 'CpG transition', 'transition'), 'transversion')
    annotate(F); annotate(B)
    q = np.quantile(F.gc, np.linspace(0, 1, 6)[1:-1])
    for d in (F, B): d['stratum'] = d.type + '_' + np.digitize(d.maf, [.05, .1, .2, .3, .4]).astype(str) + '_' + np.digitize(d.gc, q).astype(str)
    pool = {k: v.index.to_numpy() for k, v in B.groupby('stratum')}
    X = B.loc[np.concatenate([rng.choice(pool[k], per_variant, replace=len(pool[k]) < per_variant) for k in F.stratum])]
    cols = ['chrom', 'pos', 'ref', 'alt', 'maf', 'gc', 'type']
    v, r, a = score(pd.concat([F[cols], X[cols]], ignore_index=True), ex)
    n = len(F); assert len(v) == n * (1 + per_variant)
    hit = ((r >= THR[IDS]) != (a >= THR[IDS])).to_numpy()
    pd.DataFrame([dict(set=k, variants=len(d), median_maf=d.maf.median(), mean_gc=d.gc.mean(), **{f'percent_{t}'.replace(' ', '_'): (d.type == t).mean() * 100 for t in ('CpG transition', 'transition', 'transversion')})
                  for k, d in (('CAD', F), ('matched common', X))]).to_csv(result('gwas_matched_balance.csv'), index=False)
    CHECK.update({'independent CAD regions (500 kb)': int(F.region.max()), 'CAD variants inside the coronary peak set': int(F.in_coronary_peak.sum()),
                  'common variants available for matching': len(B), 'smallest matching stratum': min(len(pool[k]) for k in F.stratum.unique())})

    def test(h, use):
        f, b = h[:n][use].astype(float), h[n:].reshape(n, per_variant)[use].mean(1)
        u, j = np.unique(F.region.to_numpy()[use], return_inverse=True)
        A = np.column_stack([np.bincount(j, f), np.bincount(j, b), np.bincount(j)]).astype(float)
        def log_or(s): return np.log((s[..., 0] + .5) * (s[..., 2] - s[..., 1] + .5) / ((s[..., 2] - s[..., 0] + .5) * (s[..., 1] + .5)))
        bs = log_or(np.random.default_rng(5).multinomial(len(A), np.ones(len(A)) / len(A), boot) @ A)
        null = np.concatenate([(np.random.default_rng(100 + i).random((2000, len(b))) < b).sum(1) for i in range(draws // 2000)])
        p = min(1, 2 * min(1 + (null >= f.sum()).sum(), 1 + (null <= f.sum()).sum()) / (draws + 1))
        return dict(cad_total=int(use.sum()), regions=len(u), cad_variants=int(f.sum()), cad_rate=f.mean(), background_rate=b.mean(),
                    odds_ratio=np.exp(log_or(A.sum(0))), ci_low=np.exp(np.quantile(bs, .025)), ci_high=np.exp(np.quantile(bs, .975)), p=p)
    rows = []
    for lab, use in (('all', np.ones(n, bool)), ('in coronary peaks', F.in_coronary_peak.to_numpy())):
        for g in GROUPS + ['all_NR']:
            k = ((motifs['class'] == 'NR') if g == 'all_NR' else (motifs.group == g)).to_numpy()
            rows.append(dict(subset=lab, group=g, motifs=int(k.sum()), **test(hit[:, k].any(1), use)))
    # Short matrices whose threshold is their highest possible score match far more peaks than intended (usually about 5000).
    few = (pd.read_csv(result('motif_thresholds.csv')).query('set == "main"').set_index('motif_id').matched_peaks[IDS] < 15000).to_numpy()
    for g in GROUPS + ['all_NR']:
        k = ((motifs['class'] == 'NR') if g == 'all_NR' else (motifs.group == g)).to_numpy() & few
        rows.append(dict(subset='all, without 3 short motifs', group=g, motifs=int(k.sum()), **test(hit[:, k].any(1), np.ones(n, bool))))
    c = pd.DataFrame(rows); c.to_csv(result('gwas_matched_classes.csv'), index=False, float_format='%.6g'); print(c.round(3).to_string())
    m = pd.DataFrame([dict(motif_id=x.motif_id, motif_name=x.motif_name, group=x.group, **test(hit[:, k], np.ones(n, bool))) for k, x in enumerate(motifs.itertuples())])
    m['q'] = bh(m.p)                                              # test family: all 64 motifs
    m.sort_values(['p', 'motif_id']).to_csv(result('gwas_matched_motifs.csv'), index=False, float_format='%.6g'); print(m.sort_values('p').head(4).round(4).to_string())


if __name__ == '__main__':
    with ProcessPoolExecutor(THREADS) as ex:
        caqtl(ex); gwas(ex); matched(ex)
    pd.Series(CHECK).rename_axis('quantity').rename('value').to_csv(result('variant_input_checks.csv'))
    print(CHECK)
