#!/usr/bin/env python3
"""Figure S1: reliability of the state axes, and additional checks. Needs only results/."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from lib import result
from figstyle import AQUA, BLUE, GREY, GRID, LIGHT_AXES, ORANGE, TXT, TXT2, finish, style

style(**LIGHT_AXES)
fig = plt.figure(figsize=(7.28, 6.0)); RHO = chr(961)
def lab(x, y, s): fig.text(x, y, s, fontsize=9.3, fontweight='bold', color=TXT, va='top', ha='left')
def clean(a, t):
    for s in ('top', 'right'): a.spines[s].set_visible(False)
    a.set_title(t, fontsize=6.9, color=TXT2, pad=4); a.set_axisbelow(True)


# ---- a: two axes built from random halves of the same genes
a = fig.add_axes([0.085, 0.600, 0.375, 0.320]); S = pd.read_csv(result('axis_reliability_splits.csv'))
bins = np.arange(-.4, .66, .04)
for n, c, t, x, y in (('marker', GREY, 'Marker genes\n(16 per direction)', -.37, 33.5), ('RNA', BLUE, 'RNA-derived genes\n(100 per direction)', .36, 33.5)):
    v = S[S.axis == n].rho_between_halves
    a.hist(v, bins, color=c, alpha=.65, lw=0); a.axvline(v.median(), color=TXT2 if n == 'marker' else c, lw=1.2, ls=(0, (3, 2)))
    a.text(x, y, f'{t}\nmedian {v.median():.2f}', fontsize=6, color=TXT2 if n == 'marker' else c, va='center')
a.set_xlim(-.4, .72); a.set_ylim(0, 37); a.set_xlabel(f'Spearman {RHO} between the 2 half-gene axes'); a.set_ylabel('Random splits (of 200)'); a.grid(axis='y', color=GRID, lw=.6)
clean(a, 'Reliability of the state axes'); lab(0.012, 0.975, 'a')

# ---- b: fibromyocyte minus smooth muscle clusters within samples
b = fig.add_axes([0.590, 0.600, 0.385, 0.320]); C = pd.read_csv(result('cluster_comparison.csv')).set_index('motif_id'); o = C['class'] == 'other'
b.scatter(C.median_difference[o], C.t[o].abs(), s=4, c=GREY, lw=0, alpha=.7, label='Other motifs (808)')
b.scatter(C.median_difference[~o], C.t[~o].abs(), s=8, c=ORANGE, lw=0, label='Nuclear receptors (71)')
qx, qy = C.median_difference[o].abs().quantile(.95), C.t[o].abs().quantile(.95)
for x in (-qx, qx): b.plot([x, x], [0, 18], color=TXT2, lw=.8, ls=(0, (3, 2)))
b.axhline(qy, color=TXT2, lw=.8, ls=(0, (3, 2))); b.text(1.38, qy + .25, '95th percentile', fontsize=5.6, color=TXT2, ha='right', va='bottom')
for m, dx, dy in (('MA0497.2', -.22, -2.2), ('MA0083.3', -.42, 2.6), ('MA1969.2', -.62, -1.8), ('MA0258.2', -.60, -1.6), ('MA1575.2', -.68, 3.1), ('MA1552.2', .62, 2.6)):
    x, y = C.median_difference[m], abs(C.t[m])
    b.annotate(C.motif_name[m] + (' (MA1575)' if m == 'MA1575.2' else ''), (x, y), (x + dx, y + dy), fontsize=5.8, color=BLUE if o[m] else ORANGE, ha='center', va='center', arrowprops=dict(arrowstyle='-', lw=.5, color=TXT2, shrinkA=0, shrinkB=1))
b.set_xlim(-1.4, 1.4); b.set_ylim(0, 21.5); b.set_yticks(range(0, 19, 3)); b.set_xlabel('Median difference in motif deviation'); b.set_ylabel('|t| across 40 samples')
b.legend(fontsize=5.6, frameon=False, loc='upper right', handletextpad=.1, borderpad=0)
clean(b, 'Fibromyocyte minus SMC clusters, within samples'); lab(0.520, 0.975, 'b')

# ---- c: percentile among motifs with a similar number of matched peaks
c = fig.add_axes([0.085, 0.115, 0.375, 0.320]); A = pd.read_csv(result('all_motif_trajectory.csv')); A = A[A['class'] == 'NR']; rng = np.random.default_rng(0)
for k, s in enumerate(('all_marker', 'smc_marker', 'smc_rna')):
    v = A[f'peak_matched_percentile_{s}']; c.scatter(k + rng.uniform(-.2, .2, len(v)), v, s=8, c=ORANGE, lw=0, alpha=.7)
    c.plot([k - .27, k + .27], [v.median()] * 2, color=TXT, lw=1.5, solid_capstyle='butt')
c.axhline(95, color=TXT2, lw=.8, ls=(0, (3, 2))); c.text(2.48, 96.5, '95th percentile', fontsize=5.6, color=TXT2, ha='right', va='bottom')
c.set_xlim(-.5, 2.5); c.set_ylim(0, 106); c.set_yticks([0, 25, 50, 75, 100]); c.set_xticks(range(3)); c.grid(axis='y', color=GRID, lw=.6)
c.set_xticklabels(['All mesenchymal\nnuclei, marker axis', 'SMC and\nfibromyocyte nuclei,\nmarker axis', 'SMC and\nfibromyocyte nuclei,\nRNA axis'], fontsize=5.9); c.set_ylabel(f'Percentile of |{RHO}|')
clean(c, '71 nuclear-receptor motifs among 100 peak-matched motifs'); lab(0.012, 0.490, 'c')

# ---- d: CAD variant test without the motifs that match too many peaks
d = fig.add_axes([0.690, 0.115, 0.285, 0.320]); G = pd.read_csv(result('gwas_matched_classes.csv')).set_index(['subset', 'group'])
for i, (g, col, t) in enumerate((('control', BLUE, 'control TFs'), ('other_NR', ORANGE, 'other NRs'), ('ketosteroid', AQUA, '3-ketosteroid'), ('all_NR', ORANGE, 'all NRs'))):
    for s, off, mfc in (('all', -.14, col), ('all, without 3 short motifs', .14, 'white')):
        r = G.loc[(s, g)]; d.plot([r.ci_low, r.ci_high], [i + off] * 2, color=col, lw=1.3); d.plot(r.odds_ratio, i + off, 'o', ms=4.2, mfc=mfc, mec=col, mew=1)
d.plot([1, 1], [-.6, 3.5], color=TXT, lw=.8); d.set_xscale('log', base=2); d.set_xticks([.25, .5, 1, 2, 4]); d.set_xticklabels(['0.25', '0.5', '1', '2', '4']); d.set_xlim(.2, 4.6)
d.set_yticks(range(4)); d.set_yticklabels(['control TFs', 'other NRs', '3-ketosteroid', 'all NRs'], fontsize=6.2); d.set_ylim(4.6, -.6); d.set_xlabel('Odds ratio (95% CI)')
d.plot(.24, 3.95, 'o', ms=4, color=TXT2); d.text(.28, 3.95, 'all 64 motifs', fontsize=5.6, color=TXT2, va='center'); d.plot(.24, 4.32, 'o', ms=4, mfc='white', mec=TXT2); d.text(.28, 4.32, 'without 3 short motifs', fontsize=5.6, color=TXT2, va='center')
clean(d, 'CAD variants vs matched variants'); lab(0.520, 0.490, 'd')
finish(fig, 'FigureS1', crop=0.0)
