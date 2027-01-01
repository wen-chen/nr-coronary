#!/usr/bin/env python3
"""Step 6 (Figure 3): motif accessibility along the smooth muscle to fibromyocyte trajectory.

Output: results/coronary_nuclei.csv.gz, results/coronary_nuclei_motif_z.npz   per-nucleus data
        results/coronary_motif_trajectory.csv      Spearman rho, sextile means, tests by sex (sample level)
        results/coronary_within_sample.csv         rho recomputed inside each sample
        results/coronary_alternative_matrices.csv  rho for 77 alternative matrices of 18 factors
        work/coronary_rho_binary.csv               rho from binarized counts
"""
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from lib import (alternative_motifs, bh, deviations, main_motifs, marker_peaks, pseudotime, read_peaks, result,
                 save_nuclei, spearman, work)

M = sp.load_npz(work('coronary_matrix.npz'))
L = np.load(work('coronary_lsi.npy'))
nuclei = pd.read_csv(work('coronary_annotation.csv'))
gc = np.load(work('peak_gc.npy'))
hits = sp.load_npz(result('motif_hits.npz'))
markers = marker_peaks(read_peaks(result('coronary_peaks.bed.gz')))
motifs, _ = main_motifs()
mes = (nuclei.cell_type == 'Mesenchymal').to_numpy()

pt, six, score = pseudotime(M, L, markers, mes)
Z = deviations(M, hits, gc)
nuclei.loc[mes, 'pseudotime'] = pt
nuclei.loc[mes, 'sextile'] = six + 1
nuclei['sextile'] = nuclei.sextile.astype('Int64')
nuclei['smc_marker_cp10k'], nuclei['fibromyocyte_marker_cp10k'] = score['SMC'], score['Fibromyocyte']
save_nuclei('coronary_nuclei', nuclei.drop(columns='library'), Z, motifs.motif_id)
print(f'{mes.sum():,} mesenchymal nuclei', flush=True)

# ---- pooled correlation, sextile means, sex at the sample level
Zm, sample, sex = Z[:, mes], nuclei['sample'].to_numpy()[mes], nuclei.sex.to_numpy()[mes]
t = motifs.copy()
t['matched_peaks'] = np.asarray(hits.sum(0)).ravel()
t['rho'], t['p'] = spearman(pt, Zm)
t['q'] = bh(t.p)
keep = sample != 'GSM5342800'                                     # largest single library
t['rho_without_GSM5342800'] = spearman(pt[keep], Zm[:, keep])[0]
for b in range(6): t[f'z_sextile{b + 1}'] = Zm[:, six == b].mean(1)
groups = {s: np.where(sample == s)[0] for s in np.unique(sample)}
big = {s: i for s, i in groups.items() if i.size >= 50}
mean = np.column_stack([Zm[:, i].mean(1) for i in big.values()])
female = np.array([sex[i[0]] == 'female' for i in big.values()])
t['mean_z_female'], t['mean_z_male'] = mean[:, female].mean(1), mean[:, ~female].mean(1)
t['p_sex'] = [stats.mannwhitneyu(m[female], m[~female]).pvalue for m in mean]
t['q_sex'] = bh(t.p_sex)
for c in ['EC', 'Macrophage', 'Mesenchymal', 'Tcell']: t[f'z_{c}'] = Z[:, (nuclei.cell_type == c).to_numpy()].mean(1)
t.sort_values('rho', key=abs, ascending=False).to_csv(result('coronary_motif_trajectory.csv'), index=False, float_format='%.6g')
print(f'samples by sex: {female.sum()} female, {(~female).sum()} male')

# ---- within-sample correlations: the sample is the unit of analysis
w = np.column_stack([spearman(pt[i], Zm[:, i])[0] for i in groups.values() if i.size >= 100])
r = motifs[['motif_id', 'motif_name', 'class']].assign(
    rho_pooled=t.rho, rho_within_sample_median=np.median(w, 1),
    n_same_sign=(np.sign(w) == np.sign(t.rho.to_numpy())[:, None]).sum(1), n_samples=w.shape[1],
    p_wilcoxon=[stats.wilcoxon(x).pvalue for x in w])
r['q'] = bh(r.p_wilcoxon)
r.sort_values('rho_pooled', key=abs, ascending=False).to_csv(result('coronary_within_sample.csv'), index=False, float_format='%.6g')

# ---- alternative matrices
alt, _ = alternative_motifs()
H = sp.load_npz(work('motif_hits_alternative.npz'))
alt['matched_peaks'] = np.asarray(H.sum(0)).ravel()
alt['rho'], alt['p'] = spearman(pt, deviations(M, H, gc)[:, mes])
alt.to_csv(result('coronary_alternative_matrices.csv'), index=False, float_format='%.6g')
spread = alt.groupby('factor').rho.agg(lambda x: x.max() - x.min())
print(f'within-factor spread of rho: median {spread.median():.4f}, range {spread.min():.4f} to {spread.max():.4f}', flush=True)

# ---- binarized counts (LSI already binarizes, so the embedding is unchanged)
B = M.copy(); B.data[:] = 1
ptb = pseudotime(B, L, markers, mes)[0]
motifs[['motif_id']].assign(rho=spearman(ptb, deviations(B, hits, gc)[:, mes])[0]).to_csv(work('coronary_rho_binary.csv'), index=False)
print(t.set_index('motif_name').loc[['MEF2C', 'SRF', 'TBX2', 'ESR2', 'THRA', 'PPARG', 'Pgr', 'NR3C1', 'NR3C2', 'Ar'], ['rho', 'p_sex']].round(3))
