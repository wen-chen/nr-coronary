#!/usr/bin/env python3
"""Figure 4: caQTL and CAD GWAS variants at nuclear-receptor motifs. Needs only results/."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from lib import result
from figstyle import AQUA, BLUE, GREY, GRID, ORANGE, TXT, TXT2, finish, style

style()
COL={'control':BLUE,'ketosteroid':AQUA,'other_NR':ORANGE}
W=pd.read_csv(result('caqtl_location.csv')).iloc[0]; H=pd.read_csv(result('caqtl_distance_histogram.csv'))
permotif=[(r.motif_name,r.group,r.variants,r.concordant,r.percent) for r in pd.read_csv(result('caqtl_motif_concordance.csv')).itertuples()]
CLS={r.group:(r.concordant,r.variants,r.percent,r.ci_low,r.ci_high,r.p) for r in pd.read_csv(result('caqtl_class_concordance.csv')).itertuples()}
E=pd.read_csv(result('gwas_matched_classes.csv')).query('subset == "all"').set_index('group'); R=pd.read_csv(result('gwas_class_enrichment.csv')).set_index('group')
FOR=[(f'{t} ({E.motifs[g]}{u})',*E.loc[g,['odds_ratio','ci_low','ci_high']],int(E.cad_variants[g]),E.p[g],R.loc[g,['odds_ratio','ci_low','ci_high']].tolist())
     for g,t,u in [('control','control TFs',' motifs'),('other_NR','other NRs',''),('ketosteroid','3-ketosteroid','')]]
permot_g=[(r.motif_name,r.group,r.odds_ratio,r.ci_low,r.ci_high,r.cad_variants,r.p,r.q) for r in pd.read_csv(result('gwas_matched_motifs.csv')).itertuples()]

fig=plt.figure(figsize=(7.28,8.9))
def lab(x,y,s): fig.text(x,y,s,fontsize=9.5,fontweight='bold',color=TXT,va='top')

# ---- a: distance from lead variants to their peak
axa=fig.add_axes([0.085,0.775,0.345,0.165])
axa.hist(H.bin_start_kb,bins=np.append(H.bin_start_kb,H.bin_end_kb.iloc[-1]),weights=H.variants,color=GREY,linewidth=0)
axa.axvline(0,color=ORANGE,lw=1.2)
axa.set_xlabel('distance from lead SNP to its own peak (kb)',fontsize=6.5)
axa.set_ylabel('caQTLs outside their peak',fontsize=6.5)
axa.set_title('Distance from lead SNPs to\nthe peak they are associated with',fontsize=6.9,color=TXT2,pad=3,loc='left')
axa.text(0.97,0.93,f'inside its peak: {W.percent_inside:.1f}%\n(n = {int(W.inside_peak):,} of {int(W.lead_variants):,})\nanalyses use only these (orange line)',
         transform=axa.transAxes,ha='right',va='top',fontsize=6.0,color=TXT)
axa.spines[['top','right']].set_visible(False); axa.tick_params(labelsize=6.1,length=2)

# ---- b: direction concordance by motif
axb=fig.add_axes([0.555,0.775,0.415,0.165])
sel=[r for r in permotif if r[2]>=7][:14]
y=np.arange(len(sel))[::-1]
axb.barh(y,[r[4] for r in sel],color=[COL[r[1]] for r in sel],height=0.68,linewidth=0)
axb.axvline(50,color=TXT2,lw=0.7,ls='--')
axb.set_yticks(y); axb.set_yticklabels([f'{r[0]}' for r in sel],fontsize=5.9)
for yy,r in zip(y,sel):
    axb.text(r[4]+1.5,yy,f'{r[3]}/{r[2]}',va='center',fontsize=5.5,color=TXT2)
axb.set_xlim(0,118); axb.set_xticks([0,25,50,75,100])
axb.set_xlabel('variants whose weaker-motif allele is less accessible (%)',fontsize=6.4)
axb.set_title('Direction concordance per motif',
              fontsize=6.9,color=TXT2,pad=3,loc='left')
axb.spines[['top','right']].set_visible(False); axb.tick_params(labelsize=6.1,length=2)
axb.text(50.8,-0.42,'chance',fontsize=5.5,color=TXT2)

# ---- c: direction concordance by class
axc=fig.add_axes([0.135,0.545,0.295,0.155])
names=['control TFs','3-ketosteroid','other NRs']
ks=['control','ketosteroid','other_NR']; y=np.arange(3)[::-1]
for yy,k in zip(y,ks):
    cc,tot,pc,lo,hi,p=CLS[k]
    col=COL[k]
    axc.plot([lo,hi],[yy,yy],color=col,lw=1.6,solid_capstyle='butt')
    axc.scatter(pc,yy,s=26,c=col,zorder=4,linewidths=0.4,edgecolors='white')
    axc.text(102,yy,f'{cc}/{tot}'+('  $P$<10$^{-10}$' if p<1e-10 else f'  $P$={p:.2f}'),
             va='center',fontsize=5.9,color=TXT)
axc.axvline(50,color=TXT2,lw=0.7,ls='--')
axc.set_yticks(y); axc.set_yticklabels(names,fontsize=6.2)
axc.set_ylim(-0.45,2.45); axc.set_xlim(0,145); axc.set_xticks([0,25,50,75,100])
axc.set_xlabel('direction concordance (%), 95% CI',fontsize=6.4)
axc.set_title('One observation per variant per class',fontsize=6.9,color=TXT2,pad=3,loc='left')
axc.spines[['top','right']].set_visible(False); axc.tick_params(labelsize=6.1,length=2)

# ---- d: enrichment among CAD variants, against matched common variants and (gray) random substitutions
axd=fig.add_axes([0.555,0.545,0.415,0.155])
y=np.arange(len(FOR))[::-1]
for yy,(lbl,orr,lo,hi,n,p,md) in zip(y,FOR):
    col=BLUE if 'control' in lbl else (AQUA if '3-keto' in lbl else ORANGE)
    axd.plot([lo,hi],[yy+.1]*2,color=col,lw=1.6,solid_capstyle='butt')
    axd.scatter(orr,yy+.1,s=26,c=col,zorder=4,linewidths=0.4,edgecolors='white')
    axd.plot(md[1:],[yy-.17]*2,color=GREY,lw=1.1,solid_capstyle='butt'); axd.scatter(md[0],yy-.17,s=11,c=GREY,zorder=4,lw=0)
    axd.text(7.2,yy,f'n={n}',va='center',fontsize=5.9,color=TXT)
axd.axvline(1,color=TXT,lw=0.7)
axd.set_xscale('log'); axd.set_xlim(0.2,13); axd.set_ylim(-0.45,2.45); axd.minorticks_off()
axd.set_xticks([0.25,0.5,1,2,4,8]); axd.set_xticklabels(['0.25','0.5','1','2','4','8'])
axd.set_yticks(y); axd.set_yticklabels([r[0].replace(' (','\n(') for r in FOR],fontsize=6.1)
axd.set_xlabel('odds ratio for disrupting a motif (95% CI)',fontsize=6.4)
axd.set_title('CAD variants vs matched common variants',fontsize=6.9,color=TXT2,pad=3,loc='left')
axd.spines[['top','right']].set_visible(False); axd.tick_params(labelsize=6.1,length=2)
fig.text(0.555,0.498,'gray: random substitutions in the same peaks as background',fontsize=5.7,color=TXT2)

# ---- e: enrichment by motif
axe=fig.add_axes([0.085,0.330,0.885,0.120])
pm=sorted(permot_g,key=lambda r:r[6])[:12]
minq=min(r[7] for r in permot_g)
x=np.arange(len(pm))
for i,(nm,g,orr,lo,hi,n,p,qq) in enumerate(pm):
    col=COL[g]
    axe.plot([i,i],[lo,hi],color=col,lw=1.4,solid_capstyle='butt')
    axe.scatter(i,orr,s=22,c=col,zorder=4,linewidths=0.4,edgecolors='white')
    axe.text(i,0.025,f'{n}',ha='center',fontsize=5.3,color=TXT2)
axe.axhline(1,color=TXT,lw=0.7)
axe.set_yscale('log'); axe.set_yticks([0.25,0.5,1,2,4,8]); axe.set_yticklabels(['0.25','0.5','1','2','4','8'])
axe.set_xticks(x); axe.set_xticklabels([r[0] for r in pm],fontsize=6.0,rotation=35,ha='right')
axe.set_xlim(-0.6,len(pm)-0.4); axe.set_ylim(0.018,50); axe.minorticks_off()
axe.set_ylabel('odds ratio',fontsize=6.4)
axe.set_title('Twelve lowest per-motif $P$ values (numbers: CAD variants disrupting the motif)',
              fontsize=6.9,color=TXT2,pad=3,loc='left')
axe.text(0.995,0.13,f'smallest $q$ over the 64-motif family = {minq:.2f}\nEGR1 nominal $P$ = %.4f'%[r[6] for r in permot_g if r[0]=='EGR1'][0],
         transform=axe.transAxes,ha='right',va='bottom',fontsize=5.8,color=TXT)
axe.grid(color=GRID,lw=0.45,axis='y',zorder=0); axe.set_axisbelow(True)
axe.spines[['top','right']].set_visible(False); axe.tick_params(labelsize=6.1,length=2)

for x_,y_,s_ in [(0.012,0.962,'a'),(0.482,0.962,'b'),(0.012,0.732,'c'),(0.482,0.732,'d'),(0.012,0.500,'e')]:
    lab(x_,y_,s_)

finish(fig, 'Figure4', crop=0.262)
