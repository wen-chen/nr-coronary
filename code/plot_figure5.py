#!/usr/bin/env python3
"""Figure 5: nuclear receptors in the published enrichment output of both source studies.

Needs work/ files written by 09_published_enrichment.py, because the publishers' tables are not redistributed.
"""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from lib import result, work
from figstyle import AQUA, BLUE, GREY, GRID, ORANGE, TXT, TXT2, finish, style

style()
K=pd.read_csv(work('turner_motif_enrichment.csv')); T=pd.read_csv(work('amrute_target_sets.csv'))
Q=pd.read_csv(result('published_enrichment_summary.csv')).set_index('quantity').value

fig=plt.figure(figsize=(7.28,9.5))
def lab(x,y,s): fig.text(x,y,s,fontsize=9.5,fontweight='bold',color=TXT,va='top')

# ---- a: Turner et al, pericytes
axa=fig.add_axes([0.115,0.775,0.330,0.170])
p=K.sort_values('Pericyte',ascending=False).head(11).iloc[::-1]
y=np.arange(len(p))
axa.barh(y,p.Pericyte,color=[ORANGE if v else GREY for v in p.isNR],height=0.72,linewidth=0)
axa.set_yticks(y); axa.set_yticklabels(p.name,fontsize=6.2)
for i,v in enumerate(p.isNR):
    if v: axa.get_yticklabels()[i].set_color(ORANGE); axa.get_yticklabels()[i].set_fontweight('bold')
for i,(v,r) in enumerate(zip(p.Pericyte,p.rank_Pericyte)):
    axa.text(v+5,i,'%d'%r,va='center',fontsize=5.4,color=TXT2)
axa.set_xlim(0,375); axa.set_xlabel('$-\\log_{10}P$, HOMER enrichment in pericyte peaks',fontsize=6.4)
axa.set_title('Turner et al. 2022, their Supplementary Data 3:\ntop 11 motifs in pericyte marker peaks',
              fontsize=6.9,color=TXT2,pad=4,loc='left')
axa.spines[['top','right']].set_visible(False); axa.tick_params(labelsize=6.1,length=2)
axa.text(0.985,0.06,'9 of 30 nuclear-receptor motifs reach\nthe pericyte top 20; 1 in endothelium,\n1 in SMC, 0 in the other six cell types',
         transform=axa.transAxes,ha='right',va='bottom',fontsize=5.6,color=TXT)

# ---- b: Turner et al, smooth muscle cells
axb=fig.add_axes([0.600,0.775,0.370,0.170])
s=K.sort_values('SMC',ascending=False).reset_index(drop=True)
NAMED={'MEF2B','MEF2D','MEF2C','TEAD','MEF2A','TEAD2','TEAD4','CARG'}
top12=s.head(12)
keto=s[s.Motif.str.contains(r'GRE\.NR|ARE\.NR|AR\.halfsite|PR\.NR|PGR\.NR',regex=True)].head(6)
keto=keto.copy(); seen={}
nm=[]
for v in keto.name:
    seen[v]=seen.get(v,0)+1
    nm.append(v if seen[v]==1 and list(keto.name).count(v)==1 else '%s-%d'%(v,seen[v]))
keto['name']=nm
rows=list(top12.itertuples())+list(keto.itertuples())
ys=list(range(len(top12)))+[len(top12)+1+i for i in range(len(keto))]
ys=[max(ys)-v for v in ys]
for r,yy in zip(rows,ys):
    c=(AQUA if yy<6 else ORANGE) if r.isNR else (BLUE if r.name in NAMED else GREY)
    axb.barh(yy,max(r.SMC,0.5),color=c,height=0.70,linewidth=0)
    axb.text(max(r.SMC,0.5)*1.12,yy,'%d'%r.rank_SMC,va='center',fontsize=5.4,color=TXT2)
axb.set_yticks(ys); axb.set_yticklabels([r.name.replace('AR.HALFSITE','AR half-site').replace('CARG','CArG') for r in rows],fontsize=6.0)
for t,r,yy in zip(axb.get_yticklabels(),rows,ys):
    if r.isNR: t.set_color(AQUA if yy<6 else ORANGE); t.set_fontweight('bold')
    elif r.name in NAMED: t.set_color(BLUE)
axb.set_xscale('log'); axb.set_xlim(8,2600)
axb.set_xlabel('$-\\log_{10}P$ in SMC marker peaks (332 motifs)',fontsize=6.4)
axb.set_title('Same analysis, SMC marker peaks: top 12 motifs\nand the 3-ketosteroid motifs',fontsize=6.9,color=TXT2,pad=4,loc='left')
axb.spines[['top','right']].set_visible(False); axb.tick_params(labelsize=6.1,length=2)
axb.text(0.985,0.345,'named in the main text',transform=axb.transAxes,fontsize=5.7,color=BLUE,ha='right',va='bottom')
axb.text(0.985,0.285,'3-ketosteroid motifs,\nranks 25\u201338',
         transform=axb.transAxes,fontsize=5.7,color=AQUA,ha='right',va='top')

# ---- c: Amrute et al, top 20 target sets
axc=fig.add_axes([0.115,0.415,0.330,0.265])
top=T.head(20).iloc[::-1]
y=np.arange(len(top))
axc.barh(y,top.nlq,color=[ORANGE if nr else (BLUE if r==1 else GREY) for nr,r in zip(top.isNR,top['rank'])],
         height=0.72,linewidth=0)
axc.set_yticks(y); axc.set_yticklabels(top.TF,fontsize=6.2)
for i,nr in enumerate(top.isNR):
    if nr: axc.get_yticklabels()[i].set_color(ORANGE); axc.get_yticklabels()[i].set_fontweight('bold')
axc.axvline(-np.log10(0.05),color=TXT2,lw=0.6,ls='--')
axc.set_ylim(-0.8,len(top)+0.7); axc.text(-np.log10(0.05),len(top)+0.6,' adjusted $P$ = 0.05',fontsize=5.7,color=TXT2,va='top')
for tf,rk in [('AR',3),('ESR1',7)]:
    i=int(np.where(top.TF.values==tf)[0][0])
    axc.text(top.nlq.values[i]+0.14,i,'rank %d'%rk,fontsize=5.8,color=ORANGE,va='center')
axc.set_xlim(0,5.4); axc.set_xlabel('$-\\log_{10}$ adjusted $P$',fontsize=6.4)
axc.set_title('Amrute et al. 2026, their Supplementary Table 38:\n100 terms, 325 SMC genes linked to CAD variants',
              fontsize=6.9,color=TXT2,pad=4,loc='left')
axc.spines[['top','right']].set_visible(False); axc.tick_params(labelsize=6.1,length=2)
axc.text(0.42,0.25,'named in the main text',transform=axc.transAxes,fontsize=6.1,color=BLUE,fontweight='bold'); axc.text(0.42,0.30,'nuclear receptor',transform=axc.transAxes,ha='left',fontsize=6.1,
         color=ORANGE,fontweight='bold')

# ---- d: enrichment against set size
axd=fig.add_axes([0.600,0.415,0.370,0.265])
for _t in ('GATA2','ZBTB7A','AR','ESR1'):
    _r=T[T.TF==_t].iloc[0]; axd.annotate(_t,(_r.set_size,_r.nlq),xytext=(4,3),textcoords='offset points',fontsize=5.7,color=ORANGE if _r.isNR else TXT2)
axd.scatter(T.set_size,T.nlq,s=9,c=[ORANGE if v else GREY for v in T.isNR],linewidths=0,alpha=0.85,zorder=3)
axd.set_xscale('log'); axd.grid(color=GRID,lw=0.5,zorder=0); axd.set_axisbelow(True)
axd.set_xlabel('ChIP-X target-set size (genes)',fontsize=6.4)
axd.set_ylabel('$-\\log_{10}$ adj. $P$',fontsize=6.4)
axd.set_title('Target-set size does not explain rank',fontsize=6.9,color=TXT2,pad=3,loc='left')
axd.set_ylim(-0.2,6.2); axd.set_yticks([0,1,2,3,4,5]); axd.text(0.97,0.97,f'Spearman $\\rho$ = {Q["set size vs significance, Spearman rho"]:.3f}, $P$ = {Q["set size vs significance, P"]:.2f}; median set size\n{Q["median set size, nuclear receptors"]:.0f} (nuclear receptor) vs {Q["median set size, others"]:.0f} genes (other)'.replace('-','\u2212'),
         transform=axd.transAxes,ha='right',va='top',fontsize=5.6,color=TXT)
axd.spines[['top','right']].set_visible(False); axd.tick_params(labelsize=6.1,length=2)

for x_,y_,s_ in [(0.012,0.972,'a'),(0.498,0.972,'b'),(0.012,0.705,'c'),(0.498,0.705,'d')]:
    lab(x_,y_,s_)

finish(fig, 'Figure5', crop=0.355)
