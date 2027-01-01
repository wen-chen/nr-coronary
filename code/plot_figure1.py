#!/usr/bin/env python3
"""Figure 1: nuclear-receptor cistromes in public databases. Needs only results/ and config/."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
from lib import config, result
from figstyle import BLUE, GREY, GRID, ORANGE, TXT, TXT2, finish, style

style(**{'ytick.major.width': 0, 'xtick.major.size': 2.5, 'ytick.major.size': 0, 'axes.edgecolor': '#9c9c9c', 'text.color': TXT,
         'axes.labelcolor': TXT, 'xtick.color': TXT2, 'ytick.color': TXT2})
tissue = list(pd.read_csv(result('census_by_tissue.csv')).itertuples(index=False, name=None))
order = ['ESR1', 'AR', 'NR3C1', 'PGR', 'VDR', 'PPARG', 'NR2F2', 'ESR2', 'THRA', 'THRB', 'NR3C2']
label = {'NR3C1': 'NR3C1 (GR)', 'NR3C2': 'NR3C2 (MR)', 'PPARG': 'PPARG*'}
a = pd.read_csv(result('census_by_receptor.csv')).set_index('receptor')
r = pd.read_csv(result('census_remap.csv')).query('taxid == 9606').set_index('receptor')
rec = [(label.get(g, g), int(a.experiments[g]), int(a.vascular[g])) for g in order]
remap_h = [(label.get(g, g), int(r.datasets[g]), int(r.vascular[g])) for g in order]
inv = [tuple(map(str, x[:7])) + (bool(x[7]),) for x in pd.read_csv(config('vascular_datasets.csv')).itertuples(index=False, name=None)]

fig=plt.figure(figsize=(7.28,8.45))
axA=fig.add_axes([0.215,0.672,0.730,0.272])
axB=fig.add_axes([0.215,0.410,0.270,0.182])
axC=fig.add_axes([0.675,0.410,0.270,0.182])
axD=fig.add_axes([0.055,0.098,0.915,0.232]); axD.axis('off')
axD.set_xlim(0,1); axD.set_ylim(0,1)
def plab(s,x,y): fig.text(x,y,s,fontsize=10,fontweight='bold',va='bottom',ha='left',color=TXT)

# ---- a ----
ax=axA
names=[t[0] for t in tissue][::-1]; vals=[t[1] for t in tissue][::-1]
ci=names.index('Cardiovascular')
ax.barh(np.arange(len(names)),vals,color=[ORANGE if i==ci else BLUE for i in range(len(names))],height=0.66,zorder=3)
ax.set_yticks(np.arange(len(names))); ax.set_yticklabels(names,fontsize=6.4)
t=ax.get_yticklabels()[ci]; t.set_color(ORANGE); t.set_fontweight('bold')
ax.set_xscale('log'); ax.set_xlim(1,60000); ax.set_ylim(-0.8,len(names)-0.2)
ax.xaxis.set_minor_locator(NullLocator()); ax.set_xticks([1,10,100,1000])
ax.set_xlabel('Nuclear-receptor ChIP experiments (log scale)',fontsize=6.8,labelpad=2)
for yi,v in zip(np.arange(len(names)),vals):
    ax.text(v*1.16,yi,f'{v:,}',va='center',fontsize=6.2,
            color=ORANGE if yi==ci else TXT2,fontweight='bold' if yi==ci else 'normal')
ax.xaxis.grid(True,color=GRID,lw=0.5,zorder=0); ax.set_axisbelow(True)
for s in ['top','right','left']: ax.spines[s].set_visible(False)
ax.text(0,1.075,f'ChIP-Atlas (human, hg38): {sum(vals):,} nuclear-receptor ChIP experiments, by tissue class',
        transform=ax.transAxes,fontsize=7.7,va='bottom',color=TXT)
ax.text(2600,ci+3.4,f'{vals[ci]/sum(vals)*100:.2f}% of all nuclear-\nreceptor experiments',fontsize=6.3,color=ORANGE,
        ha='left',va='center',linespacing=1.4)
ax.text(2600,ci+1.9,f'all {vals[ci]} are HUVEC \u2014 a fetal\numbilical vein, not an artery',fontsize=6.0,
        color=TXT2,ha='left',va='top',linespacing=1.4)
plab('a',0.035,0.958)

# ---- b / c ----
def recplot(ax,data,title):
    nm=[d[0] for d in data][::-1]; tot=[d[1] for d in data][::-1]; vas=[d[2] for d in data][::-1]
    y=np.arange(len(nm))
    ax.barh(y,[v if v else np.nan for v in tot],color=BLUE,height=0.60,zorder=3)
    ax.set_yticks(y); ax.set_yticklabels(nm,fontsize=6.2)
    ax.set_xscale('log'); ax.set_xlim(0.6,30000); ax.set_ylim(-0.8,len(nm)-0.2)
    ax.xaxis.set_minor_locator(NullLocator()); ax.set_xticks([1,10,100,1000])
    for yi,tt,v in zip(y,tot,vas):
        ax.text(max(tt,0.62)*1.3,yi,f'{tt:,}',va='center',fontsize=6.0,color=TXT2)
        ax.text(11000,yi,f'{v}',va='center',ha='center',fontsize=6.4,
                color=ORANGE if v>0 else GREY,fontweight='bold' if v>0 else 'normal')
    ax.text(11000,len(nm)-0.30,'in a\nvessel',fontsize=5.9,color=ORANGE,ha='center',va='bottom',
            linespacing=1.3)
    ax.xaxis.grid(True,color=GRID,lw=0.5,zorder=0); ax.set_axisbelow(True)
    ax.text(0,1.11,title,transform=ax.transAxes,fontsize=7.1,va='bottom',color=TXT)
    for s in ['top','right','left']: ax.spines[s].set_visible(False)
    ax.set_xlabel('experiments (log scale)' if 'Atlas' in title else 'datasets (log scale)',fontsize=6.4,labelpad=2)
recplot(axB,rec,'ChIP-Atlas (human)')
recplot(axC,remap_h,'ReMap 2022 (human)')
plab('b',0.035,0.606); plab('c',0.520,0.606)
fig.text(0.675,0.362,'*Both databases label GSE50144 \u201cPPARG\u201d; GEO and\n PMID 24721177 identify PPAR\u03b2/\u03b4 (PPARD).',
         fontsize=5.7,color=TXT2,linespacing=1.5,va='top')

# ---- d ----
ax=axD
ax.text(0.0,0.960,'Vascular nuclear-receptor cistromes indexed in ChIP-Atlas or ReMap 2022, human and mouse',
        fontsize=7.7,va='center',color=TXT)
hdr=['GEO series','Receptor','Cell / tissue','Species','Year','Samples','PMID']
xs=[0.015,0.160,0.310,0.500,0.620,0.720,0.850]
for x,h in zip(xs,hdr): ax.text(x,0.820,h,fontsize=6.3,color=TXT2,va='center',fontweight='bold')
ax.plot([0.0,0.97],[0.762,0.762],color='#9c9c9c',lw=0.7)
for i,row in enumerate(inv):
    yy=0.690-i*0.088
    c=ORANGE if row[7] else TXT
    for x,val in zip(xs,row[:7]):
        ax.text(x,yy,val,fontsize=6.3,color=c,va='center',
                fontweight='bold' if (row[7] and x==xs[1]) else 'normal')
ax.plot([0.0,0.97],[0.215,0.215],color=GRID,lw=0.7)
ax.text(0.015,0.145,'Orange = a steroid hormone receptor. Three of the six (ESR1, PGR, NR3C1) have an indexed vascular dataset; ESR2, AR, and NR3C2 have none.',
        fontsize=6.2,color=TXT,va='center')
ax.text(0.015,0.058,'No human artery, no isolated vascular smooth muscle cells, and no atherosclerotic plaque are represented.\nNR3C2 (mineralocorticoid receptor) has zero datasets in ReMap, for any human or mouse tissue.',
        fontsize=6.2,color=TXT,va='center',linespacing=1.6)
plab('d',0.035,0.337)

finish(fig, 'Figure1', crop=0.085)
