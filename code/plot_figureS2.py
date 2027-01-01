#!/usr/bin/env python3
"""Figure S2: the same motifs in normal aorta and tibial artery. Needs only results/."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
from lib import STRONG_RHO, load_nuclei, result
from figstyle import AQUA, BLUE, GRID, LIGHT_AXES, ORANGE, TXT, TXT2, YELLOW, finish, style

style(**LIGHT_AXES)
N={v:load_nuclei(v+'_nuclei') for v in ('coronary','aorta','tibial')}
C=pd.read_csv(result('normal_artery_comparison.csv')).sort_values('motif_id')
mids=C.motif_id.tolist(); nm=dict(zip(C.motif_id,C.motif_name)); G=C.group.to_numpy()
rT,rA,rB=(C['rho_'+v].to_numpy() for v in ('coronary','aorta','tibial'))
strong=np.abs(rT)>STRONG_RHO

fig=plt.figure(figsize=(7.28,6.15))
def L(x,y,s): fig.text(x,y,s,fontsize=9.3,fontweight='bold',color=TXT,va='top',ha='left')
# ---- a: trajectory amplitude in three vessel beds
axa=fig.add_axes([0.085,0.612,0.218,0.300])
DS=[('Coronary\ncohort, n=43',N['coronary']),('Aorta\nnormal, n=4',N['aorta']),('Tibial\nnormal, n=2',N['tibial'])]
dec=[];ris=[];nn=[]
for lb,(d,_,_) in DS:
    q=d[d.cell_type=='Mesenchymal'].groupby('sextile')[['smc_marker_cp10k','fibromyocyte_marker_cp10k']].mean()
    dec.append(100*(1-q.iloc[5,0]/q.iloc[0,0])); ris.append(100*(q.iloc[5,1]/q.iloc[0,1]-1)); nn.append(int((d.cell_type=='Mesenchymal').sum()))
x=np.arange(3); w=0.36
axa.bar(x-w/2,dec,width=w,color=BLUE,lw=0,label='SMC markers fall')
axa.bar(x+w/2,ris,width=w,color=YELLOW,lw=0,label='Fibromyocyte markers rise')
for xi,(a_,b_) in enumerate(zip(dec,ris)):
    axa.text(xi-w/2,a_+1.6,f'{a_:.0f}%',ha='center',fontsize=5.3,color=BLUE,fontweight='bold')
    axa.text(xi+w/2,b_+1.6,f'{b_:.0f}%',ha='center',fontsize=5.3,color=YELLOW,fontweight='bold')
axa.set_xticks(x); axa.set_xticklabels([f'{d[0]}\n{v:,} nuclei' for d,v in zip(DS,nn)],fontsize=4.9)
axa.tick_params(axis='x',length=0)
axa.set_ylim(0,142); axa.set_ylabel('Change across trajectory (%)',fontsize=6.6)
axa.grid(axis='y',color=GRID,lw=0.6); axa.set_axisbelow(True)
for s_ in ['top','right']: axa.spines[s_].set_visible(False)
axa.legend(loc='upper center',frameon=False,fontsize=5.6,handlelength=1.0,handletextpad=0.35,borderpad=0.1,ncol=1,bbox_to_anchor=(0.5,1.0))
axa.set_title('Markers that define the axis,\nin three vessel beds',fontsize=6.5,color=TXT2,pad=3)
L(0.012,0.968,'a')
# ---- b, c: correlations against the coronary cohort
for k,(ax_pos,rN,ttl,lbl) in enumerate([([0.405,0.612,0.218,0.300],rA,'Normal aorta (4 donors)','b'),
                                        ([0.730,0.612,0.218,0.300],rB,'Normal tibial (2 donors)','c')]):
    ax=fig.add_axes(ax_pos)
    lim=0.58
    ax.plot([-lim,lim],[-lim,lim],color='#e2e2e2',lw=0.8,ls=(0,(3,3)),zorder=0)
    ax.axhline(0,color='#eeeeee',lw=0.6); ax.axvline(0,color='#eeeeee',lw=0.6)
    for g,c,s_ in [('control',BLUE,14),('other_NR',ORANGE,15),('ketosteroid',AQUA,20)]:
        m_=G==g
        ax.scatter(rT[m_],rN[m_],s=s_,c=c,lw=0,alpha=0.85,zorder=3)
    for w_ in ['MEF2C','SRF','NR3C1','Ar','ESR2','PPARG']:
        ii=[i for i,m in enumerate(mids) if nm[m]==w_]
        if not ii: continue
        _o={'MEF2C':(6,-1),'SRF':(4,2),'NR3C1':(14,-12) if k==0 else (14,-24),'Ar':(6,-22) if k==0 else (-12,12),'ESR2':(-22,-14),'PPARG':(-34,9)}[w_]
        ax.annotate(w_,(rT[ii[0]],rN[ii[0]]),fontsize=5.3,color=TXT,xytext=_o,textcoords='offset points',arrowprops=dict(arrowstyle='-',lw=0.35,color=TXT2,shrinkA=0,shrinkB=1))
    ax.set_xlim(-lim,lim); ax.set_ylim(-lim,lim)
    ax.set_xlabel('Coronary cohort: '+chr(961),fontsize=6.5); ax.set_ylabel(ttl.split(' (')[0]+': '+chr(961),fontsize=6.5)
    ax.grid(color=GRID,lw=0.6); ax.set_axisbelow(True)
    for s2 in ['top','right']: ax.spines[s2].set_visible(False)
    r_=stats.pearsonr(rT,rN)[0]
    ax.text(0.04,0.96,f'r = {r_:.2f}',transform=ax.transAxes,fontsize=6.4,va='top',fontweight='bold',color=TXT)
    ax.set_title(ttl,fontsize=6.5,color=TXT2,pad=3)
    L(ax_pos[0]-0.073,0.968,lbl)
# ---- d: effect retention by motif group
axd=fig.add_axes([0.085,0.118,0.400,0.325])
groups=[('control',BLUE),('other_NR',ORANGE),('ketosteroid',AQUA)]
rngj=np.random.default_rng(7); MED={}
for gi,(g,c) in enumerate(groups):
    for di,(rN,off) in enumerate([(rA,-0.185),(rB,0.185)]):
        m_=(G==g)&strong
        if m_.sum()==0: continue
        v=np.abs(rN[m_])/np.abs(rT[m_])
        xx=gi+off+rngj.uniform(-0.055,0.055,len(v))
        axd.scatter(xx,np.clip(v,0,2.25),s=14,c=c,lw=0,alpha=0.55 if di==0 else 0.95,
                    marker='o' if di==0 else '^')
        md=np.median(v); MED.setdefault(g,[]).append(md)
        axd.plot([gi+off-0.105,gi+off+0.105],[md,md],color=c,lw=2.0,solid_capstyle='butt')
axd.axhline(1.0,color='#cccccc',lw=0.7,ls=(0,(3,3)))
axd.text(3.1,1.03,'no attenuation',fontsize=5.4,color=TXT2,va='bottom',ha='right')
axd.set_xticks(range(3)); axd.set_xticklabels([f'Control TF\nmotifs (n={int(((G=="control")&strong).sum())})\n{MED["control"][0]:.2f} / {MED["control"][1]:.2f}',
                     f'Falling NR\nmotifs (n={int(((G=="other_NR")&strong).sum())})\n{MED["other_NR"][0]:.2f} / {MED["other_NR"][1]:.2f}',
                     f'3-ketosteroid\nmotifs (n={int(((G=="ketosteroid")&strong).sum())})\n{MED["ketosteroid"][0]:.2f} / {MED["ketosteroid"][1]:.2f}'],fontsize=5.2)
for ti_,g in zip(axd.get_xticklabels(),groups): ti_.set_color(g[1]); ti_.set_fontweight('bold')
axd.tick_params(axis='x',length=0)
axd.set_xlim(-0.68,3.12); axd.set_ylim(-0.05,2.42)
axd.set_ylabel('Effect retained vs coronary cohort\n|'+chr(961)+'$_{normal}$| / |'+chr(961)+'$_{coronary}$|',fontsize=6.5)
axd.grid(axis='y',color=GRID,lw=0.6); axd.set_axisbelow(True)
for s_ in ['top','right']: axd.spines[s_].set_visible(False)
axd.scatter([],[],s=16,c='#999999',marker='o',label='Aorta'); axd.scatter([],[],s=16,c='#999999',marker='^',label='Tibial')
axd.legend(loc='upper left',frameon=False,fontsize=5.9,handletextpad=0.25,borderpad=0.1,ncol=1)
axd.set_title('Effect size retained in normal arteries, by motif group',fontsize=6.5,color=TXT2,pad=3)
L(0.012,0.500,'d')
# ---- e: 3-ketosteroid motifs by donor
axe=fig.add_axes([0.592,0.140,0.330,0.303])
keyk=['MA0113.4','MA0727.2','MA0007.4','MA2323.1']
rows=[]
for lb,(d,Z,ids),mk in [('Aorta',N['aorta'],'o'),('Tibial',N['tibial'],'^')]:
    for (s,dn),q in d[d.cell_type=='Mesenchymal'].groupby(['sample','donor']):
        rows.append((lb,f'{s}\ndonor {dn}',np.mean([stats.spearmanr(q.pseudotime,Z[ids.index(m),q.index])[0] for m in keyk]),mk))
tref=np.mean([rT[mids.index(m)] for m in keyk])
rows.sort(key=lambda r:(r[0]!='Aorta',-r[2]))
xs=np.arange(len(rows))
for i,(lb,s,v,mk) in enumerate(rows):
    axe.scatter(i,v,s=34,c=AQUA,marker=mk,lw=0,zorder=3)
axe.axhline(tref,color=TXT2,lw=1.4,ls=(0,(4,2)))
axe.text(-0.45,tref-0.008,f'coronary cohort (pooled, n=43): {tref:+.3f}',fontsize=5.4,color=TXT2,va='top',ha='left',fontweight='bold')
axe.axhline(0,color='#dddddd',lw=0.6)
axe.set_xticks(xs); axe.set_xticklabels([r[1] for r in rows],fontsize=5.3)
for ti_,r in zip(axe.get_xticklabels(),rows): ti_.set_color(TXT)
axe.tick_params(axis='x',length=0)
axe.set_xlim(-0.65,len(rows)-0.35)
axe.set_ylabel('Mean '+chr(961)+', 3-ketosteroid motifs\n(per donor sample)',fontsize=6.5)
axe.grid(axis='y',color=GRID,lw=0.6); axe.set_axisbelow(True)
for s_ in ['top','right']: axe.spines[s_].set_visible(False)
axe.scatter([],[],s=20,c='#999999',marker='o',label='Aorta'); axe.scatter([],[],s=20,c='#999999',marker='^',label='Tibial artery'); axe.legend(loc='upper left',frameon=False,fontsize=5.9)
axe.set_title('3-ketosteroid motifs by donor',fontsize=6.5,color=TXT2,pad=3)
L(0.520,0.500,'e')

finish(fig, 'FigureS2', crop=0.045)
