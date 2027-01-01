#!/usr/bin/env python3
"""Figure 3: nuclear-receptor motifs along the smooth muscle to fibromyocyte axis, against all JASPAR motifs. Needs only results/."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from scipy import stats
from lib import load_nuclei, result
from figstyle import AQUA, BLUE, GREY, GRID, LIGHT_AXES, ORANGE, PINK, TXT, TXT2, YELLOW, finish, style

style(**LIGHT_AXES)
N,Z,mids=load_nuclei('coronary_nuclei')
T=pd.read_csv(result('coronary_motif_trajectory.csv')).set_index('motif_id')
nm=T.motif_name.to_dict()
labels=N.cell_type.to_numpy(); em=N[['umap1','umap2']].to_numpy()
mes=labels=='Mesenchymal'
A=pd.read_csv(result('all_motif_trajectory.csv')).set_index('motif_id'); BG=A[A['class']=='other']
KEY=['MA0497.2','MA0083.3','MA0832.2','MA0688.2','MA1969.2','MA1576.2','MA0258.2','MA0066.2','MA2323.1','MA0113.4','MA0727.2','MA0007.4']
CF=dict(zip(KEY,[BLUE]*4+[ORANGE]*4+[AQUA]*4))
Zm=Z[:,mes]; sampm=N['sample'][mes].to_numpy(); sexm=N.sex[mes].to_numpy()

fig=plt.figure(figsize=(7.28,9.55))
def lab(x,y,s): fig.text(x,y,s,fontsize=9.3,fontweight='bold',color=TXT,va='top',ha='left')

# ---- a: UMAP
axa=fig.add_axes([0.065,0.700,0.395,0.252])
COL={'Mesenchymal':BLUE,'Macrophage':ORANGE,'Tcell':AQUA,'EC':YELLOW,'Unassigned':'#d9d9d9'}
NAME={'Mesenchymal':'Mesenchymal\n(SMC lineage)','Macrophage':'Macrophage','Tcell':'T cell','EC':'Endothelial','Unassigned':'Unassigned'}
order=['Unassigned','Mesenchymal','Macrophage','Tcell','EC']
rng=np.random.default_rng(0); sub=rng.permutation(len(labels))
for t_ in order:
    k=labels[sub]==t_
    axa.scatter(em[sub][k,0],em[sub][k,1],s=0.45,c=COL[t_],lw=0,alpha=0.55,rasterized=True)
for t_ in ['Mesenchymal','Macrophage','Tcell','EC']:
    k=labels==t_; cx,cy=np.median(em[k,0]),np.median(em[k,1])
    axa.text(cx,cy,NAME[t_],fontsize=6.6,color=TXT,ha='center',va='center',fontweight='bold',
             bbox=dict(boxstyle='round,pad=0.18',fc='white',ec='none',alpha=0.82))
axa.set_xticks([]); axa.set_yticks([]); axa.set_xlabel('UMAP 1'); axa.set_ylabel('UMAP 2')
for s_ in axa.spines.values(): s_.set_color('#dddddd')
axa.set_title('Human coronary artery snATAC: 43 samples, 77,536 nuclei',fontsize=6.9,color=TXT2,pad=3)
lab(0.012,0.968,'a')

# ---- b: accessibility of genes that did not define the axis
axb=fig.add_axes([0.590,0.700,0.370,0.252])
Q=pd.read_csv(result('trajectory_sextiles.csv')); Q=Q[Q.nuclei=='SMC and fibromyocyte']
for g,c,ls,txt,dy in [('contractile markers',BLUE,(0,(2,1.5)),'Contractile markers\n(define axis)',0.012),('RNA genes higher in contractile SMC',BLUE,'-','100 contractile\nRNA genes',-0.045),
                      ('RNA genes higher in modulated SMC',YELLOW,'-','100 modulated\nRNA genes',0.055),('fibromyocyte markers',YELLOW,(0,(2,1.5)),'Fibromyocyte markers\n(define axis)',0.0)]:
    y=Q[Q.genes==g].sort_values('sextile').relative.to_numpy()
    axb.plot(range(1,7),y,color=c,ls=ls,lw=1.8 if ls=='-' else 1.2,marker='o',ms=3.8 if ls=='-' else 2.4,zorder=3)
    axb.text(6.2,y[-1]+dy,txt,fontsize=5.9,color=c,va='center',ha='left',fontweight='bold' if ls=='-' else 'normal')
axb.set_xlim(0.7,8.9); axb.set_xticks(range(1,7)); axb.axhline(1,color='#bbbbbb',lw=0.7,ls=(0,(3,3)))
axb.set_xlabel('Sextile along SMC'+chr(8594)+'fibromyocyte axis'); axb.xaxis.set_label_coords(0.33,-0.115); axb.set_ylabel('Accessibility relative to mean')
axb.grid(axis='y',color=GRID,lw=0.6); axb.set_axisbelow(True)
for s_ in ['top','right']: axb.spines[s_].set_visible(False)
axb.set_title('Independent test of the axis (27,268 nuclei)',fontsize=6.9,color=TXT2,pad=3)
lab(0.520,0.968,'b')

# ---- c: size of the correlation against all other JASPAR motifs, in three settings
for k,(s_,t_) in enumerate([('all_marker','All mesenchymal nuclei,\nmarker-defined axis'),('smc_marker','SMC and fibromyocyte nuclei,\nmarker-defined axis'),('smc_rna','SMC and fibromyocyte nuclei,\nRNA-defined axis')]):
    ax=fig.add_axes([0.085+0.305*k,0.392,0.270,0.222]); b=BG['rho_'+s_].abs(); q50,q95=b.quantile([.5,.95])
    ax.axvspan(0,q50,color='#e6e6e6',lw=0); ax.axvspan(q50,q95,color='#f5f5f5',lw=0); ax.axvline(q95,color=TXT2,lw=0.8,ls=(0,(3,2)))
    for i,m in enumerate(KEY):
        r=A.loc[m,'rho_'+s_]; ax.plot([0,abs(r)],[i,i],color=CF[m],lw=1.5,solid_capstyle='butt'); ax.plot(abs(r),i,'o',ms=4,color=CF[m],mec='white',mew=0.4)
        ax.text(abs(r)+0.013,i,f'{r:+.2f}'.replace('-',chr(8722)),fontsize=5.4,color=TXT2,va='center',zorder=6,path_effects=[pe.withStroke(linewidth=1.8,foreground='white')])
    ax.text(q95+0.008,-1.05,'95th percentile',fontsize=5.5,color=TXT2,va='center'); ax.text(max(q50-0.004,0.074),-1.05,'median',fontsize=5.5,color=TXT2,va='center',ha='right')
    ax.set_ylim(11.6,-1.6); ax.set_xlim(0,0.53); ax.set_yticks(range(12)); ax.set_yticklabels([nm[m] for m in KEY] if k==0 else [],fontsize=6.1)
    if k==0:
        for ti,m in zip(ax.get_yticklabels(),KEY): ti.set_color(CF[m])
    ax.set_title(t_,fontsize=6.7,color=TXT2,pad=3); ax.set_xticks([0,.1,.2,.3,.4,.5])
    if k==1: ax.set_xlabel('|Spearman '+chr(961)+'| between motif deviation and axis position (signed value beside each point)')
    for x_ in ['top','right']: ax.spines[x_].set_visible(False)
for x_,c,t_ in [(0.085,BLUE,'Control TF'),(0.205,ORANGE,'Other nuclear receptor'),(0.415,AQUA,'3-ketosteroid receptor')]: fig.text(x_,0.653,t_,color=c,fontsize=6.7,fontweight='bold',va='center')
lab(0.012,0.660,'c')

# ---- d: every motif on the two axes
axd=fig.add_axes([0.085,0.078,0.255,0.225]); lim=(-0.48,0.38)
axd.plot(lim,lim,color='#cccccc',lw=0.7,ls=(0,(3,3))); axd.axhline(0,color='#dddddd',lw=0.6); axd.axvline(0,color='#dddddd',lw=0.6)
axd.scatter(BG.rho_smc_marker,BG.rho_smc_rna,s=3,c=GREY,lw=0,alpha=0.7,label='Other motifs (808)'); R=A[A['class']=='NR']
axd.scatter(R.rho_smc_marker,R.rho_smc_rna,s=6,c=ORANGE,lw=0,label='Nuclear receptors (71)')
for m,dx,dy in [('MA0497.2',0.012,-0.035),('MA0083.3',-0.015,-0.055),('MA1969.2',-0.10,-0.075)]:
    x_,y_=A.rho_smc_marker[m],A.rho_smc_rna[m]; axd.annotate(nm[m],(x_,y_),(x_+dx,y_+dy),fontsize=5.6,color=TXT,ha='center',va='center',arrowprops=dict(arrowstyle='-',lw=0.4,color=TXT2,shrinkA=0,shrinkB=1))
axd.set_xlim(lim); axd.set_ylim(-0.32,0.38); axd.set_xlabel(chr(961)+', marker-defined axis'); axd.set_ylabel(chr(961)+', RNA-defined axis'); axd.legend(fontsize=5.5,frameon=False,loc='upper left',handletextpad=0.1,borderpad=0)
for s_ in ['top','right']: axd.spines[s_].set_visible(False)
axd.set_title('All 879 motifs on the two axes',fontsize=6.9,color=TXT2,pad=3)
lab(0.012,0.338,'d')

# ---- e: main motifs on 12 RNA-defined axes
axe=fig.add_axes([0.430,0.078,0.245,0.225]); U=pd.read_csv(result('axis_sensitivity.csv')); X_=U[U.axis.str.startswith('RNA')]; M_=U[(U.axis=='marker')&(U.adjusted_for=='none')].iloc[0]
for i,m in enumerate(KEY):
    v=X_[nm[m]]; axe.scatter(v,[i]*len(v),s=7,c=CF[m],lw=0,alpha=0.55); axe.plot(M_[nm[m]],i,marker='D',ms=3.6,mfc='white',mec=CF[m],mew=0.9)
axe.axvline(0,color='#bbbbbb',lw=0.7); axe.set_yticks(range(12)); axe.set_yticklabels([nm[m] for m in KEY],fontsize=6.0); axe.set_ylim(11.6,-0.6); axe.set_xlim(-0.42,0.2)
for ti,m in zip(axe.get_yticklabels(),KEY): ti.set_color(CF[m])
axe.scatter([-0.395],[9.3],s=7,c=TXT2,lw=0); axe.text(-0.37,9.3,'RNA-defined axes (12)',fontsize=5.5,color=TXT2,va='center'); axe.plot(-0.395,10.4,marker='D',ms=3.6,mfc='white',mec=TXT2,mew=0.9); axe.text(-0.37,10.4,'marker-defined axis',fontsize=5.5,color=TXT2,va='center')
axe.set_xlabel('Spearman '+chr(961)); axe.grid(axis='x',color=GRID,lw=0.6); axe.set_axisbelow(True)
for s_ in ['top','right']: axe.spines[s_].set_visible(False)
axe.set_title('Alternative definitions of the axis',fontsize=6.9,color=TXT2,pad=3)
lab(0.362,0.338,'e')

# ---- f: comparison by sex, sample level
axf=fig.add_axes([0.782,0.078,0.188,0.225])
sk=['MA0113.4','MA0727.2','MA0007.4']
res=[]
for m in sk:
    i=mids.index(m); v=Zm[i]
    per={s:v[sampm==s].mean() for s in np.unique(sampm) if (sampm==s).sum()>=50}
    sx={s:sexm[sampm==s][0] for s in per}
    F=np.array([per[s] for s in per if sx[s]=='female']); M=np.array([per[s] for s in per if sx[s]=='male'])
    res.append((nm[m],F,M,stats.mannwhitneyu(F,M).pvalue))
rngj=np.random.default_rng(3)
for k,(name,F,M,ps) in enumerate(res):
    for off,arr,c in [(-0.17,F,PINK),(0.17,M,BLUE)]:
        xx=k+off+rngj.uniform(-0.055,0.055,len(arr))
        axf.scatter(xx,arr,s=5.0,c=c,lw=0,alpha=0.75)
        axf.plot([k+off-0.115,k+off+0.115],[arr.mean()]*2,color=c,lw=1.6,solid_capstyle='butt')
    axf.text(k,2.45,f'$P$={ps:.3f}',fontsize=5.6,ha='center',color=TXT)
axf.axhline(0,color='#bbbbbb',lw=0.7,ls=(0,(3,3)))
axf.set_xticks(range(len(res))); axf.set_xticklabels([r[0] for r in res],fontsize=6.0)
axf.set_ylim(-2.45,2.85); axf.set_ylabel('Per-sample mean motif z',fontsize=6.6)
axf.grid(axis='y',color=GRID,lw=0.6); axf.set_axisbelow(True)
for s_ in ['top','right']: axf.spines[s_].set_visible(False)
axf.text(0.02,0.015,'F (n=17)',color=PINK,fontsize=6.0,fontweight='bold',transform=axf.transAxes)
axf.text(0.56,0.015,'M (n=25)',color=BLUE,fontsize=6.0,fontweight='bold',transform=axf.transAxes)
axf.set_title('All mesenchymal nuclei,\nby sex',fontsize=6.9,color=TXT2,pad=3)
lab(0.700,0.338,'f')

finish(fig, 'Figure3', crop=0.022)
