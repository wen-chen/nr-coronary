#!/usr/bin/env python3
"""Figure 2: hormone receptors and steroid-metabolizing enzymes in human coronary artery. Needs only results/."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from lib import result
from figstyle import BLUE, GREY, GRID, ORANGE, PINK, TXT, TXT2, finish, style

style()
CM=LinearSegmentedColormap.from_list('bo',[BLUE,'#dcdcdc',ORANGE])
D=pd.read_csv(result('rna_detection.csv')); DD=pd.read_csv(result('rna_donor_level.csv')); don=pd.read_csv(result('rna_donors.csv'))
CTS=['SMC','modSMC','Fibroblast1','Fibroblast2','Endothelium','Lymphatic','Myeloid','TNKCell','Adipocyte']
ORD=['Nuclear receptor','Steroid synthesis','Steroid inactivation / activation','Peptide hormone receptor']
P=D[D.gene_class.isin(ORD)].rename(columns={'n_nuclei':'n'})
genes=[]
for c in ORD:
    genes+=P[P.gene_class==c].drop_duplicates('gene').sort_values('overall_cpm',ascending=False).gene.tolist()
gi={g:i for i,g in enumerate(genes[::-1])}

fig=plt.figure(figsize=(7.28,9.6))
def lab(x,y,s): fig.text(x,y,s,fontsize=9.5,fontweight='bold',color=TXT,va='top')

# ---- a: size = detection rate, color = percentile vs matched genes
axa=fig.add_axes([0.255,0.480,0.325,0.460])
for j,ct in enumerate(CTS):
    s=P[P.celltype==ct].set_index('gene')
    for g in genes:
        if g not in s.index: continue
        dr=s.loc[g,'detection_rate']*100; pc=s.loc[g,'percentile_vs_matched']
        axa.scatter(j,gi[g],s=6+np.sqrt(max(dr,0))*16,
                    c=[CM(Normalize(0,100)(pc if np.isfinite(pc) else 50))],
                    linewidths=0.25,edgecolors='white',zorder=3)
axa.set_xticks(range(len(CTS))); axa.set_xticklabels([c.replace('TNKCell','T/NK cell').replace('blast1','blast 1').replace('blast2','blast 2') for c in CTS],rotation=50,ha='right',fontsize=6.1)
axa.set_yticks(range(len(genes))); axa.set_yticklabels(genes[::-1],fontsize=5.9)
axa.set_xlim(-0.7,len(CTS)-0.3); axa.set_ylim(-0.8,len(genes)-0.2)
axa.grid(color=GRID,lw=0.4,zorder=0); axa.set_axisbelow(True)
axa.spines[['top','right']].set_visible(False); axa.tick_params(length=2)
axa.set_title('Hormone machinery across coronary artery cell types\n(GSE328800; 44 donors, 126,804 nuclei)',
              fontsize=6.9,color=TXT2,pad=4,loc='left')
# ---- gene-class separators and labels
cum=0; bounds=[]
for c in ORD:
    n=len(P[P.gene_class==c].drop_duplicates('gene')); cum+=n; bounds.append(cum)
for b in bounds[:-1]:
    axa.axhline(len(genes)-b-0.5,color=TXT2,lw=0.55,ls=':')
prev=0
SHORT={'Nuclear receptor':'nuclear receptor\n(and GPER1)','Steroid synthesis':'steroid synthesis\nand activation',
       'Steroid inactivation / activation':'other steroid\nmetabolism','Peptide hormone receptor':'peptide\nreceptor'}
for c,b in zip(ORD,bounds):
    yc=(len(genes)-(prev+b)/2-0.5)/len(genes)
    y0=(len(genes)-b)/len(genes); y1=(len(genes)-prev)/len(genes)
    axa.plot([-0.30,-0.30],[y0+0.006,y1-0.006],transform=axa.transAxes,color=TXT2,lw=0.7,
             clip_on=False,solid_capstyle='butt')
    axa.text(-0.335,yc,SHORT[c],transform=axa.transAxes,
             fontsize=5.9,color=TXT2,ha='right',va='center',linespacing=1.3)
    prev=b

# ---- legend
axl=fig.add_axes([0.272,0.402,0.150,0.026])
axl.set_xlim(0,1); axl.set_ylim(0,1); axl.axis('off')
for i,v in enumerate([1,5,20,50]):
    axl.scatter(0.10+i*0.26,0.45,s=6+np.sqrt(v)*16,c=[GREY],linewidths=0.25,edgecolors='white',transform=axl.transAxes,clip_on=False)
    axl.text(0.10+i*0.26,-0.18,f'{v}%',fontsize=5.6,ha='center',color=TXT2,va='top',transform=axl.transAxes)
axl.text(0.5,-1.30,'% of nuclei with \u2265 1 count',fontsize=5.8,color=TXT2,va='top',ha='center',transform=axl.transAxes)
sm=plt.cm.ScalarMappable(cmap=CM,norm=Normalize(0,100))
cax=fig.add_axes([0.468,0.406,0.112,0.010])
cb=plt.colorbar(sm,cax=cax,orientation='horizontal'); cb.set_ticks([0,50,100])
cb.ax.tick_params(labelsize=5.6,length=1.5); cb.outline.set_linewidth(0.4)
fig.text(0.524,0.3790,'percentile vs matched controls',fontsize=5.8,color=TXT2,ha='center')

# ---- b: detection rate against overall abundance
axb=fig.add_axes([0.685,0.785,0.285,0.155])
s=D[D.celltype=='SMC']
axb.scatter(s.overall_cpm.clip(lower=.02),s.detection_rate*100+1e-3,s=7,c=GREY,linewidths=0,alpha=.55,zorder=2)
hi={'THRB':ORANGE,'NR3C1':ORANGE,'PGR':ORANGE,'AR':ORANGE,
    'CYP19A1':BLUE,'CYP11A1':BLUE,'CYP17A1':BLUE,'STAR':BLUE,'HSD3B1':BLUE,'FSHR':TXT,'LHCGR':TXT}
for g,c in hi.items():
    q=s[s.gene==g]
    if not len(q): continue
    axb.scatter(max(q.overall_cpm.values[0],.02),q.detection_rate.values[0]*100+1e-3,s=16,c=c,
                linewidths=0.3,edgecolors='white',zorder=4)
    OFF={'FSHR':(3.5,3.0),'LHCGR':(-21,-1.5),'STAR':(-14,-5.5),'CYP19A1':(5,-1.5),
         'CYP11A1':(4,-4.5),'CYP17A1':(4,-4.5),'HSD3B1':(4,-1),'THRB':(5,2),
         'NR3C1':(3.5,-3.5),'PGR':(-15,3.5),'AR':(3.5,-4)}
    dx,dy=OFF.get(g,(3.5,-1))
    axb.annotate(g,(max(q.overall_cpm.values[0],.02),q.detection_rate.values[0]*100+1e-3),
                 textcoords='offset points',xytext=(dx,dy),fontsize=5.3,color=c)
axb.set_xscale('log'); axb.set_yscale('log')
axb.set_xlabel('global abundance (CPM)',fontsize=6.5)
axb.set_ylabel('detected in SMC (%)',fontsize=6.5)
axb.grid(color=GRID,lw=0.45,zorder=0)
axb.set_title('Receptors are detected; de novo synthesis\ngenes are at the detection floor',
              fontsize=6.9,color=TXT2,pad=3,loc='left')
axb.spines[['top','right']].set_visible(False); axb.tick_params(labelsize=6.0,length=2)

# ---- c: paired change within donors
axc=fig.add_axes([0.685,0.572,0.285,0.145])
show=['MYH11','CNN1','COL1A1','DCN','PGR','NR3C2','THRA','NR3C1','THRB','ESR1']
pr=pd.read_csv(result('rna_smc_vs_modulated_smc.csv')).set_index('gene')
rows=[(g,pr.median_change_pp[g],pr.q[g],g in ('MYH11','CNN1','COL1A1','DCN')) for g in show][::-1]
y=np.arange(len(rows))
axc.barh(y,[r[1] for r in rows],color=[GREY if r[3] else ORANGE for r in rows],
         height=0.66,linewidth=0)
axc.set_xlim(-16.5,7); axc.axvline(0,color=TXT,lw=0.6)
axc.set_yticks(y); axc.set_yticklabels([r[0] for r in rows],fontsize=6.0)
for yy,r in zip(y,rows):
    if r[2]<0.05:
        axc.text(r[1]+(0.45 if r[1]>0 else -0.45),yy,'*',fontsize=8,color=TXT,
                 va='center',ha='left' if r[1]>0 else 'right')
axc.set_xlabel('median change, SMC \u2192 modSMC (percentage points)',fontsize=6.4)
axc.set_title('Paired within donor (n = 35)',fontsize=6.9,color=TXT2,pad=3,loc='left')
axc.spines[['top','right']].set_visible(False); axc.tick_params(labelsize=6.0,length=2)
axc.text(0.02,0.06,'orange = nuclear receptors\ngray = cell-state controls\n* $q$ < 0.05',transform=axc.transAxes,
         fontsize=5.5,color=TXT2,va='bottom')

# ---- d: by sex, donor level
axd=fig.add_axes([0.685,0.370,0.285,0.135])
S=DD[DD.celltype=='SMC'].merge(don,on='sample')
gl=['PGR','AR','ESR1','ESR2','NR3C1','THRB']
for i,g in enumerate(gl):
    for k,(sx,col,off) in enumerate([('F',PINK,-0.17),('M',BLUE,0.17)]):
        v=S[(S.gene==g)&(S.sex==sx)].detection_rate.values*100
        axd.scatter(np.random.default_rng(i*2+k).normal(i+off,0.045,len(v)),v,s=5,c=col,
                    linewidths=0,alpha=.65,zorder=3)
        axd.plot([i+off-0.11,i+off+0.11],[np.median(v)]*2,color=col,lw=1.3,zorder=4)
axd.set_xticks(range(len(gl))); axd.set_xticklabels(gl,fontsize=6.0)
axd.set_ylabel('detected in SMC (%)',fontsize=6.4); axd.set_yscale('symlog',linthresh=1)
axd.set_ylim(bottom=0)
axd.grid(color=GRID,lw=0.45,axis='y',zorder=0)
axd.set_title('Donor-level detection by sex',fontsize=6.9,color=TXT2,pad=3,loc='left')
axd.spines[['top','right']].set_visible(False); axd.tick_params(labelsize=6.0,length=2)
axd.text(0.99,0.17,'female (n=11)',color=PINK,fontsize=5.8,transform=axd.transAxes,ha='right',va='bottom')
axd.text(0.99,0.05,'male (n=32)',color=BLUE,fontsize=5.8,transform=axd.transAxes,ha='right',va='bottom')
axd.text(0.02,0.97,f'all $P$ \u2265 {pd.read_csv(result("rna_sex.csv")).p.min():.3f}',color=TXT,fontsize=6.0,transform=axd.transAxes,va='top')

for x,y,s in [(0.012,0.962,'a'),(0.618,0.962,'b'),(0.618,0.742,'c'),(0.618,0.538,'d')]:
    lab(x,y,s)

finish(fig, 'Figure2', crop=0.34)
