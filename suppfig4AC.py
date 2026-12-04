import pandas as pd, numpy as np, matplotlib as mpl, matplotlib.pyplot as plt
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':6.5,'axes.linewidth':0.6,'pdf.fonttype':42})
C=pd.read_csv('results/08_eugonadal/composition_log2ratio_by_donor.csv')
C['celltype']=C.celltype.replace({'Classical monocytes':'Monocytes','Monocytes IEG-high':'Monocytes, IEG-high'})
fig,ax=plt.subplots(figsize=(5.6,2.0)); x=np.arange(len(C))
for k,(d,c,m) in enumerate([('S01','#8C8C8C','o'),('S02','#8C8C8C','^'),('S05','#8C8C8C','s'),('S99','#C8372D','D')]):
    ax.scatter(x+(k-1.5)*0.12,C[d],s=12 if d!='S99' else 16,marker=m,color=c,label=d+(' (eugonadal)' if d=='S99' else ' (hypogonadal)'),zorder=3,edgecolor='none')
ax.axhline(0,color='black',lw=0.6); ax.set_xticks(x); ax.set_xticklabels(C.celltype,rotation=50,ha='right',fontsize=5.8)
ax.set_ylabel('log2 ratio of proportion\n(testosterone / untreated)'); ax.spines[['top','right']].set_visible(False)
ax.legend(frameon=False,fontsize=5.5,ncol=4,loc='upper left',handletextpad=0.2)
fig.tight_layout(); fig.savefig('SF4A_composition.pdf')
K=pd.read_csv('results/08_eugonadal/concordance_by_donor.csv')
nice={'CD4_naive_T':'Naive CD4⁺ T','CD4_memory_T':'Memory CD4⁺ T','Treg':'Treg','MAIT':'MAIT','CD8_TEM':'CD8⁺ TEM','NK':'NK CD56dim','NK_CD56bright':'NK CD56bright','B_cells':'B cells','Classical_Mono':'Monocytes','Basophils':'Basophils'}
fig,ax=plt.subplots(figsize=(2.6,2.4)); y=np.arange(len(K))[::-1]
for yi,(_,r) in zip(y,K.iterrows()):
    ax.plot([r.hypo_LOO_min,r.hypo_LOO_max],[yi,yi],color='#8C8C8C',lw=3,solid_capstyle='round')
    ax.scatter(r.S99_vs_hypo_pairs,yi,marker='D',color='#C8372D',s=14,zorder=3)
ax.axvline(0,color='black',lw=0.6); ax.set_yticks(y); ax.set_yticklabels([nice[c] for c in K.celltype],fontsize=6)
ax.set_xlabel('Spearman ρ of genome-wide log2FC'); ax.spines[['top','right']].set_visible(False)
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([],[],color='#8C8C8C',lw=3,label='Hypogonadal (range)'),Line2D([],[],marker='D',ls='',color='#C8372D',label='Eugonadal')],frameon=False,fontsize=5.5,loc='lower right')
fig.tight_layout(); fig.savefig('SF4C_concordance.pdf')
