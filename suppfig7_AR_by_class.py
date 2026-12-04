import pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7,'axes.linewidth':0.6,'pdf.fonttype':42})
order=['Restored','Restored with overshoot','Overshoot','Amplified']
col={'Restored':'#2F6FCF','Restored with overshoot':'#1E9E8A','Overshoot':'#D9822B','Amplified':'#A8323E'}
fig=plt.figure(figsize=(7.2,3.0))
d=pd.read_csv('derived/gene_classes_EuT_reference.csv',low_memory=False)
# C
E1=pd.read_csv('derived/AR_enrichment_by_class_EuT.csv'); C=pd.read_csv('derived/AR_enrichment_CMH_CD4_EuT.csv')
ax=fig.add_axes([0.08,0.2,0.9,0.72])
groups=[]
cd4=['CD4_naive_T','CD4_memory_T','Treg']
bg=d[d.celltype.isin(cd4)]; groups.append(('All',100*(bg.AR=='Shared').mean(),100*(bg.AR=='Conditional').mean(),None))
for k in order:
    s=C[(C.cls==k)&(C.AR=='Shared')].iloc[0]; c=C[(C.cls==k)&(C.AR=='Conditional')].iloc[0]
    groups.append((k,s.pct,c.pct,(int(s.n),s.OR,s.P)))
bm=d[d.celltype=='Classical_Mono']; groups.append(('All',100*(bm.AR=='Shared').mean(),100*(bm.AR=='Conditional').mean(),None))
for k in order:
    s=E1[(E1.celltype=='Classical_Mono')&(E1.cls==k)&(E1.AR=='Shared')].iloc[0]; c=E1[(E1.celltype=='Classical_Mono')&(E1.cls==k)&(E1.AR=='Conditional')].iloc[0]
    groups.append((k,s.pct,c.pct,(int(s.n),s.OR,s.P)))
xs=list(range(5))+[x+6 for x in range(5)]
for x,(k,s,c,st) in zip(xs,groups):
    ax.bar(x-0.18,s,0.36,color='#2F6FCF'); ax.bar(x+0.18,c,0.36,color='#C0392B')
    if st:
        n,o,pv=st; pt=f'P={pv:.2g}' if pv>=0.001 else f'P={pv:.1e}'
        ax.text(x,max(s,c)+1,f'n={n}\nOR {o:.1f}\n{pt}',ha='center',fontsize=5.5,va='bottom')
short={'All':'All expressed\ngenes','Restored':'Restored','Restored with overshoot':'Restored\nwith\novershoot','Overshoot':'Overshoot','Amplified':'Amplified'}
ax.set_xticks(xs); ax.set_xticklabels([short[g[0]] for g in groups],fontsize=6)
ax.text(2,-11,'CD4⁺ T cells (pooled)',ha='center',fontsize=6,fontweight='bold'); ax.text(8,-11,'Monocytes',ha='center',fontsize=6,fontweight='bold')
ax.set_ylabel('% of genes with AR peak'); ax.set_ylim(0,44); [ax.spines[s].set_visible(False) for s in ['top','right']]
ax.legend([plt.Rectangle((0,0),1,1,color='#2F6FCF'),plt.Rectangle((0,0),1,1,color='#C0392B')],['Constitutive (shared) AR peak','Conditional (eugonadal-specific) AR peak'],frameon=False,fontsize=5.5,loc='upper left',handlelength=1)
fig.savefig('derived/SuppFigS7.pdf'); fig.savefig('derived/SuppFigS7.png',dpi=200)
