import pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':6.5,'pdf.fonttype':42,'axes.linewidth':0.5})
d=pd.read_csv('derived/gene_classes_EuT_reference.csv',low_memory=False)
U=['26S01_1','26S02_1','26S05_1'];T=['26S01_3','26S02_3','26S05_3']
nm={'Classical_Mono':'monocytes','CD4_naive_T':'naive CD4⁺ T','CD4_memory_T':'memory CD4⁺ T'}
F=[('ADAMDEC1','Classical_Mono'),('MT1G','Classical_Mono'),('LDLR','CD4_naive_T'),('MMP9','Classical_Mono'),('IL21R','Classical_Mono')]
G=[('IL6','Classical_Mono'),('CXCL8','Classical_Mono'),('ACE','Classical_Mono'),('CCL13','Classical_Mono'),('SOCS1','CD4_naive_T'),('CISH','CD4_naive_T')]
fig=plt.figure(figsize=(7.2,3.6))
def panel(row,genes,lab):
    for j,(g,ct) in enumerate(genes):
        x=d[(d.gene==g)&(d.celltype==ct)].iloc[0]
        ax=fig.add_axes([0.06+j*0.157,0.57-row*0.5,0.11,0.3])
        for u,t in zip(U,T): ax.plot([0,1],[x[u],x[t]],'-o',c='#3b6fb6',ms=2.5,lw=0.7)
        ax.plot([0,1],[x.S99_A,x.S99_C],'-D',c='#c0392b',ms=3,lw=0.8)
        ax.axhline(x.S99_C,ls='--',c='#c0392b',lw=0.6)
        ax.set_xticks([0,1]); ax.set_xticklabels(['−T','+T']); ax.set_xlim(-0.3,1.3)
        ax.set_title(f'$\\it{{{g}}}$ ({nm[ct]})\n{x.new_class}',fontsize=6)
        if j==0: ax.set_ylabel('log2 CPM')
        [ax.spines[s].set_visible(False) for s in ['top','right']]
    fig.text(0.005,0.93-row*0.5,lab,fontsize=10,fontweight='bold')
panel(0,F,'F'); panel(1,G,'G')
from matplotlib.lines import Line2D
fig.legend([Line2D([],[],c='#3b6fb6',marker='o',ms=3),Line2D([],[],c='#c0392b',marker='D',ms=3),Line2D([],[],c='#c0392b',ls='--')],['Hypogonadal donors','Eugonadal donor','Testosterone-treated\neugonadal level'],loc='upper left',bbox_to_anchor=(0.835,0.86),frameon=False,fontsize=5.5,handlelength=1.5)
fig.savefig('derived/SuppFig4FG.pdf'); fig.savefig('derived/SuppFig4FG.png',dpi=200)
