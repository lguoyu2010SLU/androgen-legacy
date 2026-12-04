import pandas as pd, numpy as np, matplotlib as mpl, matplotlib.pyplot as plt
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':6.5,'axes.linewidth':0.6,'pdf.fonttype':42})
exec(open('fig5DE_signal_tracks.py').read())  # shared track-drawing helpers
R='results/13_cutrun/'
fig=plt.figure(figsize=(7.0,5.2))
def corr(rect,f,title,L,ylab=True):
    M=pd.read_csv(R+f,sep='\t',comment='#',index_col=0); M.index=[i.strip("'").replace('.bigWig','') for i in M.index]; M.columns=[c.strip("'").replace('.bigWig','') for c in M.columns]
    o=['AR_R1','AR_R2','H3K4me3_R1','H3K4me3_R2','H3K27me3_R1','H3K27me3_R2']; M=M.loc[o,o]
    ax=fig.add_axes(rect); im=ax.imshow(M.values,cmap='RdBu_r',vmin=-1,vmax=1)
    for i in range(6):
        for j in range(6): ax.text(j,i,f'{M.values[i,j]:.2f}',ha='center',va='center',fontsize=5,color='white' if abs(M.values[i,j])>0.6 else 'black')
    ax.set_xticks(range(6)); ax.set_xticklabels(o,rotation=45,ha='right',fontsize=5.5); ax.set_yticks(range(6)); ax.set_yticklabels(o if ylab else [],fontsize=5.5)
    ax.set_title(title,fontsize=6.5,fontweight='bold'); fig.text(rect[0]-0.08,rect[1]+rect[3]+0.02,L,fontsize=11,fontweight='bold')
    return im
corr([0.12,0.56,0.22,0.38],'SuppFig5_crossmark_spearman.tab','Spearman (10-kb bins)','G')
im=corr([0.38,0.56,0.22,0.38],'SuppFig5_crossmark_pearson.tab','Pearson (10-kb bins)','',False)
cb=fig.colorbar(im,cax=fig.add_axes([0.62,0.62,0.012,0.28])); cb.ax.tick_params(labelsize=5)
fig.text(0.01,0.42,'H',fontsize=11,fontweight='bold')
for k,gn in enumerate(['IRF4','KLF4','NR4A2','LAMP3']): draw(fig,[0.10+k*0.225,0.02,0.18,0.36],gn,show_ylab=(k==0))
fig.savefig('SF5GH.pdf'); fig.savefig('SF5GH.png',dpi=200)
