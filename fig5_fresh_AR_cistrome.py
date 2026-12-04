import pandas as pd, numpy as np, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib_venn import venn2
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':6.5,'axes.linewidth':0.6,'pdf.fonttype':42})
exec(open('fig5DE_signal_tracks.py').read())  # shared track-drawing helpers
R='results/13_cutrun/'
fig=plt.figure(figsize=(7.0,8.0))
def lab(x,y,L): fig.text(x,y,L,fontsize=11,fontweight='bold',va='top')
# A: genomic distribution
C=pd.read_csv(R+'Fig4A_fresh_PBMC_AR_collapsed_categories.csv'); C=C[C.category!='Downstream']
order=['Promoter','Exon/UTR','Intron','Distal intergenic']; C=C.set_index('category').loc[order]; tot=C.Freq.sum()+21
ax=fig.add_axes([0.06,0.70,0.24,0.24]); lab(0.01,0.985,'A')
cols=['#2F6FCF','#7FB3E6','#A6A6A6','#E8C26A']
ax.pie(C.Freq,colors=cols,startangle=90,counterclock=False,wedgeprops=dict(width=0.42,edgecolor='white',linewidth=0.8))
ax.text(0,0,f'{tot:,}\nAR peaks',ha='center',va='center',fontsize=6.5)
ax.legend([f'{k} ({100*v/tot:.1f}%)' for k,v in C.Freq.items()],loc='upper center',bbox_to_anchor=(0.5,-0.0),frameon=False,fontsize=5.6,ncol=1,handlelength=0.8)
ax.set_title('Fresh eugonadal PBMCs',fontsize=7,fontweight='bold')
# B: Hallmark overlap
B=pd.read_csv(R+'Fig4B_Hallmark_AR_overlap.csv').sort_values('pct')
ax=fig.add_axes([0.47,0.60,0.18,0.37]); lab(0.33,0.985,'B')
key={'INFLAMMATORY_RESPONSE','TNFA_SIGNALING_VIA_NFKB','INTERFERON_GAMMA_RESPONSE','INTERFERON_ALPHA_RESPONSE'}
ax.barh(range(len(B)),B.pct,color=['#C62828' if p in key else '#BDBDBD' for p in B.pathway],height=0.75)
ax.set_yticks(range(len(B))); ax.set_yticklabels([p.replace('_',' ').title().replace('Tnfa','TNF-α').replace('Nfkb','NF-κB').replace('Il2','IL-2').replace('Il6','IL-6').replace('Stat','STAT').replace('Jak','JAK').replace('Uv','UV').replace('Dna','DNA').replace('Myc','MYC').replace('E2F','E2F').replace('Kras','KRAS').replace('Mtorc1','mTORC1').replace('Pi3K Akt Mtor','PI3K/AKT/mTOR').replace('Tgf Beta','TGF-β').replace('Wnt Beta Catenin','WNT/β-catenin').replace('P53','p53').replace('Interferon','IFN') for p in B.pathway],fontsize=4.3)
for i,(p,n,t) in enumerate(zip(B.pathway,B.n_with_AR_peak,B.n_genes)):
    if p in key: ax.text(B.pct.iloc[i]+1,i,f'{n}/{t}',va='center',fontsize=4.6,color='#C62828')
ax.set_xlabel('% of genes with an AR peak'); ax.set_xlim(0,100); ax.spines[['top','right']].set_visible(False); ax.tick_params(axis='y',length=0,pad=1)
ax.set_title('Hallmark gene sets',fontsize=7,fontweight='bold')
# C: overlap with histone marks
O=pd.read_csv(R+'Fig4C_AR_histone_overlap.csv').set_index('category').n_AR_peaks
ax=fig.add_axes([0.76,0.70,0.20,0.24]); lab(0.70,0.985,'C')
cats=[('H3K4me3 only','#2E7D32'),('H3K4me3 and H3K27me3','#8D6E63'),('H3K27me3 only','#C62828'),('neither','#D9D9D9')]
bot=0
ys=[]
for c,col in cats:
    v=O[c]; ax.bar(0,v,bottom=bot,color=col,width=0.6,edgecolor='white',lw=0.6); ys.append(bot+v/2); bot+=v
ly=list(ys)
for i in range(1,len(ly)): ly[i]=max(ly[i],ly[i-1]+3600)
for (c,col),y,yl in zip(cats,ys,ly):
    ax.annotate(f'{c}\n{O[c]:,} ({100*O[c]/O["AR total"]:.1f}%)',xy=(0.3,y),xytext=(0.42,yl),va='center',fontsize=5.2,arrowprops=dict(arrowstyle='-',lw=0.4,color='#777'))
ax.set_xlim(-0.4,1.6); ax.set_xticks([]); ax.set_ylabel('AR peaks'); ax.spines[['top','right','bottom']].set_visible(False)
ax.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda x,p:f'{int(x):,}'))
ax.set_title('AR peaks marked by\nH3K4me3 / H3K27me3',fontsize=7,fontweight='bold')
# D,E tracks
lab(0.01,0.555,'D'); lab(0.01,0.29,'E')
fig.text(0.06,0.545,'AR-bound inflammatory genes marked by H3K4me3',fontsize=6.5,fontweight='bold')
for k,gn in enumerate(['NFKB1','OSM']): draw(fig,[0.10+k*0.30,0.33,0.24,0.20],gn,show_ylab=(k==0))
fig.text(0.06,0.282,'AR-bound inflammatory genes marked by H3K27me3',fontsize=6.5,fontweight='bold')
for k,gn in enumerate(['IL1B','IL1A','CCL2']): draw(fig,[0.10+k*0.21,0.065,0.17,0.20],gn,show_ylab=(k==0))
# F monocyte overlap
F=pd.read_csv(R+'Fig4F_monocyte_PBMC_overlap.csv').set_index('metric').value
ax=fig.add_axes([0.73,0.33,0.25,0.21]); lab(0.70,0.555,'F')
m,mi,p=F['monocyte AR peaks'],F['monocyte peaks within fresh PBMC AR peaks'],F['fresh PBMC AR peaks']
v=venn2(subsets=(p-mi,m-mi,mi),set_labels=('PBMC','Monocyte'),set_colors=('#6A3D9A','#E08214'),alpha=0.5,ax=ax)
for t in v.subset_labels:
    if t: t.set_fontsize(6)
for t in v.set_labels: t.set_fontsize(6.5)
ax.set_title('AR peaks, fresh eugonadal cells',fontsize=7,fontweight='bold')
ax.text(0.5,-0.08,f'{100*mi/m:.1f}% of monocyte peaks\nwithin PBMC peaks',transform=ax.transAxes,ha='center',va='top',fontsize=5.6)
fig.savefig('Fig4.pdf'); fig.savefig('Fig4.png',dpi=200); fig.savefig('Fig4.tif',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
