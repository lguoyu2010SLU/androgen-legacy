import pandas as pd, numpy as np, matplotlib as mpl, matplotlib.pyplot as plt, textwrap, os, sys
from matplotlib_venn import venn2
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':6.5,'axes.linewidth':0.6,'pdf.fonttype':42})
SI='supplementary_tables/'
EF=sys.argv[1] if len(sys.argv)>1 else None   # folder with monocyte enrichment CSVs (GO_BP, KEGG) when available
fig=plt.figure(figsize=(7.0,9.6))
def lab(ax,L,x=-0.02,y=1.02): ax.text(x,y,L,transform=ax.transAxes,fontsize=11,fontweight='bold',ha='right',va='bottom')
cmap=mpl.colormaps['viridis_r']
def bars(ax,df,title,n,L,wrap=38):
    d=df.sort_values('p.adjust').head(n).iloc[::-1]
    lp=-np.log10(d['p.adjust']); norm=mpl.colors.Normalize(vmin=1.3,vmax=max(lp.max(),2))
    ax.barh(range(len(d)),d.FoldEnrichment,color=cmap(norm(lp)),height=0.7)
    for i,(fe,c) in enumerate(zip(d.FoldEnrichment,d.Count)): ax.text(fe+0.05,i,str(c),va='center',fontsize=5.5)
    ax.set_yticks(range(len(d))); ax.set_yticklabels([textwrap.shorten(x,wrap,placeholder='…') for x in d.Description],fontsize=5.6)
    ax.set_xlabel('Fold enrichment'); ax.set_title(title,fontsize=7,fontweight='bold',loc='right'); ax.spines[['top','right']].set_visible(False)
    ax.set_xlim(0,d.FoldEnrichment.max()*1.15); lab(ax,L,-1.45)
    sm=mpl.cm.ScalarMappable(norm=norm,cmap=cmap); cax=ax.inset_axes([1.04,0.0,0.05,0.35]); cb=fig.colorbar(sm,cax=cax); cb.set_label('−log10 adj. P',fontsize=5.5); cb.ax.tick_params(labelsize=5)
# A Venn
ax=fig.add_axes([0.03,0.76,0.27,0.20]); lab(ax,'A',0.06,1.06)
v=venn2(subsets=(3141,496,2669),set_labels=('Eugonadal','Hypogonadal'),set_colors=('#2F6FCF','#D0402B'),alpha=0.45,ax=ax)
for t in v.subset_labels: 
    if t: t.set_fontsize(7)
for t in v.set_labels: t.set_fontsize(7)
ax.set_title('AR peaks in cultured PBMCs',fontsize=7,fontweight='bold')
ax.text(0.5,-0.04,'Hypogonadal-specific: 47/496 reproducible;\neugonadal signal ≥ hypogonadal at all 496',transform=ax.transAxes,ha='center',va='top',fontsize=5.6,color='#444')

# B violin: monocyte H3K27ac/H3K9me3 at conditional AR sites
r=pd.read_csv('results/13_cutrun/AR_peaks_ratio_of_ratios.tsv',sep='\t'); r=r[r.valid_Mono==1]
eu=np.log2(r.EU_H3K27ac/r.EU_H3K9me3); lo=np.log2(r.LO_H3K27ac/r.LO_H3K9me3); ok=np.isfinite(eu)&np.isfinite(lo); eu,lo=eu[ok],lo[ok]
ax=fig.add_axes([0.43,0.785,0.13,0.165]); lab(ax,'B',-0.55,1.04)
vp=ax.violinplot([eu,lo],positions=[0,1],showextrema=False,widths=0.8)
for b_,c_ in zip(vp['bodies'],['#6A9BE0','#E07A6A']): b_.set_facecolor(c_); b_.set_alpha(0.6); b_.set_edgecolor('none')
rng=np.random.default_rng(1)
for i,v_ in enumerate([eu,lo]):
    ax.scatter(i+rng.uniform(-0.12,0.12,len(v_)),v_,s=0.4,c='k',alpha=0.35,lw=0); ax.plot([i-0.22,i+0.22],[np.median(v_)]*2,c='k',lw=1.2)
ax.axhline(0,ls='--',c='grey',lw=0.5); ax.set_xticks([0,1]); ax.set_xticklabels(['Eugonadal','Hypo-\ngonadal'],fontsize=6)
ax.set_ylabel('log2(H3K27ac / H3K9me3)\nper conditional AR site',fontsize=6)
ax.set_title('Monocytes, conditional AR sites',fontsize=7,fontweight='bold')
y=max(eu.max(),lo.max())+0.3; ax.plot([0,0,1,1],[y,y+0.2,y+0.2,y],c='k',lw=0.6); ax.text(0.5,y+0.3,'P < 0.0001',ha='center',fontsize=6)
ax.set_xlabel(f'n = {len(eu)} sites',fontsize=6); ax.spines[['top','right']].set_visible(False)
print('violin n',len(eu), 'medians',np.median(eu),np.median(lo))

# C,D,E
bars(fig.add_axes([0.79,0.835,0.12,0.10]),pd.read_csv(SI+'Verified_Supple_table5_GO_MF_enrichment_PBMC.csv'),'GO molecular function (5 of 5)',5,'C',32)
bars(fig.add_axes([0.31,0.40,0.15,0.29]),pd.read_csv(SI+'Verified_Supple_table4_GO_BP_enrichment_PBMC.csv'),'GO biological process (top 15 of 28)',15,'D',40)
bars(fig.add_axes([0.78,0.40,0.13,0.29]),pd.read_csv(SI+'Verified_Supple_table6_KEGG_enrichment_PBMC.csv'),'KEGG (top 15 of 42)',15,'E',36)
# E,F monocyte
axE=fig.add_axes([0.31,0.04,0.15,0.27]); axF=fig.add_axes([0.78,0.04,0.13,0.27])
if EF and os.path.exists(os.path.join(EF,'monocyte_GO_BP.csv')):
    bars(axE,pd.read_csv(os.path.join(EF,'monocyte_GO_BP.csv')),'Monocyte AR genes: GO BP (15 of 198)',15,'F',34)
    bars(axF,pd.read_csv(os.path.join(EF,'monocyte_KEGG.csv')),'Monocyte AR genes: KEGG (15 of 39)',15,'G',36)
else:
    for a,L in [(axE,'E'),(axF,'F')]:
        a.text(0.5,0.5,'Monocyte enrichment\n(pending Libra rerun)',ha='center',va='center',fontsize=7,color='#B45309'); a.axis('off'); lab(a,L,-0.95)
O='figures_out/'; fig.savefig(O+'Fig6.pdf'); fig.savefig(O+'Fig6.png',dpi=200); fig.savefig(O+'Fig6.tif',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
