import pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from scipy.stats import wilcoxon
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7,'axes.linewidth':0.6,'pdf.fonttype':42})
INK='#222222'; MUTED='#666666'
order=['Restored','Restored with overshoot','Overshoot','Amplified']
col={'Restored':'#2F6FCF','Restored with overshoot':'#1E9E8A','Overshoot':'#D9822B','Amplified':'#A8323E'}
desc={'Restored':'below →\nabout eugonadal','Restored with overshoot':'below →\nbeyond eugonadal','Overshoot':'at eugonadal →\nbeyond','Amplified':'above →\nfurther beyond'}
d=pd.read_csv('derived/gene_classes_EuT_reference.csv',low_memory=False)
R=d[(d.new_class!='Not responsive')&(d.celltype.isin(['Classical_Mono','CD4_naive_T','CD4_memory_T','Treg']))].copy()
for c in ['hA','hC']: R[c+'v']=100*2**(R[c]-R.S99_C)
fig=plt.figure(figsize=(7.2,5.6))
# ---------- B: four classes, induced genes, individual trajectories + median arrow
bx0,by0,bw,bh,gx=0.15,0.55,0.175,0.34,0.03
for i,k in enumerate(order):
    ax=fig.add_axes([bx0+i*(bw+gx),by0,bw,bh])
    x=R[(R.new_class==k)&(R.direction=='up')]
    ax.set_yscale('log',base=2); ax.set_ylim(12.5,800); ax.set_xlim(-0.65,1.5)
    ax.axhspan(12.5,100,color='#F1F3F6',zorder=0)
    ax.axhline(100,ls='--',lw=0.9,color=INK,zorder=1)
    for a,b in zip(x.hAv.clip(13,780),x.hCv.clip(13,780)): ax.plot([0,1],[a,b],color=col[k],alpha=0.22,lw=0.6,zorder=2)
    ma,mb=x.hAv.median(),x.hCv.median()
    ax.add_patch(FancyArrowPatch((0,ma),(1,mb),arrowstyle='-|>',mutation_scale=8,lw=1.8,color=col[k],shrinkA=3,shrinkB=3,zorder=4))
    ax.plot([0,1],[ma,mb],'o',ms=4.5,color=col[k],mec='white',mew=1,zorder=5)
    ax.text(-0.08,ma,f'{ma:.0f}',ha='right',va='center',fontsize=5.8,color=INK,zorder=6)
    ax.text(1.08,mb,f'{mb:.0f}',ha='left',va='center',fontsize=5.8,color=INK,zorder=6)
    ax.set_xticks([0,1]); ax.set_xticklabels(['−T','+T'],fontsize=6)
    ax.set_yticks([25,50,100,200,400]); ax.set_yticklabels(['25','50','100','200','400'] if i==0 else [])
    ax.minorticks_off(); ax.tick_params(length=2)
    for s in ['top','right']: ax.spines[s].set_visible(False)
    ax.set_title(k.replace(' with ',' with\n'),fontsize=6.6,fontweight='bold',color=col[k],pad=3)
    ax.text(0.5,-0.12,desc[k],transform=ax.transAxes,ha='center',va='top',fontsize=5.4,color=INK)
    ax.text(0.5,-0.24,f'n = {len(x)} genes',transform=ax.transAxes,ha='center',va='top',fontsize=5.4,color=MUTED)
    if i==0:
        ax.set_ylabel('% of testosterone-treated\neugonadal level (Eu+T = 100)',fontsize=6)
        ax.text(-0.6,108,'Eu+T',fontsize=5.4,color=INK,va='bottom')
        ax.text(-0.6,16,'below\neugonadal',fontsize=5,color=MUTED,va='bottom')
fig.text(bx0+2*(bw+gx)-gx/2,0.955,'Hypogonadal (androgen-deprived) cells, genes induced by testosterone',ha='center',fontsize=6.6,color=INK)
# ---------- C: class composition
cts=[('Classical_Mono','Monocytes'),('CD4_naive_T','Naive CD4⁺ T'),('CD4_memory_T','Memory CD4⁺ T'),('Treg','Treg')]
ax=fig.add_axes([0.17,0.07,0.45,0.27])
for i,(ct,lab) in enumerate(cts):
    x=R[R.celltype==ct]; n=len(x); b=0
    for k in order:
        c=(x.new_class==k).sum(); pc=100*c/n
        ax.barh(i,pc,left=b,color=col[k],height=0.66,edgecolor='white',lw=0.6)
        if c>=4: ax.text(b+pc/2,i,str(c),ha='center',va='center',color='white',fontsize=6)
        b+=pc
    ax.text(101.5,i,f'n = {n}',va='center',fontsize=6,color=INK)
ax.set_yticks(range(4)); ax.set_yticklabels([l for _,l in cts]); ax.invert_yaxis(); ax.set_xlim(0,100)
ax.set_xlabel('% of testosterone-responsive genes (induced and repressed)')
[ax.spines[s].set_visible(False) for s in ['top','right']]
hs=[plt.Rectangle((0,0),1,1,color=col[k]) for k in order]
ax.legend(hs,order,frameon=False,fontsize=6,loc='upper left',bbox_to_anchor=(1.12,1.0),handlelength=1)
for xx,yy,l in [(0.01,0.955,'A'),(0.01,0.38,'B')]: fig.text(xx,yy,l,fontsize=10,fontweight='bold')
fig.savefig('figures_out/Fig4.pdf'); fig.savefig('figures_out/Fig4.png',dpi=200); fig.savefig('figures_out/Fig4.tif',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
# data for source values
out=R[R.direction=='up'][['celltype','gene','new_class','hAv','hCv']].rename(columns={'hAv':'deprived_untreated_pct_of_EuT','hCv':'deprived_treated_pct_of_EuT','new_class':'class'})
out.round(1).to_csv('figures_out/Fig4A_trajectories.csv',index=False)
print(R[R.direction=='up'].groupby('new_class')[['hAv','hCv']].median().round(0))
