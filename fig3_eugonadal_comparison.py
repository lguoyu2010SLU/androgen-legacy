import pandas as pd, numpy as np, matplotlib as mpl, matplotlib.pyplot as plt
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':6.5,'axes.linewidth':0.6,'xtick.major.width':0.5,'ytick.major.width':0.5,'pdf.fonttype':42})
G=pd.read_csv('results/08_eugonadal/hallmark_fgsea_by_donor.csv')
G['pw']=G.pathway.str.replace('HALLMARK_','')
cts=[('Classical_Mono','Mono-\ncytes'),('CD4_naive_T','Naive\nCD4⁺ T'),('CD4_memory_T','Memory\nCD4⁺ T'),('Treg','Treg'),('MAIT','MAIT'),
     ('CD8_TEM','CD8⁺\nTEM'),('NK','NK\ndim'),('NK_CD56bright','NK\nbright'),('B_cells','B cells'),('Basophils','Baso-\nphils')]
pws=[('TNFA_SIGNALING_VIA_NFKB','TNF-α signaling via NF-κB'),('INFLAMMATORY_RESPONSE','Inflammatory response'),('IL6_JAK_STAT3_SIGNALING','IL-6/JAK/STAT3 signaling'),
     ('IL2_STAT5_SIGNALING','IL-2/STAT5 signaling'),('INTERFERON_ALPHA_RESPONSE','IFN-α response'),('INTERFERON_GAMMA_RESPONSE','IFN-γ response'),('CHOLESTEROL_HOMEOSTASIS','Cholesterol homeostasis')]
H=['S01','S02','S05']; GREY='#8C8C8C'; RED='#C8372D'; mk={'S01':'o','S02':'^','S05':'s'}
fig,axs=plt.subplots(4,2,figsize=(7.0,8.6)); axs=axs.ravel()
out=[]
for k,(pw,title) in enumerate(pws):
    ax=axs[k]; X=G[G.pw==pw]
    for i,(ct,_) in enumerate(cts):
        Y=X[X.celltype==ct].set_index('donor')
        h=Y.loc[H,'NES']; e=Y.loc['S99','NES']
        ax.bar(i-0.19,h.mean(),0.36,color=GREY,alpha=0.55,linewidth=0)
        for j,d in enumerate(H):
            sig=Y.loc[d,'padj']<0.05
            ax.scatter(i-0.19+(j-1)*0.09,Y.loc[d,'NES'],s=9,marker=mk[d],facecolor='#333' if sig else 'white',edgecolor='#333',linewidth=0.5,zorder=3)
        ax.bar(i+0.19,e,0.36,color=RED,linewidth=0.8 if Y.loc['S99','padj']<0.05 else 0,edgecolor='black')
        out.append(dict(pathway=pw,celltype=ct,**{d:round(Y.loc[d,'NES'],2) for d in H+['S99']},hypo_mean=round(h.mean(),2)))
    ax.axhline(0,color='black',linewidth=0.6); ax.set_ylim(-2.6,3.0); ax.set_xlim(-0.6,len(cts)-0.4)
    ax.set_xticks(range(len(cts))); ax.set_xticklabels([l for _,l in cts],fontsize=5.3)
    ax.set_ylabel('NES, testosterone vs. untreated' if k%2==0 else '',fontsize=6); ax.set_title(title,fontsize=7.5,fontweight='bold',loc='left',pad=3)
    ax.text(0.995,0.97,'Up with testosterone',transform=ax.transAxes,ha='right',va='top',fontsize=5.3,color='#555')
    ax.text(0.995,0.03,'Down with testosterone',transform=ax.transAxes,ha='right',va='bottom',fontsize=5.3,color='#555')
    ax.spines[['top','right']].set_visible(False)
    ax.text(-0.13,1.04,'ABCDEFGH'[k],transform=ax.transAxes,fontsize=10,fontweight='bold',va='bottom')
# H discordance
ax=axs[7]
disc=[('S01',5,31),('S02',3,29),('S05',8,34),('S99',19,45)]
for i,(d,a,b) in enumerate(disc):
    ax.bar(i,100*a/b,0.6,color=RED if d=='S99' else GREY,alpha=1 if d=='S99' else 0.55)
    ax.text(i,100*a/b+1.5,f'{a}/{b}',ha='center',fontsize=5.8)
ax.set_xticks(range(4)); ax.set_xticklabels(['S01\nhypogonadal','S02\nhypogonadal','S05\nhypogonadal','S99\neugonadal'],fontsize=5.8)
ax.set_ylabel('% discordant pathway–cell type\ncombinations',fontsize=6); ax.set_ylim(0,52); ax.spines[['top','right']].set_visible(False)
ax.set_title('Discordance with the other three donors',fontsize=7.5,fontweight='bold',loc='left',pad=3)
ax.text(-0.13,1.04,'H',transform=ax.transAxes,fontsize=10,fontweight='bold',va='bottom')
# legend
from matplotlib.patches import Patch; from matplotlib.lines import Line2D
hd=[Patch(color=GREY,alpha=0.55,label='Hypogonadal, mean (n = 3)'),Patch(color=RED,label='Eugonadal (n = 1)'),
    Line2D([],[],marker='o',ls='',mfc='#333',mec='#333',ms=3.5,label='S01'),Line2D([],[],marker='^',ls='',mfc='#333',mec='#333',ms=3.5,label='S02'),
    Line2D([],[],marker='s',ls='',mfc='#333',mec='#333',ms=3.5,label='S05'),Line2D([],[],marker='o',ls='',mfc='white',mec='#333',ms=3.5,label='Open: adj. P ≥ 0.05'),Patch(facecolor=RED,edgecolor='black',linewidth=0.8,label='Outlined: adj. P < 0.05')]
fig.legend(handles=hd,loc='lower center',ncol=7,frameon=False,fontsize=6,bbox_to_anchor=(0.5,0.0),handlelength=1.2,columnspacing=1.2)
fig.tight_layout(rect=(0,0.03,1,1),h_pad=1.6,w_pad=1.5)
fig.savefig('Fig3_eugonadal_vs_hypogonadal_NES.pdf'); fig.savefig('Fig3_eugonadal_vs_hypogonadal_NES.png',dpi=200)
fig.savefig('Fig3_eugonadal_vs_hypogonadal_NES.tif',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
pd.DataFrame(out).to_csv('Fig3_source_data_NES.csv',index=False)
