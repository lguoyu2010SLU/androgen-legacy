import pandas as pd, numpy as np, matplotlib as mpl
R='results/13_cutrun/'
T=pd.read_csv(R+'Fig4DE_tracks_binned_signal.tsv',sep='\t'); T['mark']=T.track.str.split('_').str[0]
G=pd.read_csv(R+'track_gene_coordinates.csv').set_index('gene')
PK={m:pd.read_csv(R+f'track_peaks_{f}.bed',sep='\t',header=None,usecols=[0,1,2]) for m,f in [('AR','ar'),('H3K4me3','k4'),('H3K27me3','k27')]}
COL={'AR':'#6A3D9A','H3K4me3':'#2E7D32','H3K27me3':'#C62828'}
def draw(fig, rect, gene, show_ylab=True, title=True):
    x0,y0,w,h=rect; sub=T[T.gene==gene]; g=G.loc[gene]
    marks=['AR','H3K4me3','H3K27me3']; hh=h/ (len(marks)+0.9)
    M=sub.groupby(['mark','bin_start','bin_end']).mean_signal.mean().reset_index()
    lo,hi=M.bin_start.min(),M.bin_end.max(); axes=[]
    for i,m in enumerate(marks):
        ax=fig.add_axes([x0,y0+h-(i+1)*hh,w,hh*0.82]); d=M[M.mark==m]
        xs=(d.bin_start+d.bin_end)/2; ax.fill_between(xs,0,d.mean_signal,color=COL[m],lw=0,step='mid')
        p=PK[m]; p=p[(p[0]==g.chrom)&(p[2]>=lo)&(p[1]<=hi)]
        ymax=max(d.mean_signal.max(),1e-3)*1.15; ax.set_ylim(0,ymax*1.25)
        for _,r in p.iterrows(): ax.plot([max(r[1],lo),min(r[2],hi)],[ymax*1.15]*2,color=COL[m],lw=2.2,solid_capstyle='butt')
        ax.set_xlim(lo,hi); ax.set_xticks([]); ax.set_yticks([0,round(ymax/1.15,1)]); ax.tick_params(labelsize=4.8,length=1.5,pad=1)
        for sp in ['top','right','bottom']: ax.spines[sp].set_visible(False)
        if show_ylab: ax.set_ylabel(m,fontsize=5.5,rotation=0,ha='right',va='center',color=COL[m])
        if i==0 and title: ax.set_title(gene,fontsize=6.5,fontstyle='italic',pad=2)
        axes.append(ax)
    ax=fig.add_axes([x0,y0,w,hh*0.6]); ax.set_xlim(lo,hi); ax.set_ylim(-1,1); ax.axis('off')
    ax.plot([g.start,g.end],[0,0],color='black',lw=2.5,solid_capstyle='butt')
    a,b=(g.end,g.end+ (hi-lo)*0.05) if g.strand=='+' else (g.start,g.start-(hi-lo)*0.05)
    ax.annotate('',xy=(b,0),xytext=(a,0),arrowprops=dict(arrowstyle='->',lw=0.8))
    ax.text(lo,-0.9,f'{g.chrom}:{lo:,}–{hi:,}',fontsize=4.5,color='#555')
    return axes
