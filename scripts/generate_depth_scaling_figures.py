# SPDX-License-Identifier: MIT
"""Render the depth-scaling results and all-assay trajectory atlas."""
import argparse
from pathlib import Path
import textwrap

from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from analyse_depth_scaling import GAPS, ROOT, SUP, PREFIX
from generate_figure6 import COL, GREY, INK, plt, title, apply_style

GFP = 'GFP_AEQVI_Sarkisyan_2016'
CREILOV = 'PHOT_CHLRE_Chen_2023'
HIS3 = 'HIS7_YEAST_Pokusaeva_2019'
AMAC = 'Q6WV12_9MAXI_Somermeyer_2022'
GCN4 = 'GCN4_YEAST_Staller_2018'
NAME = 'Fig7_Depth_scaling'
ATLAS = 'Supplementary_Fig8_Depth_trajectory_atlas'


def read(directory,name):
    return pd.read_csv(directory/f'{PREFIX}{name}.csv')


def save(fig,name,directory):
    directory.mkdir(parents=True,exist_ok=True)
    plt.rcParams['svg.hashsalt'] = name
    for ext in ('pdf','png','svg'):
        metadata={'CreationDate':None,'ModDate':None} if ext=='pdf' else ({'Date':None} if ext=='svg' else {})
        fig.savefig(directory/f'{name}.{ext}',dpi=300,bbox_inches='tight',pad_inches=.13,metadata=metadata)
    plt.close(fig)


def observed_trajectory(ax,g):
    for field,color,style,marker,label in [
        ('observed',INK,'-','o','Observed'),('mean_predicted',COL['Activity'],'--','s','Position-factorised')]:
        y=g.set_index('depth')[field].reindex(range(g.depth.min(),g.depth.max()+1))
        ax.plot(y.index,100*y,color=color,ls=style,lw=.8,label=label)
        for dense,group in g.groupby(g.n.ge(100)):
            ax.plot(group.depth,100*group[field],ls='',marker=marker,ms=3.2,
                    markerfacecolor=color if dense else 'white',markeredgewidth=.7,color=color)
    ax.set_ylim(-2,103)


def headline(tables,output):
    apply_style()
    depth=read(tables,'coverage')
    fits=read(tables,'fits').query("fit_scope == 'Primary'")
    fit_points=read(tables,'curves')
    fig = plt.figure(figsize=(7.2,6.7))
    gs=fig.add_gridspec(2,2,left=.12,right=.97,bottom=.12,top=.93,wspace=.44,hspace=.65,
                        height_ratios=[1,1.17])
    a,b,c,d=[fig.add_subplot(gs[i,j]) for i,j in [(0,0),(0,1),(1,0),(1,1)]]
    title(a,'a','CreiLOV fluorescence')
    g=depth[depth.assay_id.eq(CREILOV)]
    observed_trajectory(a,g)
    s=fit_points[fit_points.assay_id.eq(CREILOV)&fit_points.model.eq('Generalised exponential')]
    for target,color in [('Observed',INK),('Position-factorised',COL['Activity'])]:
        v=s[s.target.eq(target)]
        a.plot(v.depth,100*v.fitted_fraction,color=color,ls=':',lw=1.1)
    a.set(ylabel='Functional retention (%)',xlabel='Substitutions',yticks=[0,25,50,75,100])
    a.legend(handles=[
        Line2D([],[],color=INK,marker='o',ms=3,label='Observed'),
        Line2D([],[],color=COL['Activity'],ls='--',marker='s',ms=3,label='Position-factorised'),
        Line2D([],[],color=GREY,ls=':',label='Generalised fits')],frameon=False)
    title(b,'b','Additional rarity with depth')
    b.axhline(0,color=GREY,lw=.7,ls='--')
    for key,label,color,style,marker in [
        (GFP,'avGFP',COL['Activity'],'-','o'),
        (CREILOV,'CreiLOV',COL['Activity'],'--','s'),
        (AMAC,'amacGFP',COL['Activity'],':','^'),
        (HIS3,'Yeast His3',COL['Fitness'],'-','D'),
        (GCN4,'Gcn4',COL['Binding'],'-','v')]:
        v=depth[depth.assay_id.eq(key)&depth.n.ge(100)&depth.depth.le(14)]
        b.plot(v.depth,v.additional_R,color=color,ls=style,marker=marker,ms=3,lw=1,label=label)
    b.set(xlabel='Substitutions',ylabel='Additional rarity, ΔR',xlim=(1.5,14.5))
    b.legend(loc='upper left',ncol=2,frameon=False)
    title(c,'c','Decay shape versus its baseline')
    x=fits[fits.model.eq('Generalised exponential')].pivot(
        index=['assay_id','assay_category'],columns='target',values='beta').reset_index()
    identified=fits[fits.model.eq('Generalised exponential')].groupby('assay_id').shape_identifiable.all()
    x=x[x.assay_id.map(identified)]
    c.plot([.38,2.58],[.38,2.58],color=GREY,lw=.7,ls='--')
    c.axhline(1,color=GREY,lw=.5,ls=':')
    for row in x.itertuples(index=False,name=None):
        key,category,obs,pred=row
        c.scatter(pred,obs,s=21,color=COL[category],alpha=.83,edgecolor='none')
        if key in (GFP,CREILOV):
            c.annotate('avGFP' if key==GFP else 'CreiLOV',(pred,obs),xytext=(6,0 if key==GFP else -8),
                       textcoords='offset points',va='center',fontsize=7)
    c.set(xlim=(.38,2.58),ylim=(.38,2.58),xlabel='Position-factorised shape, β',
          ylabel='Observed shape, β')
    title(d,'d','Held-out improvement over baseline')
    scores=fits[fits.model.isin(GAPS)].pivot(index=['assay_id','assay_category'],
                                             columns='model',values='mean_cv_excess_loss')
    d.axvline(0,color=GREY,lw=.7,ls='--')
    for i,model in enumerate(GAPS[1:]):
        gain=scores[GAPS[0]]-scores[model]
        jitter=np.random.default_rng(19).uniform(-.15,.15,len(gain))
        for ((_,cat),value),j in zip(gain.items(),jitter):
            d.scatter(value,i+j,s=15,color=COL[cat],alpha=.75,edgecolor='none')
        d.plot(gain.median(),i,'D',ms=3.7,color=INK)
    d.set_xscale('symlog',linthresh=.01)
    d.set(yticks=range(4),yticklabels=GAPS[1:],ylim=(3.52,-.52),
          xlabel='Reduction in held-out loss (nats/record)')
    fig.text(.12,.027,'Fits and comparisons are restricted to sampled depths. Positive ΔR indicates lower observed retention.',
             fontsize=7,color='#555555')
    save(fig,NAME,output)


def atlas(tables,output):
    apply_style()
    depth=read(tables,'coverage')
    ordered=list(depth.groupby('assay_id',sort=True))
    output.mkdir(parents=True,exist_ok=True)
    with PdfPages(output/f'{ATLAS}.pdf',metadata={'CreationDate':None,'ModDate':None}) as pdf:
        for start in range(0,len(ordered),12):
            fig,axes=plt.subplots(4,3,figsize=(7.2,8.4))
            fig.subplots_adjust(left=.10,right=.98,bottom=.08,top=.92,wspace=.38,hspace=.96)
            part=ordered[start:start+12]
            for ax,(key,g) in zip(axes.flat,part):
                observed_trajectory(ax,g)
                ax.set_title(textwrap.fill(key,25,break_on_hyphens=False),fontsize=6.8,loc='left',pad=3)
                ax.set(xlim=(1.5,max(2.5,g.depth.max()+.5)),yticks=[0,50,100])
                if g.depth.max()==2:
                    ax.set_xticks([2])
                else:
                    ax.xaxis.get_major_locator().set_params(nbins=5,integer=True)
            for ax in list(axes.flat)[len(part):]:
                ax.set_visible(False)
            fig.legend(handles=[Line2D([],[],color=INK,marker='o',ms=3,label='Observed'),
                                Line2D([],[],color=COL['Activity'],ls='--',marker='s',ms=3,label='Position-factorised')],
                       frameon=False,ncol=2,loc='upper center',bbox_to_anchor=(.55,.99))
            fig.supylabel('Functional retention (%)',fontsize=8,x=.012)
            fig.supxlabel('Substitutions',fontsize=8,y=.037)
            fig.text(.98,.013,f'{start+1}–{start+len(part)} of {len(ordered)} assays',
                     ha='right',fontsize=7,color=GREY)
            pdf.savefig(fig,dpi=300)
            plt.close(fig)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tables',type=Path,default=SUP)
    parser.add_argument('--main-dir',type=Path,default=ROOT/'figures/main')
    parser.add_argument('--supp-dir',type=Path,default=ROOT/'figures/supplementary')
    parser.add_argument('--previews',type=Path)
    args=parser.parse_args()
    headline(args.tables,args.main_dir)
    atlas(args.tables,args.supp_dir)
    if args.previews:
        from PIL import Image
        args.previews.mkdir(parents=True,exist_ok=True)
        with Image.open(args.main_dir/f'{NAME}.png') as im:
            im.thumbnail((1250,1250),Image.Resampling.LANCZOS)
            im.save(args.previews/f'{NAME}.png')
