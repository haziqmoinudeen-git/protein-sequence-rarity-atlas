# SPDX-License-Identifier: MIT
"""Render supplementary continuous-score effects without mixing score units."""
import argparse
from pathlib import Path

from generate_figure6 import COL, GREY, INK, plt, title, apply_style
from analyse_quantitative_epistasis import GB1, GFP, ROOT, SUP
import numpy as np
import pandas as pd


def render(tables, output):
    apply_style()
    name = 'Supplementary_Fig7_Quantitative_epistasis'
    plt.rcParams['svg.hashsalt'] = name
    res = pd.read_csv(tables/'S14_Quantitative_epistasis_residuals.csv')
    part = pd.read_csv(tables/'S14_Quantitative_epistasis_threshold_crossing.csv')
    fig,axes = plt.subplots(2,2,figsize=(7.2,5.8))
    fig.subplots_adjust(left=.14,right=.97,bottom=.12,top=.91,wspace=.56,hspace=.75)
    for ax,key,letter,heading,unit,color in [
        (axes[0,0],GFP,'a','GFP fluorescence','Residual (log10 fluorescence)',COL['Activity']),
        (axes[0,1],GB1,'b','GB1 IgG binding','Residual (ln relative binding)',COL['Binding']),
    ]:
        g = res[res.assay_id.eq(key)&res.fold_cut.eq(1.5)].reset_index(drop=True)
        title(ax,letter,heading)
        ax.axvline(0,color=GREY,lw=.7,ls='--')
        for i,r in g.iterrows():
            ax.hlines(i,r.q05_residual,r.q95_residual,color=color,lw=.8)
            ax.hlines(i,r.q25_residual,r.q75_residual,color=color,lw=3)
            ax.plot(r.median_residual,i,'o',color=INK,ms=4)
            ax.annotate(f'n = {r.n:,}',(.98,i),xycoords=ax.get_yaxis_transform(),
                        xytext=(0,7),textcoords='offset points',ha='right',fontsize=7)
        ax.set(ylim=(1.55,-.55),yticks=range(len(g)),yticklabels=g.null_model,xlabel=unit)
    c,d=axes[1]
    title(c,'c','Thermodynamic stability domains')
    c.axvline(0,color=GREY,lw=.7,ls='--')
    g=res[res.effect_unit.eq('kcal/mol')&res.effect_cut.eq(.5)]
    for i,model in enumerate(['Additive stability change','Interior stability scores']):
        x=g.loc[g.null_model.eq(model),'median_residual'].to_numpy()
        jitter=np.random.default_rng(19).uniform(-.18,.18,len(x))
        c.scatter(x,i+jitter,color=COL['Stability'],alpha=.65,s=13,edgecolor='none')
        c.plot(np.median(x),i,'D',color=INK,ms=4)
    c.set(ylim=(1.5,-.5),yticks=[0,1],yticklabels=['All scores','Interior scores'],
          xlabel='Domain median residual (kcal/mol)')
    title(d,'d','Unexpected binary losses')
    groups=[('GFP',part.assay_id.eq(GFP),'Log additive',np.log10(1.1)),
            ('GB1',part.assay_id.eq(GB1),'Log additive',np.log(1.1)),
            ('Stability',~part.assay_id.isin([GFP,GB1]),'Additive stability change',.1)]
    kinds=[('Expected cumulative loss',COL['Activity']),('Additional restrictive departure',COL['Binding']),
           ('Ambiguous',GREY)]
    for i,(label,mask,model,margin) in enumerate(groups):
        h=part[mask & part.null_model.eq(model) & np.isclose(part.margin_score,margin)
               & part.both_singles_pass & part.uncertainty_rule.eq('Cutoff margin')]
        counts=h.groupby('classification').n.sum()
        start=0
        for kind,color in kinds:
            frac=100*counts.get(kind,0)/counts.sum()
            d.barh(i,frac,left=start,height=.46,color=color,alpha=.85,label=kind if i==0 else None)
            start+=frac
    d.set(yticks=range(3),yticklabels=[g[0] for g in groups],ylim=(2.6,-.6),
          xlabel='Share of unexpected losses (%)',xlim=(0,100),xticks=[0,25,50,75,100])
    d.legend(loc='upper center',bbox_to_anchor=(.52,-.32),frameon=False,ncol=1)
    output.mkdir(parents=True,exist_ok=True)
    for ext in ['pdf','png','svg']:
        metadata={'CreationDate':None,'ModDate':None} if ext=='pdf' else ({'Date':None} if ext=='svg' else {})
        fig.savefig(output/f'{name}.{ext}',dpi=300,bbox_inches='tight',pad_inches=.13,metadata=metadata)
    plt.close(fig)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tables',type=Path,default=SUP)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'figures/supplementary')
    args=parser.parse_args()
    render(args.tables,args.output_dir)
