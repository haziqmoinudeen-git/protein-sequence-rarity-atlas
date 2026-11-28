"""Render the six opening panels from the frozen publication renderer and data."""
import argparse
import ast
from pathlib import Path
import textwrap
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
import numpy as np
import pandas as pd

parser=argparse.ArgumentParser()
parser.add_argument('repository',type=Path)
parser.add_argument('destination',type=Path)
args=parser.parse_args()
root=args.repository
renderer=root/'scripts/generate_publication_figures.py'
tree=ast.parse(renderer.read_text())
# Execute only the original style definitions and plotting helpers. The original
# script's top-level exports and analysis-adjacent setup are outside this selection.
names={'COL','CATS','GREY','INK','AXE','title','rscale','ref','ecdf','rain','legend'}
nodes=[node for node in tree.body if
       (isinstance(node,ast.FunctionDef) and node.name in names)
       or (isinstance(node,ast.Assign) and isinstance(node.targets[0],ast.Name)
           and node.targets[0].id in names)
       or (isinstance(node,ast.Expr) and ast.unparse(node).startswith('plt.rcParams.update'))]
exec(compile(ast.Module(body=nodes,type_ignores=[]),str(renderer),'exec'))
p=pd.read_csv(root/'data/figure_inputs/early/rarity_exponents_protein_level.csv')
summary=pd.read_csv(root/'manuscript_final/tables/Table_1_category_summary.csv').set_index('category')
cat=pd.read_csv(root/'data/figure_inputs/early/rarity_by_category.csv').set_index('assay_type')
cat[['ci_lower','ci_upper']]=summary.loc[cat.index,['median_ci_lower','median_ci_upper']].to_numpy()
v=pd.read_csv(root/'manuscript_final/statistics/overall_distribution.csv').iloc[0]
assert len(p)==179 and p.R_full.ge(77).sum()==79
titles=['Overall cumulative rarity','Cumulative rarity by phenotype','Individual protein rarity',
        'Median rarity by phenotype','Proteins with R ≥ 77','Per-residue rarity']
args.destination.mkdir(parents=True,exist_ok=True)
for layout in ('Balanced','Asymmetric','Compact'):
    rng=np.random.default_rng(19)
    if layout=='Asymmetric':
        fig=plt.figure(figsize=(7.8,8.8))
        grid=fig.add_gridspec(4,2,left=.17,right=.97,top=.95,bottom=.07,hspace=.78,wspace=.60,
                              height_ratios=[1,1.36,1,1])
        axes=[fig.add_subplot(grid[0,0]),fig.add_subplot(grid[0,1]),fig.add_subplot(grid[1,:]),
              fig.add_subplot(grid[2,0]),fig.add_subplot(grid[2,1]),fig.add_subplot(grid[3,:])]
    else:
        fig=plt.figure(figsize=(7.8,8.0 if layout=='Balanced' else 6.35))
        grid=fig.add_gridspec(3,2,left=.17,right=.97,top=.94,bottom=.085,hspace=.67 if layout=='Balanced' else .85,wspace=.57)
        axes=[fig.add_subplot(slot) for slot in grid]
    a,b,c,d,e,f=axes
    for ax,letter,label in zip(axes,'abcdef',titles):
        title(ax,letter,label)
    q=p.R_full.quantile([.25,.5,.75])
    ecdf(a,p.R_full)
    ref(a)
    a.set(xlabel='Full-length rarity, R',ylabel='Cumulative fraction',ylim=(0,1.03))
    rscale(a)
    a.axvspan(q.iloc[0],q.iloc[2],color=GREY,alpha=.17)
    a.plot(q.iloc[1],.5,'o',color=INK,ms=4)
    a.text(.97,.13,f'n = {len(p)}\nMedian {q.iloc[1]:.2f}\nIQR {q.iloc[0]:.2f}–{q.iloc[2]:.2f}',
           transform=a.transAxes,ha='right',fontsize=7)
    a.text(77,.98,'R = 77',rotation=90,color=AXE,fontsize=7,ha='right',va='top')
    for k in CATS:
        ecdf(b,p.loc[p.assay_type==k,'R_full'],COL[k],k)
    rscale(b)
    b.set(xlabel='Full-length rarity, R',ylabel='Cumulative fraction',ylim=(0,1.03))
    legend(b,loc='upper left',ncol=1,handlelength=1.25,fontsize=6.6)
    rain(c,p)
    rscale(c)
    ref(c)
    c.set_xlabel('Full-length rarity, R')
    ordered=cat.loc[CATS].sort_values('median_R_full')
    for i,(k,r) in enumerate(ordered.iterrows()):
        d.errorbar(r.median_R_full,i,xerr=[[r.median_R_full-r.ci_lower],[r.ci_upper-r.median_R_full]],
                   fmt='o',ms=4,color=COL[k],lw=1,capsize=2)
    d.set(yticks=range(5),yticklabels=ordered.index,ylim=(4.5,-.5),
          xlabel='Median R (95% bootstrap CI)',xlim=(0,290))
    for i,k in enumerate(CATS):
        values=p.loc[p.assay_type.eq(k),'R_full']
        count=values.ge(77).sum()
        pct=100*count/len(values)
        e.scatter(pct,i,color=COL[k],s=25)
        left=pct>81
        e.text(pct+(-4 if left else 4),i,f'{count}/{len(values)}',ha='right' if left else 'left',va='center',fontsize=7)
    e.errorbar(v.pct_ge_77,5,xerr=[[v.pct_ge_77-v.wilson_lower],[v.wilson_upper-v.pct_ge_77]],
               fmt='o',color=INK,ms=4,lw=1)
    e.text(57,5,f'{v.pct_ge_77:.1f}% (79/179)',va='center',fontsize=7)
    e.set(yticks=range(6),yticklabels=CATS+['Overall'],xlim=(0,108),xticks=[0,25,50,75,100],
          xlabel='Proteins (%)',ylim=(5.6,-.6))
    rain(f,p,'R_per_residue',labels=False)
    f.set(xlabel='Per-residue rarity, R/L',xlim=(-.02,1.1))
    stem=args.destination/f'Figure_01_{layout}'
    for ext in ('pdf','svg','png'):
        fig.savefig(stem.with_suffix('.'+ext),dpi=600 if ext=='png' else 300)
    # PostScript lacks alpha. Blend the markers and IQR shade with white
    # so the EPS keeps all artist geometry in vector form.
    def against_white(colour, alpha):
        return tuple(1 - (1 - component) * alpha for component in to_rgb(colour))
    band = a.patches[0]
    band.set_facecolor(against_white(GREY,.17))
    band.set_alpha(1)
    band.set_zorder(.3)
    for ax in (c,f):
        for collection in ax.collections:
            if collection.get_alpha() == .65:
                solid = [against_white(color,.65) for color in collection.get_facecolors()]
                collection.set_alpha(1)
                collection.set_facecolors(solid)
    fig.savefig(stem.with_suffix('.eps'))
    plt.close(fig)
