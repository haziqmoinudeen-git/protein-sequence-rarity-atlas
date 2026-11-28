# SPDX-License-Identifier: MIT
"""Render the multi-substitution results from the public S13 tables."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SUP = ROOT/'manuscript_final/supplementary'
NAME = 'Fig6_Multisubstitution_constraints'
GFP = 'GFP_AEQVI_Sarkisyan_2016'
INK, GREY = '#30363B', '#92999F'
COL = dict(zip(['Activity','Binding','Stability','Expression','Fitness'],
               ['#4477AA','#8870A5','#B28A32','#CC7766','#287C79']))


def title(ax, letter, text):
    ax.set_title(text, loc='left', pad=10, fontsize=9)
    ax.annotate(letter, xy=(0,1), xycoords='axes fraction', xytext=(-20,10),
                textcoords='offset points', fontweight='bold', fontsize=11, va='baseline')


def read(directory, name):
    return pd.read_csv(directory/f'S13_Multisubstitution_{name}.csv')


def apply_style():
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Liberation Sans','DejaVu Sans'],
                         'font.size':8,'axes.labelsize':8,'axes.titlesize':9,'xtick.labelsize':7,
                         'ytick.labelsize':7,'legend.fontsize':7,'axes.spines.top':False,
                         'axes.spines.right':False,'axes.linewidth':.5,'axes.edgecolor':'#777777',
                         'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':3,
                         'ytick.major.size':3,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
                         'svg.hashsalt':NAME,'savefig.facecolor':'white'})


def render(tables, output, previews=None):
    apply_style()
    output.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(7.2,6.7))
    gs = fig.add_gridspec(2,2,left=.11,right=.97,bottom=.12,top=.93,wspace=.4,
                          hspace=.7,height_ratios=[1,1.3])
    a,b,c,d = [fig.add_subplot(gs[i,j]) for i,j in [(0,0),(0,1),(1,0),(1,1)]]
    observed_color, predicted_color = INK, COL['Activity']
    title(a,'a','Overall functional retention')
    overall = read(tables,'overall').query("scope == 'All'").set_index('weighting')
    weights = ['Variant records','Assays','Proteins']
    for i,weight in enumerate(weights):
        row = overall.loc[weight]
        x = np.array([row.observed,row.mean_predicted])*100
        a.plot(x,[i,i],color=GREY,lw=1)
        a.plot(x[0],i,'o',color=observed_color,ms=4)
        a.plot(x[1],i,'s',color=predicted_color,ms=4)
        for j,color in enumerate([observed_color,predicted_color]):
            left = x[j] == min(x)
            a.annotate(f'{x[j]:.1f}%',(x[j],i),xytext=(-4 if left else 4,7),
                       textcoords='offset points',ha='right' if left else 'left',
                       color=color,fontsize=7)
    pooled = overall.loc[weights[0]]
    a.text(.02,.02,f'{int(pooled.n_assays)} assays · {int(pooled.n):,} records',
           transform=a.transAxes,fontsize=7)
    a.set(yticks=range(3),yticklabels=['Record-weighted','Assay-weighted','Protein-weighted'],
          ylim=(2.8,-.6),xlabel='Functional fraction (%)',xlim=(16,81),xticks=[20,40,60,80])
    title(b,'b','GFP functional retention by depth')
    depth = read(tables,'depth')
    g = depth[depth.assay_id.eq(GFP) & depth.n.ge(25)]
    for field,band,color,style,marker,label in [
        ('observed','observed',observed_color,'-','o','Observed'),
        ('mean_predicted','predicted',predicted_color,'--','s','Position-factorised')]:
        b.fill_between(g.depth,100*g[f'delete_site_{band}_min'],100*g[f'delete_site_{band}_max'],
                       color=color,alpha=.12,linewidth=0)
        b.plot(g.depth,100*g[field],color=color,ls=style,marker=marker,ms=3.5,lw=1.2,label=label)
    b.set(xlabel='Amino-acid substitutions',ylabel='Functional fraction (%)',
          xticks=[2,4,6,8,10,12],ylim=(0,102),yticks=[0,25,50,75,100])
    b.legend(loc='upper right',frameon=False)
    highlight = g[g.depth.eq(10)].iloc[0]
    b.annotate(f'{highlight.predicted_to_observed:.0f}-fold at depth 10',
               xy=(10,100*highlight.mean_predicted),xytext=(9.7,66),
               ha='center',fontsize=7,color=INK,
               arrowprops={'arrowstyle':'-','lw':.6,'color':GREY})
    title(c,'c','Changes within matched assays')
    pairs = read(tables,'matches').query('minimum_records == 100 and depth_from in [2,3,4]')
    summary = read(tables,'match_summary').query("scope == 'All' and minimum_records == 100")
    ticklabels = []
    c.axhline(0,color=GREY,lw=.7,ls=(0,(3,3)))
    rng = np.random.default_rng(19)
    for i,start in enumerate([2,3,4]):
        selected = pairs[pairs.depth_from.eq(start)].sort_values('assay_id')
        stats = summary[summary.depth_from.eq(start)].iloc[0]
        ticklabels.append(f'{start}→{start+1}\n(n = {len(selected)})')
        for x,row in zip(i+rng.uniform(-.18,.10,len(selected)),selected.itertuples()):
            c.scatter(x,row.change_pp,s=24 if row.assay_id==GFP else 15,
                      color=COL[row.assay_category],edgecolor=INK if row.assay_id==GFP else 'none',
                      linewidth=.7,alpha=.85,zorder=3)
        m = stats.mean_protein_change_pp
        c.errorbar(i+.23,m,yerr=[[m-stats.ci_lower],[stats.ci_upper-m]],
                   fmt='D',ms=3,color=INK,lw=.8,capsize=2,zorder=4)
    c.set(xlim=(-.47,2.52),xticks=range(3),xticklabels=ticklabels,
          xlabel='Matched change in substitution depth',ylabel='Change in overprediction (pp)')
    handles = [Line2D([],[],marker='o',ls='',ms=3.5,color=COL[k],label=k)
               for k in COL if k in set(pairs.assay_category)]
    handles.append(Line2D([],[],marker='D',ls='',ms=3.5,color=INK,label='Protein mean'))
    c.legend(handles=handles,loc='upper right',ncol=2,frameon=False,handletextpad=.3,columnspacing=.65)
    c.set_ylim(-36,42)
    title(d,'d','Double-mutant outcomes')
    ds = read(tables,'double_summary')
    for i,both in enumerate([True,False]):
        for j,(scope,color,marker) in enumerate([('All',INK,'o'),('GFP',COL['Activity'],'s')]):
            row = ds[ds.scope.eq(scope) & ds.both_singles_pass.eq(both)].iloc[0]
            y = i + (j-.5)*.32
            percent = 100*row.conditional_fraction
            d.plot([0,percent],[y,y],color=color,alpha=.45,lw=1.1)
            d.plot(percent,y,marker=marker,color=color,ms=4)
            d.annotate(f'{percent:.2f}% ({int(row.n_discordant):,}/{int(row.n):,})',
                       (percent,y),xytext=(5,0),textcoords='offset points',va='center',fontsize=7)
    d.set(yticks=[0,1],yticklabels=['Both singles pass\nDouble fails','≥1 single fails\nDouble passes'],
          ylim=(1.56,-.75),xlabel='Unexpected outcome (%)',xlim=(0,28),xticks=[0,5,10,15,20,25])
    d.legend(handles=[Line2D([],[],marker=m,ls='',ms=4,color=co,label=label)
                      for m,co,label in [('o',INK,'All assays'),('s',COL['Activity'],'GFP')]],
             loc='upper right',frameon=False)
    fig.text(.11,.025,'Prediction gap = predicted minus observed functional fraction. pp, percentage points.',
             fontsize=7,color='#555555')
    for ext in ['pdf','svg','png']:
        metadata = {'CreationDate':None,'ModDate':None} if ext=='pdf' else ({'Date':None} if ext=='svg' else {})
        fig.savefig(output/f'{NAME}.{ext}',dpi=300,bbox_inches='tight',pad_inches=.13,metadata=metadata)
    plt.close(fig)
    if previews is not None:
        previews.mkdir(parents=True,exist_ok=True)
        with Image.open(output/f'{NAME}.png') as image:
            image.thumbnail((1250,1250),Image.Resampling.LANCZOS)
            image.save(previews/f'{NAME}.png')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tables',type=Path,default=SUP)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'figures/main')
    parser.add_argument('--previews',type=Path)
    args = parser.parse_args()
    render(args.tables,args.output_dir,args.previews)
