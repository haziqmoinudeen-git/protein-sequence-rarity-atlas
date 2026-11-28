"""Render all three full Figure 6 layouts and the new supplements."""
from pathlib import Path
import sys
import shutil

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, MultipleLocator
import numpy as np

from analyze import ROOT, GFP, GCN, read, name


from generate_figure6 import apply_style, INK, GREY

BLUE = '#4477AA'
LIGHT = '#C6CBD0'
PHENOTYPES = {'Activity': BLUE, 'Binding': '#808C96', 'Fitness': '#555A60'}
PUBLICATION_WIDTH = 7.2


def panel(ax, letter, title):
    ax.set_title(title, loc='left', pad=10)
    ax.text(-.105, 1.045, letter, transform=ax.transAxes,
            fontsize=10, fontweight='bold', va='bottom')


def save(fig, base):
    for ext in ('png','pdf','svg'):
        meta = {'CreationDate':None,'ModDate':None} if ext=='pdf' else {'Date':None} if ext=='svg' else {}
        fig.savefig(base.with_suffix('.'+ext), dpi=300, metadata=meta)
    plt.close(fig)


def overview(a, overall):
    panel(a,'a','Overall functional retention')
    for i, row in enumerate(overall.itertuples()):
        values = np.array([row.observed,row.mean_predicted])*100
        a.plot(values,[i,i],color=GREY,lw=1)
        for j,(color,marker) in enumerate([(INK,'o'),(BLUE,'s')]):
            left = values[j] == min(values)
            a.plot(values[j],i,marker,color=color,ms=4)
            a.annotate(f'{values[j]:.2f}%',(values[j],i),xytext=(-4 if left else 4,6),
                       textcoords='offset points',ha='right' if left else 'left',fontsize=7,color=color)
    pooled = overall.iloc[0]
    a.text(.02,.04,f'{pooled.n_assays} assays · {pooled.n:,} records',transform=a.transAxes,fontsize=7)
    a.set(yticks=range(3), yticklabels=['Record-weighted','Assay-weighted','Protein-weighted'],
          ylim=(2.85,-.55), xlim=(10,85), xticks=[20,40,60,80], xlabel='Functional retention (%)')
    a.tick_params(axis='y',length=0)
    a.spines['left'].set_visible(False)


def gfp_panel(b, depth):
    panel(b,'b','avGFP retention by depth')
    g = depth.query('assay_id == @GFP and n >= 25')
    for field,band,color,style,marker,label in [
        ('observed','observed',INK,'-','o','Observed'),
        ('mean_predicted','predicted',BLUE,'--','s','Position-factorised prediction')]:
        b.fill_between(g.depth.to_numpy(),100*g[f'delete_site_{band}_min'].to_numpy(),
                       100*g[f'delete_site_{band}_max'].to_numpy(),color=color,alpha=.15,lw=0)
        b.plot(g.depth,100*g[field],color=color,ls=style,marker=marker,ms=3.3,lw=1.1,label=label)
    highlight = g.loc[g.depth.eq(10)].iloc[0]
    b.annotate(f'{highlight.predicted_to_observed:.0f}-fold overprediction\n'
               f'{highlight.n_functional} of {highlight.n} retained',
               xy=(10,100*highlight.mean_predicted),xytext=(9.7,57),
               ha='center',fontsize=7,color=INK,
               arrowprops={'arrowstyle':'-','lw':.6,'color':GREY})
    b.set(xlabel='Amino-acid substitutions',ylabel='Functional retention (%)',
          xticks=range(2,int(g.depth.max())+1),ylim=(-2,104),yticks=[0,25,50,75,100])
    b.legend(loc='upper right',frameon=False)


def matched(c, pairs, summary):
    panel(c,'c','Changes within matched assays')
    c.axhline(0,color=GREY,lw=.7,ls='--')
    labels = []
    rng = np.random.default_rng(19)
    for x,start in enumerate((2,3,4)):
        selected = pairs[pairs.depth_from.eq(start)].sort_values('assay_id')
        row = summary.loc[start]
        labels.append(f'{start}→{start+1}\n(n = {len(selected)})')
        for dx, assay in zip(rng.uniform(-.18,.10,len(selected)),selected.itertuples()):
            c.scatter(x+dx,assay.change_pp,s=20 if assay.assay_id==GFP else 15,
                      color=PHENOTYPES[assay.assay_category],
                      edgecolor=INK if assay.assay_id==GFP else 'none',linewidth=.7,zorder=3)
        m = row.mean_protein_change_pp
        c.errorbar(x+.23,m,yerr=[[m-row.ci_lower],[row.ci_upper-m]],
                   fmt='D',ms=3,color=INK,lw=.8,capsize=2,zorder=4)
    c.set(xlim=(-.47,2.52),xticks=[0,1,2],xticklabels=labels,ylim=(-35,39),
          xlabel='Matched change in substitution depth',
          ylabel='Change in predicted − observed\nretention (percentage points)')
    handles = [Line2D([],[],marker='o',ls='',ms=3.5,color=color,label=label)
               for label,color in PHENOTYPES.items() if label in set(pairs.assay_category)]
    handles.append(Line2D([],[],marker='D',ls='',ms=3.5,color=INK,label='Protein mean'))
    c.legend(handles=handles,loc='upper right',ncol=2,frameon=False,handletextpad=.3,columnspacing=.65)


def slopes_panel(d, slopes, layout):
    panel(d,'d','Accumulation of additional rarity')
    d.axvline(0,color=GREY,lw=.75,ls='--',zorder=1)
    slopes = slopes.sort_values('slope')
    colors = [BLUE if v>0 else INK for v in slopes.slope]
    signs = f'{sum(slopes.slope.lt(0))} compensatory  ·  {sum(slopes.slope.gt(0))} restrictive'
    d.text(.5,.98,signs,transform=d.transAxes,ha='center',va='top',fontsize=7)
    d.set_xlabel(r'Additional $\log_{10}$ rarity per substitution')
    if layout=='D3':
        y = np.arange(len(slopes))
        for i,(row,color) in enumerate(zip(slopes.itertuples(),colors)):
            d.errorbar(row.slope,i,xerr=[[row.slope-row.ci_low],[row.ci_high-row.slope]],
                       fmt='o',color=color,ms=3.5,lw=.85,capsize=2)
        d.set(yticks=y,yticklabels=slopes.label,ylim=(-.55,len(y)+.85),xlim=(-.19,.47))
        d.tick_params(axis='y',length=0,pad=2)
        d.spines['left'].set_visible(False)
        d.text(.98,.14,f'Median  {slopes.slope.median():+.3f}',transform=d.transAxes,
               ha='right',fontsize=7,color=INK)
        return
    # Fixed grid with zero as an edge. Points remain at their exact estimates.
    width = .05
    bins = np.floor(slopes.slope/width).astype(int)
    edges = np.arange(bins.min(), bins.max()+2)*width
    nmax = bins.value_counts().max()
    if layout=='D1':
        heights = bins.groupby(bins).cumcount()+1
        centers = (bins+.5)*width
        d.scatter(centers,heights,c=colors,s=25,zorder=3)
        for row,height,center in zip(slopes.itertuples(),heights,centers):
            if row.label in {'avGFP','CreiLOV'}:
                d.annotate(row.label,(center,height),xytext=(0,10),ha='center',
                           textcoords='offset points',fontsize=7,color=BLUE)
        d.set_ylim(0,nmax+1.05)
    else:
        for index,left in enumerate(edges[:-1]):
            count = sum(bins.eq(index+bins.min()))
            d.bar(left,count,width=width,align='edge',color=BLUE if left>=0 else INK,alpha=.55,
                  edgecolor='white',linewidth=.8)
        d.scatter(slopes.slope,np.full(len(slopes),-.13),c=colors,marker='|',s=23,clip_on=False)
        d.set_ylim(-.26,nmax+1.05)
    d.set(xlim=(edges[0]-.025,edges[-1]+.025),ylabel='Number of assays')
    d.yaxis.set_major_locator(MaxNLocator(integer=True))
    d.xaxis.set_major_locator(MultipleLocator(.10))


def doubles():
    fig, ax = plt.subplots(figsize=(5.2,2.65))
    fig.subplots_adjust(left=.29,right=.96,bottom=.24,top=.83)
    ax.set_title('Double-mutant outcomes',loc='left')
    data = read('S13_Multisubstitution_double_summary')
    for i,both in enumerate([True,False]):
        for j,(scope,color,marker) in enumerate([('All',INK,'o'),('GFP',BLUE,'s')]):
            row = data[data.scope.eq(scope)&data.both_singles_pass.eq(both)].iloc[0]
            y = i + (j-.5)*.32
            p = 100*row.conditional_fraction
            ax.plot([0,p],[y,y],color=color,alpha=.45,lw=1.1)
            ax.plot(p,y,marker,color=color,ms=4)
            ax.annotate(f'{p:.2f}% ({row.n_discordant:,}/{row.n:,})',(p,y),xytext=(5,0),
                        textcoords='offset points',va='center',fontsize=7)
    ax.set(yticks=[0,1],yticklabels=['Both singles pass\nDouble fails','≥1 single fails\nDouble passes'],
           ylim=(1.56,-.75),xlabel='Unexpected outcome (%)',xlim=(0,26),xticks=[0,5,10,15,20,25])
    ax.legend(handles=[Line2D([],[],marker=m,ls='',ms=4,color=co,label=label)
                       for m,co,label in [('o',INK,'All assays'),('s',BLUE,'avGFP')]],
              loc='upper right',frameon=False)
    save(fig,ROOT/'Supplementary_Figures/Double_mutant_outcomes')


def trajectories(depth, slopes):
    fig, axes = plt.subplots(3,3,figsize=(7.2,6.4))
    fig.subplots_adjust(left=.095,right=.975,bottom=.11,top=.94,wspace=.38,hspace=.53)
    for ax,(assay,g) in zip(axes.flat,depth.groupby('assay_id')):
        row = slopes[slopes.assay_id.eq(assay)].iloc[0]
        ax.set_title(name(assay),loc='left')
        ax.axhline(0,color=GREY,lw=.6)
        for included,s in g.groupby('primary_fit_depth'):
            ax.plot(s.depth,s.delta_r,'o-',color=INK if included else GREY,lw=.8,ms=3)
        z = g[g.n_functional.eq(0)]
        ax.scatter(z.depth,z.zero_lower_delta95,marker='^',facecolors='none',edgecolors=INK,s=21)
        x = g.loc[g.primary_fit_depth,'depth'].to_numpy()
        ax.plot(x,row.intercept+row.slope*x,'--',color=BLUE,lw=.9)
        ax.plot(x,row.count_intercept+row.count_slope*x,':',color=BLUE,lw=.9)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5,integer=True))
    fig.supxlabel('Amino-acid substitutions',y=.062,fontsize=8)
    fig.supylabel(r'Additional $\log_{10}$ rarity',x=.022,fontsize=8)
    handles = [
        Line2D([],[],marker='o',ls='',color=INK,ms=3,label='Measured'),
        Line2D([],[],marker='^',ls='',color=INK,markerfacecolor='none',ms=4,label='Zero-pass lower bound'),
        Line2D([],[],ls='--',color=BLUE,label='Finite-depth fit'),
        Line2D([],[],ls=':',color=BLUE,label='Count fit'),
        Line2D([],[],marker='o',ls='-',color=GREY,ms=3,label='Separate Gcn4 library block'),
    ]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.009),
               ncol=5,frameon=False,columnspacing=1.1,handlelength=1.3)
    save(fig,ROOT/'Supplementary_Figures/Additional_rarity_trajectories')


def main():
    apply_style()
    overall = read('S13_Multisubstitution_overall').query("scope == 'All'")
    depth = read('S13_Multisubstitution_depth')
    pairs = read('S13_Multisubstitution_matches').query('minimum_records == 100 and depth_from in [2,3,4]')
    summary = read('S13_Multisubstitution_match_summary').query("scope == 'All' and minimum_records == 100").set_index('depth_from')
    slopes = read('Primary_slopes')
    for layout in ('D1','D2','D3'):
        fig, ((a,b),(c,d)) = plt.subplots(2,2,figsize=(PUBLICATION_WIDTH,6.35))
        fig.subplots_adjust(left=.15,right=.962,bottom=.105,top=.927,wspace=.43,hspace=.64)
        overview(a,overall)
        gfp_panel(b,depth)
        matched(c,pairs,summary)
        slopes_panel(d,slopes,layout)
        save(fig,ROOT/f'Alternative_Layouts/Fig6_{layout}')
    doubles()
    trajectories(read('Nine_landscape_depths'),slopes)
    if len(sys.argv)>1:
        for ext in ('png','pdf','svg'):
            shutil.copyfile(ROOT/f'Alternative_Layouts/Fig6_{sys.argv[1]}.{ext}',
                            ROOT/f'Fig6_Final.{ext}')


if __name__=='__main__':
    main()
