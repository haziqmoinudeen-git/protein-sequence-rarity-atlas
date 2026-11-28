"""Render the replacement Figure 6 panel and directional-bias supplement."""
import shutil

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
import numpy as np

from analyze import ROOT, read
from plot import (apply_style, overview, gfp_panel, matched, panel, slopes_panel, save,
                  INK, BLUE, GREY, LIGHT, PUBLICATION_WIDTH)

ALL = 'all'
SHORT = 'fixed_3_6'
LONG = 'fixed_3_10'
TEAL = '#698789'
STYLES = [(ALL, GREY, '--', 'o', 'All eligible'),
          (SHORT, BLUE, '-', 's', 'Fixed 3–6 (8)'),
          (LONG, INK, ':', 'D', 'Fixed 3–10 (4)')]


def primary(table):
    return read(table).query("design=='design_aware' and minimum==100 and neutral_band==.01")


def direction_lines(ax, data, kinds):
    for cohort,color,style,marker,label in kinds:
        g = data[data.cohort.eq(cohort)]
        resolved = g.unresolved.eq(0)
        ax.plot(g.depth,g.bias.where(resolved),ls=style,marker=marker,ms=3,color=color,lw=.9,label=label)
        if (~resolved).any():
            h = g[~resolved]
            ax.vlines(h.depth,h.bias_low,h.bias_high,color=color,lw=1)
            ax.scatter(h.depth,h.bias,marker='o',facecolors='white',edgecolors=color,s=13,zorder=3)
    ax.axhline(0,color=LIGHT,lw=.65,zorder=0)
    ax.set_ylim(-1.08,1.08)
    ax.set_yticks([-1,0,1])


def signed(main, data):
    panel(main,'d','Depth-dependent restrictive bias')
    main.set_axis_off()
    grids = main.get_subplotspec().subgridspec(3,1,height_ratios=[.12,1,1],hspace=.24)
    for i,(metric, title) in enumerate([('cumulative','Cumulative'),('marginal','Marginal')]):
        ax = main.figure.add_subplot(grids[i+1])
        direction_lines(ax,data[data.metric.eq(metric)],STYLES)
        ax.text(.035,.83,title,transform=ax.transAxes,fontsize=7)
        ax.set(xlim=(1.7,10.35),xticks=range(2,11))
        ax.set_yticks([-1,0,1], labels=['−1 compensatory','0 balanced','+1 restrictive'])
        ax.tick_params(axis='y',labelsize=6.5,pad=2)
        if i==0:
            ax.tick_params(axis='x',labelbottom=False,length=0)
        else:
            ax.set_xlabel('Amino-acid substitutions')
    labels = ['All eligible assays','Fixed cohort (n = 8)','Fixed cohort (n = 4)']
    handles = [Line2D([],[],ls=style,marker=marker,color=color,ms=3,lw=.9,label=label)
               for (_,color,style,marker,_),label in zip(STYLES,labels)]
    main.legend(handles=handles,loc='upper center',bbox_to_anchor=(.5,1.035),
                ncol=3,frameon=False,handlelength=1.1,handletextpad=.3,columnspacing=.65,fontsize=6.2)


def stacked(ax, data):
    panel(ax,'d','Cumulative departure proportions')
    categories = [('compensatory',INK),('neutral',LIGHT),('restrictive',BLUE),('unresolved','white')]
    for key,offset,width in [(ALL,-.2,.37),(SHORT,.2,.37)]:
        g = data[data.cohort.eq(key)&data.metric.eq('cumulative')]
        bottom = np.zeros(len(g))
        for column,color in categories:
            fraction = g[column]/g.n_assays
            ax.bar(g.depth+offset,fraction,width=width,bottom=bottom,color=color,
                   alpha=.55 if key==ALL else 1,edgecolor='white',lw=.45,label=column.capitalize())
            bottom += fraction
        for x,n in zip(g.depth+offset,g.n_assays):
            ax.text(x,1.025,str(n),ha='center',va='bottom',fontsize=6.5)
    ax.set(xlim=(1.5,10.55),ylim=(0,1.31),xticks=range(2,11),
           xlabel='Amino-acid substitutions',ylabel='Fraction of assays')
    ax.set_yticks(np.linspace(0,1,6))
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.text(.02,.985,'Light bars: all eligible   Dark bars: fixed 3–6',ha='left',va='top',
            transform=ax.transAxes,fontsize=6.7)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=color,label=label.capitalize()) for label,color in categories[:3]],
              loc='upper left',bbox_to_anchor=(.0,.94),ncol=3,frameon=False,
              fontsize=6.2,handlelength=.85,columnspacing=.55,handletextpad=.35)


def medians(ax, data, obs):
    panel(ax,'d','Cumulative additional rarity')
    g = data[data.metric.eq('cumulative')&data.cohort.eq(ALL)]
    ax.axhline(0,color=LIGHT,lw=.7)
    rng = np.random.default_rng(19)
    ax.scatter(obs.depth+rng.uniform(-.16,.16,len(obs)),obs.value,color=GREY,s=6,alpha=.65,zorder=2)
    ax.errorbar(g.depth,g.median_finite,
                yerr=[g.median_finite-g.median_ci_low,g.median_ci_high-g.median_finite],
                fmt='o--',color=INK,lw=.9,ms=3,capsize=1.8,label='All eligible median')
    h = data[data.metric.eq('cumulative')&data.cohort.eq(SHORT)]
    ax.plot(h.depth,h.median_finite,'s-',color=BLUE,lw=1.1,ms=3,label='Fixed 3–6 median')
    ax.set(xticks=range(2,11),xlabel='Amino-acid substitutions',
           ylabel=r'Additional $log_{10}$ rarity')
    ax.legend(loc='upper left',frameon=False,fontsize=6.5)


def supplement(data):
    fig, axes = plt.subplots(2,1,sharex=True,figsize=(7.2,5.1))
    fig.subplots_adjust(left=.11,right=.965,bottom=.15,top=.86,hspace=.45)
    for ax,metric in zip(axes,('cumulative','marginal')):
        g = data[data.metric.eq(metric)]
        direction_lines(ax,g,STYLES+[
            ('fixed_3_4','#94959F','-.','^','Fixed 3–4 (9)'),
            ('fixed_3_8',TEAL,'-.','v','Fixed 3–8 (5)')])
        ax.set_title(metric.capitalize(),loc='left',pad=8)
        ax.set_ylim(-1.08,1.40)
        ax.set_ylabel('Signed bias')
        all_rows = g[g.cohort.eq(ALL)]
        for x,n in zip(all_rows.depth,all_rows.n_assays):
            ax.text(x,1.14,str(n),ha='center',fontsize=6.4,clip_on=False)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,ncol=5,loc='upper center',bbox_to_anchor=(.53,.985),frameon=False)
    axes[1].set(xticks=range(2,20),xlabel='Amino-acid substitutions')
    fig.text(.5,.04,'Numbers above panels give all-eligible assay counts. Open markers and bars show unresolved sign ranges.',
             ha='center',fontsize=7)
    save(fig,ROOT/'Supplementary_Figures/Directional_bias_trajectories')


def main():
    apply_style()
    overall = read('S13_Multisubstitution_overall').query("scope == 'All'")
    depth = read('S13_Multisubstitution_depth')
    pairs = read('S13_Multisubstitution_matches').query('minimum_records == 100 and depth_from in [2,3,4]')
    summary = read('S13_Multisubstitution_match_summary').query("scope == 'All' and minimum_records == 100").set_index('depth_from')
    data = primary('Direction_depth_summary')
    visible = data[data.depth.le(10)]
    obs = primary('Direction_observations').query("metric=='cumulative' and depth<=10")
    for layout in ('D1','D2','D3'):
        fig, ((a,b),(c,d)) = plt.subplots(2,2,figsize=(PUBLICATION_WIDTH,6.35))
        fig.subplots_adjust(left=.15,right=.962,bottom=.105,top=.927,wspace=.43,hspace=.64)
        overview(a,overall)
        gfp_panel(b,depth)
        matched(c,pairs,summary)
        if layout=='D1':
            stacked(d,visible)
        elif layout=='D2':
            signed(d,visible)
        else:
            medians(d,visible,obs)
        save(fig,ROOT/f'Alternative_Layouts/Fig6_{layout}_Direction')
    for ext in ('png','pdf','svg'):
        shutil.copyfile(ROOT/f'Alternative_Layouts/Fig6_D2_Direction.{ext}',ROOT/f'Fig6_Final.{ext}')
    fig, ax = plt.subplots(figsize=(4.55,3.5))
    fig.subplots_adjust(left=.27,right=.96,bottom=.16,top=.87)
    slopes_panel(ax,read('Primary_slopes'),'D3')
    save(fig,ROOT/'Supplementary_Figures/Protein_slope_forest')
    supplement(data)


if __name__=='__main__':
    main()
