"""Render Figure 7 and diagnostic plates from frozen ProteinGym tables."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator, ScalarFormatter

P=Path(__file__).resolve().parents[2]/'Figure_7'
S=P.parent/'data/figure_inputs/figure_06'
OUTPUT=P.parent
D=pd.read_csv(S/'S16_Analysis_Rows.csv').query('natural and is_selected_representative')
F=pd.read_csv(S/'S16_Primary_Scaling.csv').set_index('phenotype')
C=pd.read_csv(S/'S16_Density_Compensation_Contrasts.csv')
V=pd.read_csv(S/'S16_Predicted_Curves.csv')
PALETTE={'Stability':'#007e76','Activity':'#30659e','Binding':'#a35184',
         'Fitness':'#bc642c','Expression':'#7565a7','All':'#26313d'}
KEYS=list(PALETTE)[:5]
LABELS={'All':'All phenotypes','Activity':'Catalytic activity','Binding':'Molecular binding',
        'Fitness':'Fitness','Stability':'ProteinGym stability','Expression':'Expression / abundance'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.5,'axes.spines.top':False,
                     'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none',
                     'axes.titleweight':'bold','text.color':'#25313e','axes.labelcolor':'#25313e'})

def save(fig,folder,name):
    destination=(OUTPUT/P.name/folder).resolve()
    destination.mkdir(parents=True,exist_ok=True)
    for ext in ['png','pdf','svg']:
        fig.savefig(destination/f'{name}.{ext}',dpi=350 if ext=='png' else 180,facecolor='white')
    plt.close(fig)

def title(ax,i,text):
    ax.set_title(f'{i}   {text}',loc='left',fontsize=11,pad=8)

def norm_length(ax,ticks):
    ax.set_xscale('log')
    ax.set_xticks(ticks)
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.set_xlabel('Experimentally assayed region length (aa)')

def total(ax,terms):
    for k in terms:
        q=D[D.assay_category.eq(k)]
        v=V[V.phenotype.eq(k)]
        c=PALETTE[k]
        ax.scatter(q.length_region,q.R_region,s=15,color=c,alpha=.49,edgecolor='none',label=LABELS[k],rasterized=True)
        ax.plot(v.length,v.R,c=c,lw=2)
        ax.fill_between(v.length,v.lo,v.hi,color=c,alpha=.1,lw=0)
    ref=C.query('phenotype=="Stability" and contrast=="Median–Q3"').iloc[0].R0
    ax.axhline(ref,c='#78838f',lw=1,ls='--',label='Constant-density reference')
    ax.set(ylabel='Estimated rarity, R (log₁₀ units)',yscale='symlog',ylim=(-1, None))
    norm_length(ax,[40,60,100,170] if len(terms)==1 else [20,50,100,300,1000])
    ax.legend(loc='upper left',fontsize=7.1,frameon=False,ncol=1 if len(terms)==1 else 2)

def compensation(ax):
    d=D[D.assay_category.eq('Stability')]
    s=C.query('phenotype=="Stability" and contrast=="Median–Q3"').iloc[0]
    v=V[V.phenotype.eq('Stability')]
    use=v[v.length.between(d.length_region.quantile(.05),d.length_region.quantile(.95))]
    x=np.unique(np.r_[use.length,s.L0,s.L1])
    x.sort()
    f=F.loc['Stability']
    e=20*10**(-(f.a*x**f.beta)/x)
    required=20*10**(-s.R0/x)
    ax.scatter(d.length_region,20*10**(-d.R_region/d.length_region),c=PALETTE['Stability'],s=17,
               alpha=.27,edgecolor='none',label='ProteinGym estimates')
    ax.plot(x,e,c=PALETTE['Stability'],lw=2,label='Fitted effective alphabet')
    ax.plot(x,required,c='#536375',lw=1.55,ls='--',label='Required for constant density')
    ax.axvline(s.L0,c='#aab4bf',lw=.7,ls=':')
    ax.vlines(s.L1,s.estimated_alphabet,s.required_alphabet,color='#25313e',lw=2)
    ax.annotate(f'{s.estimated_alphabet:.1f} vs {s.required_alphabet:.1f}\nat {s.L1:g} aa',
                (s.L1,(s.estimated_alphabet+s.required_alphabet)/2),xytext=(13,18),textcoords='offset points',
                fontsize=8,bbox={'facecolor':'white','edgecolor':'none','alpha':.85})
    ax.set(xlabel='Assayed region length (aa)',ylabel='Effective amino acid alphabet',xlim=(35,85))
    ax.legend(loc='lower right',frameon=False,fontsize=7.6)

def density(ax):
    d=C[C.contrast.eq('IQR')].set_index('phenotype').loc[KEYS]
    for j,(key,r) in enumerate(d.iterrows()):
        ax.errorbar(r.log_relative_density,j,xerr=[[r.delta_hi-r.delta_R],[r.delta_R-r.delta_lo]],
                    color=PALETTE[key],marker='o',capsize=3,lw=1.5)
    ax.axvline(0,c='#78838f',lw=.8,ls='--')
    ax.set(yticks=range(5),yticklabels=[f'{LABELS[k]}   {r.L0:g} → {r.L1:g} aa' for k,r in d.iterrows()],
           xlabel=r'Change in $\log_{10}$ relative density',ylim=(4.55,-.55))
    ax.tick_params(axis='y',length=0,labelsize=8)
    r=d.loc['Stability']
    ax.annotate(f'{r.log_relative_density:.2f} orders', (r.log_relative_density,0),
                xytext=(-13,8),textcoords='offset points',ha='right',fontsize=8)


def forest(ax,table=F):
    for j,k in enumerate(['All',*KEYS]):
        r=table.loc[k]
        ax.errorbar(r.beta,j,xerr=[[r.beta-r.lo],[r.hi-r.beta]],color=PALETTE[k],
                    marker='D' if k=='All' else 'o',capsize=3,lw=1.5)
    ax.axvline(0,c='#78838f',lw=.8,ls='--')
    ax.axvline(1,c='#78838f',lw=.8,ls=':')
    ax.set(yticks=range(6),yticklabels=[f'{LABELS[k]} ({table.loc[k].n_proteins})' for k in ['All',*KEYS]],
           xlabel='Total rarity scaling exponent βₗ (95% bootstrap CI)',ylim=(5.55,-.55),xlim=(-.14,2.28))
    ax.tick_params(axis='y',length=0)
    ax.text(.04,.97,'0 · constant density',transform=ax.transAxes,va='top',fontsize=7)
    ax.text(.48,.97,'1 · proportional rarity',transform=ax.transAxes,va='top',fontsize=7)

def abundance(ax):
    r=C.query('phenotype=="Stability" and contrast=="IQR"').iloc[0]
    entries=[('Total sequence space',r.delta_log_total,'#687c8f'),
             ('Estimated phenotype-retaining space',r.delta_log_functional,PALETTE['Stability']),
             ('Relative phenotype-retaining density',r.log_relative_density,'#ad5a41')]
    for i,(label,value,color) in enumerate(entries):
        ax.barh(i,value,color=color,height=.42)
        ax.text(value+(.5 if value>0 else -.5),i,f'{value:+.2f}',ha='left' if value>0 else 'right',va='center')
    ax.set(yticks=range(3),yticklabels=[a[0] for a in entries],ylim=(2.65,-.65),xlim=(-8,22),
           xlabel=f'Change in log₁₀ scale ({r.L0:g} → {r.L1:g} residues)')
    ax.axvline(0,c='#78838f',lw=.8)

def scatter_panel(ax, key, letter, common_length):
    data = D[D.assay_category.eq(key)]
    curve = V[V.phenotype.eq(key)]
    fit = F.loc[key]
    color = PALETTE[key]
    positive = data[data.R_region.gt(0)]
    zero = data[data.R_region.eq(0)]
    ax.set_xscale('log')
    ax.set_yscale('symlog', linthresh=1)
    ax.set_ylim(-.28, 930)
    ax.set_yticks([0, 1, 10, 100], labels=['0', '1', '10', '100'])
    ax.axhline(0, color='#d1d6da', lw=.6)
    ax.fill_between(curve.length, curve.lo, curve.hi, color=color, alpha=.17, lw=0)
    ax.plot(curve.length, curve.R, color=color, lw=1.35)
    ax.scatter(positive.length_region, positive.R_region, s=12, color=color,
               alpha=.62, edgecolors='none', zorder=3)
    ax.scatter(zero.length_region, zero.R_region, s=21, facecolors='white',
               edgecolors=color, marker='v', lw=.9, zorder=4)
    ticks = {'Stability':[40, 80, 160], 'Activity':[20, 100, 1000],
             'Binding':[40, 100, 300], 'Fitness':[10, 100, 1000],
             'Expression':[30, 100, 400]}
    ax.set_xticks([10, 100, 1000] if common_length else ticks[key])
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_locator(NullLocator())
    if common_length:
        ax.set_xlim(5, 1550)
    headings = {'Stability':'Structural\nstability', 'Activity':'Catalytic\nactivity',
                'Binding':'Molecular\nbinding', 'Fitness':'Fitness\n ',
                'Expression':'Expression /\nabundance'}
    ax.set_title(f'{letter}  {headings[key]}', loc='left', fontsize=9, pad=12)
    ax.text(0,1.015,fr'$n$ = {len(data)}  ·  $\beta_l$ = {fit.beta:.3f}',
            transform=ax.transAxes,va='bottom',fontsize=8)
    ax.tick_params(length=2.5)


def summary_panel(ax, exponent):
    cohorts = ['All', *KEYS] if exponent else KEYS
    labels = {'All':'Pooled', 'Stability':'Stability', 'Activity':'Activity',
              'Binding':'Binding', 'Fitness':'Fitness', 'Expression':'Expression'}
    density_rows = C[C.contrast.eq('IQR')].set_index('phenotype')
    xmin, xmax = (-.1, 2.2) if exponent else (-164, 5)
    # The text column is outside the quantitative axis.
    for j, key in enumerate(cohorts):
        row = F.loc[key] if exponent else density_rows.loc[key]
        if exponent:
            value, lo, hi = row.beta, row.lo, row.hi
            annotation = f'{value:.3f} [{lo:.3f}, {hi:.3f}]'
        else:
            value, lo, hi = row.log_relative_density, -row.delta_hi, -row.delta_lo
            annotation = f'{value:.2f}'
        ax.errorbar(value, j, xerr=[[value-lo], [hi-value]], color=PALETTE[key],
                    fmt='D' if key=='All' else 'o', ms=3.8, capsize=2.4, lw=1)
        ax.text(1.04, j, annotation, transform=ax.get_yaxis_transform(),
                va='center', fontsize=8)
    ax.axvline(0, color='#737e88', lw=.8, ls='--')
    if exponent:
        ax.axvline(1, color='#737e88', lw=.8, ls=':')
    ax.set(xlim=(xmin,xmax), ylim=(len(cohorts)-.48,-.52), yticks=range(len(cohorts)),
           yticklabels=[labels[key] if exponent else
                        f"{labels[key]}\n{density_rows.loc[key].L0:g}–{density_rows.loc[key].L1:g} aa"
                        for key in cohorts],
           xticks=[0,1,2] if exponent else [-150,-100,-50,0],
           xlabel=r'Length exponent $\beta_l$' if exponent else r'Change in $\log_{10}$ relative density')
    ax.tick_params(axis='y', length=0)
    ax.set_title('G  Scaling exponents' if exponent else 'F  Density change over length IQR',
                 fontsize=9, loc='left', pad=8)


def publication_layouts():
    with plt.rc_context({'font.family':'sans-serif',
                         'font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
                         'font.size':8, 'svg.fonttype':'path',
                         'axes.linewidth':.65, 'axes.edgecolor':'#6b747b'}):
        for layout in 'ABC':
            compact = layout == 'C'
            fig = plt.figure(figsize=(7.5, 7.1 if compact else 4.85))
            bottom, top = (.385, .904) if compact else (.49, .88)
            scatter = fig.add_gridspec(2 if compact else 1, 6 if compact else 5,
                                       left=.11, right=.979, bottom=bottom, top=top,
                                       wspace=.52 if compact else .45, hspace=.76,
                                       width_ratios=[1.55, 1, 1, 1, 1] if layout=='B' else None)
            for j, key in enumerate(KEYS):
                if compact and j >= 3:
                    slot = scatter[1,(j-3)*3:(j-2)*3]
                else:
                    slot = scatter[0,j*2:j*2+2] if compact else scatter[0,j]
                ax = fig.add_subplot(slot)
                scatter_panel(ax, key, 'ABCDE'[j], common_length=layout=='A')
                if j not in ([0,3] if compact else [0]):
                    ax.tick_params(labelleft=False)
            fig.text(.023, (bottom+top)/2, 'Estimated rarity, R', rotation=90,
                     ha='center', va='center', fontsize=9)
            fig.text(.545, bottom-(.055 if compact else .075),
                     'Experimentally assayed region length (aa)', ha='center', fontsize=9)
            lower_bottom = .078 if compact else .117
            lower_height = .165 if compact else .20
            summary_panel(fig.add_axes([.145, lower_bottom, .28, lower_height]), False)
            summary_panel(fig.add_axes([.625, lower_bottom, .19, lower_height]), True)
            name = 'Fig7_Final_ProteinGym_Length_Scaling'
            folder = 'Recommended' if compact else 'Alternative_Layouts'
            save(fig, folder, name if compact else f'{name}_Layout_{layout}')


def main():
    publication_layouts()
    fig, ax = plt.subplots(figsize=(7.5, 4.3), layout='constrained')
    compensation(ax)
    save(fig, '../04_SUPPLEMENTARY_FIGURES', 'S15_Fig_Effective_Alphabet_Compensation')

    fig=plt.figure(figsize=(12.5,10),layout='constrained')
    g=fig.add_gridspec(3,2,height_ratios=[1,1,1])
    a=[fig.add_subplot(g[i//2,i%2]) for i in range(4)]
    title(a[0],'A','Reference-specific stability rarity'); total(a[0],['Stability'])
    title(a[1],'B','Measured tolerance · stability')
    d=D[D.assay_category.eq('Stability')]
    a[1].scatter(d.length_region,d.site_mean,c=PALETTE['Stability'],alpha=.62,s=18)
    x=np.geomspace(d.length_region.min(),d.length_region.max(),100)
    b,z=np.polyfit(np.log2(d.length_region),d.site_mean,1)
    a[1].plot(x,b*np.log2(x)+z,c=PALETTE['Stability'])
    norm_length(a[1],[40,60,100,170]); a[1].set_ylabel('Mean site-level passing fraction')
    title(a[2],'C','Required compensation for constant density'); compensation(a[2])
    title(a[3],'D','Scaling exponents across phenotypes'); forest(a[3])
    a=fig.add_subplot(g[2,:])
    title(a,'E','Estimated functional abundance rises as density falls'); abundance(a)
    save(fig,'../04_SUPPLEMENTARY_FIGURES','S16_Fig_Stability_and_Sequence_Space')

    fig,ax=plt.subplots(2,3,figsize=(13,8),layout='constrained')
    for i,(y,lab) in enumerate([('R_region','Regional rarity'),('mean_r','R per residue'),
                               ('site_mean','Measured mean site tolerance'),
                               ('region_position_coverage','Regional positional coverage'),
                               ('full_position_coverage','Full-reference positional coverage')]):
        a=ax.flat[i]
        title(a,'ABCDE'[i],lab)
        for k in KEYS:
            q=D[D.assay_category.eq(k)].copy()
            q['mean_r']=q.R_region/q.length_region
            a.scatter(q.length_region,q[y],s=14,c=PALETTE[k],alpha=.65,label=LABELS[k])
        norm_length(a,[20,50,100,300,1000]);a.set_ylabel(lab)
    ax.flat[-1].set_axis_off()
    ax.flat[-1].legend(*ax.flat[0].get_legend_handles_labels(),loc='center',frameon=False)
    save(fig,'Supplementary_Figures','S16_Raw_Length_Coverage_and_Tolerance')

    fig,a=plt.subplots(1,2,figsize=(13,5.3),layout='constrained')
    sens=pd.read_csv(S/'S16_Sensitivity_Scaling.csv')
    sel=['Natural primary','Original representatives','Natural full estimator','Full-length natural',
         'High coverage natural','Natural domains','All natural assays','Complete sites only']
    for j,key in enumerate(['All','Stability']):
        z=sens[sens.phenotype.eq(key)].set_index('cohort')
        z=z.loc[[v for v in sel if v in z.index]]
        title(a[j],'AB'[j],LABELS[key])
        for i,(label,r) in enumerate(z.iterrows()):
            a[j].errorbar(r.beta,i,xerr=[[r.beta-r.lo],[r.hi-r.beta]],fmt='o',color=PALETTE[key],capsize=3)
        a[j].set(yticks=range(len(z)),yticklabels=[f'{name} ({r.n_proteins})' for name,r in z.iterrows()],
                 xlabel='Total rarity exponent βₗ')
        a[j].invert_yaxis()
        a[j].axvline(0,c='#78838f',ls='--',lw=.7);a[j].axvline(1,c='#78838f',ls=':',lw=.7)
    save(fig,'Supplementary_Figures','S16_Coverage_and_Provenance_Sensitivity')

    fig,a=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    residue=pd.read_csv(S/'S16_Model_Residuals.csv').query('model=="Power" and phenotype=="All"')
    title(a[0,0],'A','Pooled power-law residuals')
    a[0,0].scatter(residue.length,residue.residual_log,c='#536375',s=14,alpha=.6)
    a[0,0].axhline(0,c='#78838f',lw=.8)
    norm_length(a[0,0],[20,50,100,300,1000]); a[0,0].set_ylabel('Residual (natural log R)')
    title(a[0,1],'B','Grouped held-out error')
    cv=pd.read_csv(S/'S16_Model_Comparison.csv').query('phenotype=="All"').sort_values('heldout_log_rmse')
    a[0,1].barh(cv.model,cv.heldout_log_rmse,color='#687c8f')
    a[0,1].set_xlabel('Leave-study-out RMSE (natural log R)')
    title(a[1,0],'C','Threshold sensitivity · stability')
    z=pd.read_csv(S/'S16_Threshold_Scaling.csv').query('phenotype=="Stability"')
    for j,r in enumerate(z.itertuples()):
        a[1,0].errorbar(r.beta,j,xerr=[[r.beta-r.lo],[r.hi-r.beta]],fmt='o',color=PALETTE['Stability'],capsize=3)
    a[1,0].set(yticks=range(len(z)),yticklabels=z.cohort,xlabel='Total rarity exponent βₗ')
    a[1,0].axvline(1,c='#78838f',lw=.8,ls=':')
    title(a[1,1],'D','Stability bootstrap')
    q=pd.read_csv(S/'S16_Bootstrap_Stability.csv')
    a[1,1].hist(q.beta.dropna(),bins=35,color=PALETTE['Stability'],alpha=.73)
    a[1,1].axvline(1,c='#25313e',lw=.9,ls=':')
    a[1,1].set(xlabel='Total rarity exponent βₗ',ylabel='Protein bootstrap replicates')
    save(fig,'Supplementary_Figures','S16_Model_and_Threshold_Diagnostics')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=P.parent)
    OUTPUT=parser.parse_args().output.resolve()
    main()
