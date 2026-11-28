"""Render Figure 8 and Figure 9 from frozen and reconciled tables."""
import gzip
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

from derive import ROOT, COMP, ARCH, GRAPH, POLICIES, PROTEIN_NAMES

DEST=Path(__file__).resolve().parents[1]
TABLES=COMP
FIGURES=DEST/'figures'
ALTERNATIVES=DEST/'alternatives'
SUPPLEMENTS=DEST/'supplements'

PALETTE={'bacteria':'#347e71','archaea':'#bf7446','plant':'#63914c','fungi':'#79539c','protozoa':'#b2597a',
         'vertebrate_mammalian':'#416c9e','vertebrate_other':'#548bad','invertebrate':'#887955','human benchmark':'#293b43'}
LABELS={'bacteria':'Bacteria','archaea':'Archaea','plant':'Plants & algae','fungi':'Fungi','protozoa':'Protist stratum',
        'vertebrate_mammalian':'Mammals','vertebrate_other':'Other vertebrates','invertebrate':'Invertebrates'}
INK='#24343f'
GRAY='#78838a'
RUST='#b86a3d'
TEAL='#237b76'
BLUE='#396b92'

def heading(ax,letter,title):
    ax.set_title(f'{letter.lower()}   {title}',loc='left',fontsize=9,fontweight='normal',pad=7)

def save(f,stem,folder):
    for ext in ('png','pdf','svg'):
        f.savefig(folder/f'{stem}.{ext}',dpi=350,facecolor='white')
    plt.close(f)

def style():
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Liberation Sans','DejaVu Sans'],
       'font.size':7.8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,
        'pdf.fonttype':42,'svg.fonttype':'path','text.color':INK,'axes.labelcolor':INK,
        'figure.facecolor':'white','axes.facecolor':'white'})

def count_panel(ax,screen,candidates):
    # Plot a deterministic visual subsample, with every analysis row retained in source data.
    view=screen.sample(n=min(4800,len(screen)),random_state=1777)
    for g,q in view.groupby('group'):
        ax.scatter(q.length,q.operations,c=PALETTE.get(g,GRAY),s=5 if g!='human benchmark' else 15,alpha=.34,
                   linewidths=0)
    step=np.geomspace(screen.length.min(),screen.length.max(),70)
    ax.plot(step,step-1,'--',c=GRAY,lw=.8,label='Sequential L−1')
    models=pd.read_csv(COMP/'assembly_length_models.csv').query('model=="power"')
    for response,lab,color in [('operations','Natural fit',BLUE),('null_median','Composition-null fit',RUST)]:
        m=models[models.response.eq(response)].iloc[0]
        ax.plot(step,m.a*step**m.beta,c=color,lw=1.1,label=lab)
    ax.scatter(candidates.length,candidates.operations,facecolors='white',edgecolors=INK,s=22,lw=.7,zorder=4)
    ax.set(xscale='log',yscale='log',xlabel='Canonical length (aa)',ylabel='Re-Pair operations')
    ax.legend(frameon=False,fontsize=7,loc='upper left')

def null_panel(ax,screen,candidates):
    q=screen.query('cohort=="giant"')
    for name,d in q.groupby('group'):
        x=np.sort(d.null_relative)*100
        i=np.unique(np.linspace(0,len(x)-1,min(500,len(x))).astype(int))
        ax.plot(x[i],(i+1)/len(x),c=PALETTE[name],lw=1)
    ax.axvline(0,c=GRAY,lw=.8,ls='--')
    ax.set(xlim=(max(-90,float(np.quantile(q.null_relative,.002)*100)),7),
           xlabel='Natural minus shuffle median (% of shuffle)',ylabel='Cumulative fraction')
    ax.legend(handles=[Line2D([],[],c=PALETTE[g],label=LABELS[g]) for g in list(LABELS)[:]],
              loc='upper left',frameon=False,ncol=2,fontsize=6.1,handlelength=.9,columnspacing=.7)

def effective_panel(ax,screen,candidates):
    for group,q in screen.groupby('group'):
        ax.scatter(q.length,q.effective,c=PALETTE.get(group,GRAY),s=13,alpha=.68,lw=0)
    l=np.geomspace(2000,max(screen.length),30)
    ax.plot(l,l,'--',c=GRAY,lw=.7)
    ax.scatter(candidates.length,candidates.effective,facecolor='none',edgecolor=INK,s=42,lw=.75)
    ax.set(xscale='log',yscale='log',xlabel='Canonical length (aa)',ylabel='Effective catalogue length (aa)')

def exact_subgraph(ax,candidates,label='TTN'):
    r=candidates[candidates.label.eq(label)].iloc[0]
    path=GRAPH/f'{r.sha256}.json.gz'
    with gzip.open(path,'rt') as f: payload=json.load(f)
    stats={n['id']:n for n in payload['nodes']}
    rules={i:(l,s) for i,l,s in payload['rules']}
    candidate=max((n for n in stats.values() if n['occurrences']>=2),key=lambda n:n['length'])
    root=candidate['id']
    visited={}
    def rec(n,depth):
        if n in visited or depth>3: return
        visited[n]=depth
        for child in rules.get(n,[]):rec(child,depth+1)
    rec(root,0)
    positions={}
    for dep in sorted(set(visited.values())):
        ns=[k for k,v in visited.items() if v==dep]
        for i,n in enumerate(ns): positions[n]=((i+.5)/len(ns),.78-dep*.20)
    for a,(x,y) in positions.items():
        for b in set(rules.get(a,())):
            if b not in positions:continue
            xx,yy=positions[b]
            ax.plot([x,xx],[y,yy],linewidth=.6,c='#9ca8b0',zorder=0)
            if rules[a][0]==rules[a][1]:
                ax.text((x+xx)/2+.02,(y+yy)/2,'×2',fontsize=6)
    for n,(x,y) in positions.items():
        node=stats[n]
        txt=payload['alphabet'][n] if n<len(payload['alphabet']) else f'{node["length"]} aa'
        ax.text(x,y,txt,ha='center',va='center',fontsize=7,
                bbox=dict(boxstyle='round,pad=.19',fc=BLUE if n==root else 'white',ec=GRAY,lw=.65),
                color='white' if n==root else INK)
    ax.axis('off')
    ax.set(xlim=(0,1),ylim=(.02,1.0))
    ax.text(.5,.98,f'{label} exact fragment · {candidate["length"]} aa × {candidate["occurrences"]} occurrences',ha='center',fontsize=7.2)
    def expand(node):
        if node < len(payload['alphabet']):
            return payload['alphabet'][node]
        return ''.join(expand(child) for child in rules[node])
    ax.text(.5,.88,expand(root),ha='center',fontsize=6.1,fontfamily='monospace')


POLICY_TICKS = ['Canonical','Exact','Strong','Permissive','Composition-\naware']
COLORS = ['#33678a','#247d73','#ae6045','#6a5b8f','#9b763a',
          '#a15370','#587885','#768342','#334956','#4b68a1']
CAND = pd.read_csv(TABLES/'render_representatives.csv')
PARTITION = pd.read_csv(TABLES/'render_residue_partition.csv',keep_default_na=False)
CAND['protein'] = CAND.label.replace(PROTEIN_NAMES)
COLOR = dict(zip(CAND.label,COLORS))
RESIDUE_COLORS = ['#547e91','#c7cdd1','#b98751']


def axes(fig, layout):
    return [fig.add_axes(rect) for rect in layout]


def clean_y(ax, names):
    ax.set(yticks=np.arange(len(names)),yticklabels=names,ylim=(len(names)-.5,-.65))
    ax.tick_params(axis='y',length=0,labelsize=7)


def taxonomy(ax):
    table = pd.read_csv(COMP/'screen_prevalence.csv').set_index('group').loc[list(LABELS)]
    ax.set(xlim=(0,1),ylim=(9.65,-.8))
    ax.axis('off')
    headers = [(0,'Sampling stratum'),(.42,'Species'),(.60,'Giant records (%)'),
               (.80,'Species with giants (%)'),(.98,'Longest (aa)')]
    for i,(x,text) in enumerate(headers):
        ax.text(x,0,text,ha='left' if i==0 else 'right',fontsize=7.5,fontweight='bold')
    for i,(group,row) in enumerate(table.iterrows(),1):
        ax.scatter(.01,i,c=PALETTE[group],s=15)
        ax.text(.035,i,LABELS[group],va='center')
        values = [f'{row.species:.0f}',f'{row.record_prevalence:.2%}',
                  f'{row.species_prevalence:.1%}',f'{row.max_length:,.0f}']
        for (x,_),v in zip(headers[1:],values):
            ax.text(x,i,v,ha='right',va='center')
    ax.text(0,9.34,f'{table.records.sum():,} records · {table.giant_records.sum():,} giant records · 216,262 exact-unique giants',
            fontsize=7.4)


def proteins_table(ax, rarity=None):
    c = CAND if rarity is None else rarity
    ax.set(xlim=(0,1),ylim=(10.5,-.95))
    ax.axis('off')
    if rarity is None:
        columns = [(.64,'Length','length'),(.80,'Re-Pair','operations'),(.995,'Effective','effective')]
    else:
        columns = [(.39,'Length','length'),(.49,'Effective','effective'),(.58,'Retained','retained_fraction'),
                   (.69,'Power R','power'),(.81,'Proportional R','proportional'),(.995,'95% power interval','bounds')]
    ax.text(.02,0,'Protein',fontsize=7.5,fontweight='bold')
    for x,title,_ in columns:
        ax.text(x,0,title,ha='right',fontsize=7.1,fontweight='bold')
    for i,r in enumerate(c.itertuples(),1):
        ax.text(.02,i,r.protein,color=COLOR[r.label],va='center',fontsize=7.4)
        for x,_,field in columns:
            if field=='bounds':
                text=f'{r.power_lo:,.0f}–{r.power_hi:,.0f}'
            elif field=='retained_fraction':
                text=f'{r.retained_fraction:.1%}'
            else:
                text=f'{getattr(r,field):,.0f}'
            ax.text(x,i,text,ha='right',va='center',fontsize=7.1)


def trajectories(ax, data, field='retained_fraction', only=None, legend=True):
    for row in CAND.itertuples():
        if only and row.label!=only:
            continue
        x = data[data.label.eq(row.label)].set_index('policy').loc[POLICIES]
        ax.plot(range(5),x[field],marker='o',ms=2.5,lw=1,
                color=COLOR[row.label],label=row.protein)
        if only and field=='power':
            ax.plot(range(5),x.proportional,ls='--',marker='s',ms=2.8,lw=.9,color=GRAY,label='Proportional fit')
    ax.set(xticks=range(5),xticklabels=POLICY_TICKS)
    ax.tick_params(axis='x',labelsize=6.5)
    if field=='retained_fraction':
        ax.set(ylabel='Retained sequence fraction',ylim=(min(.43, float(data[field].min())-.025),1.025))
        ax.yaxis.set_major_formatter(PercentFormatter(1))
    else:
        ax.set(ylabel='Modelled structural rarity (R)')
        if not only:
            ax.set_yscale('log')
    if legend:
        ax.legend(frameon=False,fontsize=6.1,ncol=2,handlelength=1,
                  columnspacing=.7,loc='lower left' if field=='retained_fraction' else 'best',
                  bbox_to_anchor=(0,.115) if field=='retained_fraction' else None)


def effective_colored(ax, detailed, legend=False):
    for group,q in detailed.groupby('group'):
        ax.scatter(q.length,q.effective,c=PALETTE.get(group,GRAY),s=10,alpha=.53,lw=0)
    length=np.geomspace(detailed.length.min()*.92,detailed.length.max()*1.08,30)
    ax.plot(length,length,'--',c=GRAY,lw=.7)
    for row in CAND.itertuples():
        ax.scatter(row.length,row.effective,facecolor=COLOR[row.label],edgecolor=INK,s=22,lw=.6)
    ax.set(xscale='log',yscale='log',xlabel='Canonical length (aa)',ylabel='Effective catalogue (aa)')


def figure8(screen, detailed, reuse, stream=False):
    f=plt.figure(figsize=(7.5,7.2 if stream else 9.1))
    if stream:
        rects=[(.095,.729,.82,.215),(.11,.422,.34,.22),(.61,.422,.33,.22),
               (.10,.076,.40,.26),(.575,.076,.365,.26)]
    else:
        rects=[(.095,.767,.82,.18),(.11,.548,.32,.155),(.605,.548,.33,.155),
               (.11,.324,.32,.145),(.605,.324,.33,.145),(.09,.064,.405,.18),(.57,.059,.36,.19)]
    panels=axes(f,rects)
    funcs=[(taxonomy,'RefSeq sampling and giant-protein prevalence'),
           (lambda a:count_panel(a,screen,CAND),'Absolute constructive assembly'),
           (lambda a:null_panel(a,screen,CAND),'Gain beyond amino acid composition'),
           (lambda a:effective_colored(a,detailed),'Sequence retained after reuse'),
           (lambda a:trajectories(a,reuse,legend=False),'Sequence-only reuse criteria'),
           (proteins_table,'Representative giant proteins'),
           (lambda a:exact_subgraph(a,CAND),'Exact hierarchical reuse in Titin')]
    if stream:
        funcs=[funcs[i] for i in (0,1,3,5,6)]
    for i,(ax,(draw,title)) in enumerate(zip(panels,funcs)):
        heading(ax,chr(65+i),title)
        draw(ax)
    if not stream:
        panels[-1].text(.5,.02,'14,812 constructive operations · lower bound 7,285',
                        transform=panels[-1].transAxes,fontsize=6.7,ha='center')
    save(f,'Fig8_Streamlined' if stream else 'Fig8_Final_Giant_Protein_Complexity',
         ALTERNATIVES if stream else FIGURES)


def architecture(ax):
    annotations = pd.read_csv(ARCH/'representative_annotation_tracks.csv')
    for i,row in enumerate(CAND.itertuples()):
        ax.barh(i-.15,row.length/1000,color='#e4e7e9',height=.27)
        ax.barh(i+.16,row.length/1000,color='#f0f1f2',height=.21)
        own=annotations[annotations.label.eq(row.label)]
        for v in own.itertuples():
            kind=v.category.lower()
            if kind=='unclassified':
                continue
            color=BLUE if ('ig' in kind and 'like' in kind) else '#a97946' if ('fibronectin' in kind or 'fn3' in kind) else TEAL if ('repeat' in kind) else '#9ba6bd'
            ax.broken_barh([((v.start-1)/1000,(v.end-v.start+1)/1000)],(i-.285,.27),facecolors=color,lw=0)
        mapping = PARTITION[(PARTITION.label==row.label)&(PARTITION.policy=='Near-null')]
        for kind,color in [('representative',RESIDUE_COLORS[0]),('credited',RESIDUE_COLORS[2])]:
            spans=[((x['start']-1)/1000,(x['end']-x['start']+1)/1000)
                   for x in mapping.to_dict('records') if x['kind']==kind]
            if spans:
                ax.broken_barh(spans,(i+.055,.21),facecolors=color,lw=0)
    clean_y(ax,CAND.protein)
    ax.set(xlim=(0,38),xlabel='Canonical coordinate (thousands of aa)')
    ax.legend(handles=[Patch(color=c,label=l) for c,l in
                        [(BLUE,'Ig-like'),('#a97946','FnIII'),(TEAL,'Annotated repeat'),
                         ('#9ba6bd','Other feature'),('#e4e7e9','Unannotated'),
                         (RESIDUE_COLORS[0],'Reuse representative'),(RESIDUE_COLORS[2],'Reuse credit')]],
              loc='upper right',bbox_to_anchor=(1.03,1.24),frameon=False,ncol=4,fontsize=5.8,
              handlelength=.9,columnspacing=.72,handletextpad=.32)


def json_graph(stem):
    with gzip.open(GRAPH/f'{stem}.json.gz','rt') as stream:
        return json.load(stream)


def accounting(ax,r):
    total=np.zeros(len(r))
    for field,name,color in zip(['representative_aa','literal','credited'],
                                ['Representative','Literal','Reuse credit'],RESIDUE_COLORS):
        value=r[field].to_numpy()/1000
        ax.barh(np.arange(len(r)),value,left=total,color=color,height=.55,label=name)
        total+=value
    clean_y(ax,r.protein)
    ax.set(xlabel='Canonical residues (thousands)',xlim=(0,38))
    ax.legend(frameon=False,fontsize=5.8,loc='upper center',bbox_to_anchor=(.54,-.212),ncol=3,handlelength=.8,columnspacing=.75)


def phase(fig, ax):
    heading(ax,'C','Titin superrepeat diversification')
    ax.axis('off')
    b=ax.get_position()
    heat=fig.add_axes([b.x0+.035,b.y0+.058,b.width*.65,b.height*.45])
    stats=fig.add_axes([b.x0+b.width*.80,b.y0+.058,b.width*.20,b.height*.45])
    q=pd.read_csv(ARCH/'final8_TTN_phase_heatmap.csv')
    ordered=q.pivot(index='copy',columns='phase',values='weighted')
    # Draw cells as vector rectangles.
    from matplotlib.colors import Normalize
    from matplotlib.cm import ScalarMappable
    from matplotlib.patches import Rectangle
    sm=ScalarMappable(norm=Normalize(.2,1),cmap='cividis')
    for i,row in enumerate(ordered.to_numpy()):
        for j,value in enumerate(row):
            heat.add_patch(Rectangle((j-.5,i-.5),1,1,facecolor=sm.to_rgba(value),edgecolor='white',lw=.35))
    heat.set(xlim=(-.5,10.5),ylim=(4.5,-.5),yticks=range(5),yticklabels=range(1,6),ylabel='Copy',
             xticks=range(11),xticklabels=range(1,12),xlabel='Corresponding domain position')
    motifs=pd.read_csv(ARCH/'final8_motif_copy_coordinates.csv')
    for i,width in enumerate((11,7)):
        seq=motifs.query('width==@width and copy==1').sort_values('phase').token
        for j,t in enumerate(seq):
            heat.text(j,1.08+i*.21,t,color=BLUE if t=='I' else '#916733',ha='center',va='center',
                      fontsize=7,transform=heat.get_xaxis_transform())
        heat.text(-.65,1.08+i*.21,f'{width} × 5',ha='right',va='center',fontsize=6.5,
                  transform=heat.get_xaxis_transform())
    z=pd.read_csv(ARCH/'final8_phase_statistics.csv').query(
        'gene=="TTN" and mode=="family" and metric=="identity × coverage"').iloc[0]
    stats.barh([0,1],[z.within,z['between']],color=[BLUE,'#a5a8ad'],height=.43)
    stats.set(xlim=(0,.73),yticks=[],ylim=(1.55,-.55),xticks=[0,.6])
    for i,(value,name) in enumerate([(z.within,'Same position'),(z['between'],'Other same-family')]):
        stats.text(0,i-.31,name,fontsize=6.2)
        stats.text(value+.02,i,f'{value:.3f}',va='center',fontsize=6)
    for spine in ('left','bottom'):
        stats.spines[spine].set_visible(False)
    stats.set_xticks([])
    colorax=fig.add_axes([b.x0+.052,b.y0+.007,b.width*.53,.008])
    bar = fig.colorbar(sm,cax=colorax,orientation='horizontal',ticks=[.2,.6,1])
    bar.solids.set_rasterized(False)
    colorax.tick_params(labelsize=6,pad=1,length=2)
    fig.text(b.x0+.052+b.width*.54,b.y0+.008,'Identity × coverage',fontsize=6.4,va='center')


def residual(ax,r,cal):
    L=np.geomspace(cal.support_min,max(r.effective)*1.1,120)
    ax.axvspan(cal.support_min,cal.support_max,color='#e4e9ec',label='Experimental length range')
    ax.plot(L,cal.a*L**cal.beta,color=GRAY,ls='--',lw=.85)
    supported=L<=cal.support_max
    ax.plot(L[supported],cal.a*L[supported]**cal.beta,color=BLUE,lw=1.3)
    for row in r.itertuples():
        ax.errorbar(row.effective,row.power,yerr=[[row.power-row.power_lo],[row.power_hi-row.power]],
                    color=COLOR[row.label],fmt='o',ms=3.5,lw=.75,capsize=1.8)
        ax.scatter(row.effective,row.proportional,facecolors='white',edgecolors=COLOR[row.label],s=11,zorder=4)
    ax.set(xscale='log',yscale='log',xlabel='Effective catalogue length (aa)',ylabel='Modelled structural rarity (R)')
    ax.legend(handles=[Patch(color='#e4e9ec',label='Experimental length range'),
                       Line2D([],[],marker='o',ls='',c=INK,label='Power fit and 95% interval',ms=3.5),
                       Line2D([],[],marker='o',mfc='white',ls='',c=GRAY,label='Proportional fit',ms=3)],
              loc='upper left',frameon=False,fontsize=6.1,handlelength=1.25,handletextpad=.5)


def reduction(ax,r):
    for i,row in enumerate(r.itertuples()):
        central=1-row.power_retained
        ax.errorbar(central,i,xerr=[[max(0,row.power_retained_hi-row.power_retained)],
                                    [max(0,row.power_retained-row.power_retained_lo)]],
                    color=COLOR[row.label],fmt='o',ms=3,lw=.8,capsize=2)
        ax.text(.965,i,f'{row.power_reduction:,.0f}',color=COLOR[row.label],
                ha='right',va='center',fontsize=6.2)
    clean_y(ax,r.protein)
    ax.text(.965,-.79,'ΔR',ha='right',va='center',fontsize=6.5)
    ax.set(xlim=(-.02,1.02),xticks=[0,.2,.4,.6,.8],xlabel='Reduction relative to canonical R')
    ax.xaxis.set_major_formatter(PercentFormatter(1))
    ax.axvline(0,color='#d4dadd',lw=.65,zorder=0)


def models_panel(ax,r):
    for i,row in enumerate(r.itertuples()):
        x=row.power/row.proportional
        ax.plot([1,x],[i,i],color='#c7cdd1',lw=.8)
        ax.scatter(x,i,color=COLOR[row.label],s=12)
    ax.axvline(1,color=GRAY,lw=.7,ls='--')
    clean_y(ax,r.protein)
    ax.set(xlim=(.997,1.017),xlabel='Power-law R / proportional R',
           xticks=[1,1.005,1.010,1.015],xticklabels=['1.000','1.005','1.010','1.015'])


def figure9(r,cal,stream=False):
    if stream:
        f=plt.figure(figsize=(7.5,8.3))
        a,b,c,d,e=axes(f,[(.23,.753,.71,.175),(.125,.479,.34,.177),
                          (.60,.479,.34,.177),(.112,.264,.75,.145),(.10,.043,.84,.17)])
        for ax,l,title,fn in [(a,'A','Architecture and sequence reuse',architecture),
                              (b,'B','Structural calibration and catalogue rarity',lambda x:residual(x,r,cal)),
                              (c,'C','Estimated rarity reduction',lambda x:reduction(x,r)),
                              (e,'E','Representative catalogue estimates',lambda x:proteins_table(x,r))]:
            heading(ax,l,title); fn(ax)
        phase(f,d)
        d.set_title('d   Titin superrepeat diversification',loc='left',fontsize=9,pad=7)
        save(f,'Fig9_Streamlined',ALTERNATIVES)
        return
    f=plt.figure(figsize=(7.5,10.9))
    a,b,c,d,e,g,h=axes(f,[(.22,.805,.71,.134),(.225,.593,.27,.145),(.57,.58,.35,.158),
                         (.12,.355,.36,.172),(.66,.355,.27,.172),
                         (.225,.172,.70,.117),(.088,.032,.84,.105)])
    panels=[(a,'A','Canonical architecture and sequence reuse',architecture),
            (b,'B','Canonical residue accounting',lambda x:accounting(x,r)),
            (d,'D','Structural calibration and catalogue rarity',lambda x:residual(x,r,cal)),
            (e,'E','Estimated rarity reduction',lambda x:reduction(x,r)),
            (g,'F','Power and proportional structural fits',lambda x:models_panel(x,r)),
            (h,'G','Numerical summary',lambda x:proteins_table(x,r))]
    for ax,l,title,fn in panels:
        heading(ax,l,title); fn(ax)
    phase(f,c)
    save(f,'Fig9_Final_Residual_Sequence_Rarity',FIGURES)


def main():
    style()
    screen=pd.read_csv(COMP/'exact_screen.csv.gz',usecols=['length','group','cohort','operations','null_relative'])
    detailed=pd.read_csv(TABLES/'render_detailed.csv')
    reuse=pd.read_csv(TABLES/'render_reuse_and_rarity.csv',keep_default_na=False)
    r=reuse.query("policy=='Near-null'").reset_index(drop=True)
    cal=pd.read_csv(COMP/'structural_calibration.csv').iloc[0]
    for streamlined in (False,True):
        figure8(screen,detailed,reuse,streamlined)
        figure9(r,cal,streamlined)
    f,ax=plt.subplots(1,2,figsize=(7.5,3.2))
    f.subplots_adjust(left=.105,right=.976,top=.85,bottom=.22,wspace=.36)
    heading(ax[0],'A','Human Titin')
    heading(ax[1],'B','Ten representative proteins')
    trajectories(ax[0],reuse,field='power',only='TTN')
    trajectories(ax[1],reuse,field='power',legend=False)
    save(f,'S30_Sequence_only_rarity_trajectories',SUPPLEMENTS)


if __name__=='__main__':
    main()
