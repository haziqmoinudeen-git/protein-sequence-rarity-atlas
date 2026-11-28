# SPDX-License-Identifier: MIT
"""Editorial rendering only. Reads completed result tables; never invokes analysis code."""
from pathlib import Path
import hashlib, json, textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Annotation, Text
from matplotlib.lines import Line2D
from PIL import Image, ImageOps, ImageDraw

ROOT=Path(__file__).resolve().parents[1]
import sys

FINAL = '--manuscript' in sys.argv
OUT = ROOT / ('manuscript_final' if FINAL else 'outputs/publication_figures')
TABLE = ROOT/'outputs/tables'
for d in (['figures', 'audit'] if FINAL else ['main', 'supplementary']):
 (OUT/d).mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Liberation Sans','DejaVu Sans'], 'font.size':8,'axes.labelsize':8,'axes.titlesize':9,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.5,'axes.edgecolor':'#777777','xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':3,'ytick.major.size':3,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
CATS=['Activity','Binding','Stability','Expression','Fitness']
COL=dict(zip(CATS,['#4477AA','#8870A5','#B28A32','#CC7766','#287C79']))
GREY='#92999F'; INK='#30363B'; AXE='#9C4A57'; ORDER=['q10','q25','primary','q50','q75']; LABEL=['q10','q25','Primary','q50','q75']
SOURCES={}; CAPS=[]
def read(name):
 p=TABLE/(name+'.csv'); SOURCES[p.name]={'columns':list(pd.read_csv(p,nrows=0).columns),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}; return pd.read_csv(p)
p=read('rarity_exponents_protein_level'); cat=read('rarity_by_category').set_index('assay_type'); stats=read('rarity_distribution_stats').set_index('metric'); th=read('threshold_proportions').set_index('threshold_label').loc[ORDER]; tr=read('threshold_rarity_per_protein').merge(p[['uniprot_id','assay_type']],on='uniprot_id',validate='one_to_one'); beta=read('beta_lactamase_comparison'); ts=read('threshold_sensitivity'); pos=read('position_tolerance')
if FINAL:
 overall = pd.read_csv(OUT/'statistics/overall_distribution.csv').iloc[0]
 stats.loc['pct_R_ge_77', ['estimate','ci_lower','ci_upper']] = overall[
  ['pct_ge_77','wilson_lower','wilson_upper']].to_numpy()
 final_categories = pd.read_csv(OUT/'tables/Table_1_category_summary.csv').set_index('category')
 cat.loc[CATS,['ci_lower','ci_upper']] = final_categories.loc[CATS,
  ['median_ci_lower','median_ci_upper']].to_numpy()
 final_thresholds = pd.read_csv(OUT/'statistics/threshold_sensitivity.csv')
 final_thresholds = final_thresholds[final_thresholds.category.eq('Overall')].set_index('threshold')
 for old, new in {'median_R_full':'median_R','median_ci_lower':'median_ci_lower',
                  'median_ci_upper':'median_ci_upper','pct_ge_77':'pct_ge_77',
                  'pct_ci_lower':'wilson_lower','pct_ci_upper':'wilson_upper'}.items():
  th[old] = final_thresholds.loc[ORDER,new]
RENDER_CHECKS = {}
assert len(p)==179 and np.isclose(p.R_full.median(),45.64787630109059)
assert p.groupby('assay_type').size().to_dict()==dict(zip(CATS,[33,10,66,11,59]))
assert np.allclose(cat.loc[CATS,'median_R_full'],[103.9420695351408,113.91961516002243,17.25944196879042,58.65871345353534,141.781688580763])
rng=np.random.default_rng(19)
def title(ax,letter,text):
 text = textwrap.fill(text, 27) if ax.figure.get_figheight()<3 and len(text)>27 else text
 ax.set_title(text,loc='left',pad=10,fontsize=8 if ax.figure.get_figheight()<3 else 9); ax.annotate(letter,xy=(0,1),xycoords='axes fraction',xytext=(-20,10),textcoords='offset points',fontweight='bold',fontsize=11,va='baseline')
def rscale(ax,axis='x',maxval=2000):
 getattr(ax,'set_'+axis+'scale')('symlog',linthresh=10,linscale=1)
 ticks=[0,10,30,100,300,1000] if maxval>1000 else [0,10,30,100,300]
 getattr(ax,'set_'+axis+'ticks')(ticks); getattr(ax,'set_'+axis+'ticklabels')([str(t) for t in ticks])
 getattr(ax,'set_'+axis+'lim')(-1,maxval)
def ref(ax,axis='x',label=False):
 getattr(ax,'axvline' if axis=='x' else 'axhline')(77,color=AXE,lw=.8,ls=(0,(3,3)),zorder=1)
 if label: ax.text(.98,.96,'Axe reference: R = 77',color=AXE,ha='right',va='top',transform=ax.transAxes,fontsize=7)
def ecdf(ax,values,color=INK,label=None):
 v=np.sort(np.asarray(values)); ax.step(v,np.arange(1,len(v)+1)/len(v),where='post',color=color,lw=1.2,label=label)
def rain(ax,frame,col='R_full',cats=CATS,labels=True):
 for i,c in enumerate(cats):
  v=frame.loc[frame.assay_type==c,col].dropna().to_numpy(); yy=i+rng.uniform(-.19,.19,len(v)); ax.scatter(v,yy,s=12,alpha=.65,color=COL[c],edgecolors='none',zorder=2)
  q=np.quantile(v,[.25,.5,.75]);ax.plot(q[[0,2]],[i+.29]*2,color=COL[c],lw=2.7,solid_capstyle='round');ax.scatter(q[1],i+.29,s=23,c='white',edgecolors=COL[c],linewidths=1,zorder=4)
 ax.set_yticks(range(len(cats)),[f'{c}  (n = {sum(frame.assay_type==c)})' if labels else c for c in cats]); ax.set_ylim(len(cats)-.45,-.5)
def legend(ax,**kw): ax.legend(frameon=False,**kw)
def save(fig,name,caption,supp=False):
 folder = OUT / ('figures' if FINAL else ('supplementary' if supp else 'main'))
 kwargs = {'bbox_inches': 'tight', 'pad_inches': .13} if FINAL else {}
 if FINAL:
  fig.canvas.draw()
  renderer = fig.canvas.get_renderer()
  bounds = fig.get_tightbbox(renderer).transformed(fig.dpi_scale_trans)
  inactive_ticks = set()
  for ax in fig.axes:
   for axis in [ax.xaxis, ax.yaxis]:
    active = set(axis._update_ticks())
    for tick in [*axis.majorTicks, *axis.minorTicks]:
     if tick not in active:
      inactive_ticks.update([tick.label1, tick.label2])
  visible_text = []
  for artist in fig.findobj(Text):
   if artist in inactive_ticks or not artist.get_visible() or not artist.get_text():
    continue
   extent = (Text.get_window_extent(artist, renderer) if isinstance(artist, Annotation)
             else artist.get_window_extent(renderer))
   if extent.width and extent.height:
    visible_text.append((artist, extent))
  outside = [artist.get_text() for artist, box in visible_text
             if any(x < y - 1 for x, y in [(box.x0,bounds.x0),(box.y0,bounds.y0),
                                           (bounds.x1,box.x1),(bounds.y1,box.y1)])]
  intersections = []
  for i, (artist, box) in enumerate(visible_text):
   for other, area in visible_text[i+1:]:
    if (min(box.x1, area.x1)-max(box.x0, area.x0) > 2
        and min(box.y1, area.y1)-max(box.y0, area.y0) > 2):
     intersections.append([artist.get_text(), other.get_text()])
  legend_collisions = []
  for ax in fig.axes:
   key = ax.get_legend()
   if key is None:
    continue
   legend_text = set(key.get_texts()) | {key.get_title()}
   box = key.get_window_extent(renderer)
   legend_collisions.extend(artist.get_text() for artist, area in visible_text
                            if artist not in legend_text and area.overlaps(box))
  RENDER_CHECKS[name] = dict(axes=len(fig.axes), text_outside_tight_bounds=outside,
                             text_box_intersections=intersections, legend_text_collisions=legend_collisions)
 for extension in ['pdf', 'svg', 'png']:
  fig.savefig(folder / (name+'.'+extension), dpi=300 if FINAL else 250, **kwargs)
 plt.close(fig)
 CAPS.append((name,caption))
def foot(fig,text):fig.text(.08,.012,text,fontsize=7,color='#555555')
RNOTE=r'R = $-\log_{10}$(functional sequence fraction); estimates are model-derived.'
SCALE='R axes use a linear scale from 0–10 and a logarithmic scale above 10.'

# Figure 1
fig=plt.figure(figsize=(7.2,5.6)); gs=fig.add_gridspec(2,2,width_ratios=[1,1.5],left=.1,right=.97,bottom=.12,top=.92,hspace=.58,wspace=.48)
a=fig.add_subplot(gs[0,0]); title(a,'a','Full atlas distribution'); ecdf(a,p.R_full);ref(a); a.set(xlabel='Full-length rarity, R',ylabel='Cumulative fraction',ylim=(0,1.02)); rscale(a); q=p.R_full.quantile([.25,.5,.75]);a.axvspan(q.iloc[0],q.iloc[2],color=GREY,alpha=.17); a.plot([q.iloc[1]],[.5],'o',color=INK,ms=4);a.text(.97,.25,f'n = {len(p)}\nMedian {q.iloc[1]:.2f}\nIQR {q.iloc[0]:.2f}–{q.iloc[2]:.2f}',transform=a.transAxes,ha='right',fontsize=7);a.text(77,.98,'R = 77',rotation=90,color=AXE,fontsize=7,ha='right',va='top')
b=fig.add_subplot(gs[:,1]); title(b,'b','Functional rarity by assay category');rain(b,p);rscale(b);ref(b);b.set_xlabel('Full-length rarity, R')
c=fig.add_subplot(gs[1,0]);title(c,'c','Proteins with R ≥ 77');
for i,k in enumerate(CATS):
 g=p[p.assay_type==k]; n=int((g.R_full>=77).sum());v=100*n/len(g);c.scatter(v,i,color=COL[k],s=25);c.text(v+4,i,f'{n}/{len(g)}',va='center',fontsize=7)
i=5;v=stats.loc['pct_R_ge_77'];c.errorbar(v.estimate,i,xerr=[[v.estimate-v.ci_lower],[v.ci_upper-v.estimate]],fmt='o',color=INK,ms=4,lw=1);c.text(60,i,f'{v.estimate:.1f}% ({p.R_full.ge(77).sum()}/{len(p)})',va='center',fontsize=7);c.set(yticks=range(6),yticklabels=CATS+['Overall'],xlim=(0,108),xticks=[0,25,50,75,100],xlabel='Proteins (%)',ylim=(5.6,-.6));foot(fig,RNOTE)
save(fig,'Fig1_Rarity_distribution','a, ECDF of full-length product-model R for the 179 primary proteins; shading indicates the IQR and the point the median. b, Individual protein estimates and category medians/IQRs. The broken reference denotes Axe’s historical R = 77. '+SCALE+' c, Counts and percentages at or above R = 77. The overall interval is the stored 95% bootstrap interval; category intervals are unavailable and omitted. The historical reference is contextual, not a matched experimental estimate. '+RNOTE)

# Figure 2
fig=plt.figure(figsize=(7.2,7.1));gs=fig.add_gridspec(3,1,left=.16,right=.97,bottom=.12,top=.94,height_ratios=[1,1.05,1.3],hspace=.65);top=gs[0].subgridspec(1,2,wspace=.5)
a=fig.add_subplot(top[0]);title(a,'a','Median rarity by definition');x=np.arange(5);a.errorbar(x,th.median_R_full,yerr=[th.median_R_full-th.median_ci_lower,th.median_ci_upper-th.median_R_full],fmt='o',color=INK,ms=4,capsize=2,lw=1);a.scatter(2,th.loc['primary','median_R_full'],marker='s',s=30,color=COL['Activity'],zorder=5);a.set(xticks=x,xticklabels=LABEL,ylabel='Median full-length R',ylim=(0,195))
d=fig.add_subplot(top[1]);title(d,'d','Proteins with R ≥ 77');d.errorbar(x,th.pct_ge_77,yerr=[th.pct_ge_77-th.pct_ci_lower,th.pct_ci_upper-th.pct_ge_77],fmt='o',color=INK,ms=4,lw=1,capsize=2);d.scatter(2,th.loc['primary','pct_ge_77'],marker='s',s=30,color=COL['Activity'],zorder=5);d.set(xticks=x,xticklabels=LABEL,ylabel='Proteins (%)',ylim=(0,75))
mid=gs[1].subgridspec(1,5,wspace=.22)
for i,k in enumerate(CATS):
 ax=fig.add_subplot(mid[i]);g=tr[tr.assay_type==k];
 # Percentile lines are connected; primary classifications remain separate.
 for _,r in g.iterrows(): ax.plot([0,1,3,4],r[['q10','q25','q50','q75']].to_numpy(float),color=COL[k],alpha=.16,lw=.55);ax.scatter(2,r['primary'],s=3,color=COL[k],alpha=.3)
 med=g[ORDER].median();ax.plot([0,1,3,4],med.iloc[[0,1,3,4]],color=COL[k],lw=1.7);ax.scatter(2,med.iloc[2],color=COL[k],marker='s',s=18);ax.set_title(k,fontsize=8);rscale(ax,'y',5000);ax.set_xticks(x,LABEL,rotation=60);ax.tick_params(axis='x',labelsize=7);ax.set_xlim(-.3,4.3)
 if i:ax.set_yticklabels([])
 else:ax.set_ylabel('Full-length R');ax.text(-.65,1.2,'b',transform=ax.transAxes,fontweight='bold',fontsize=11)
c=fig.add_subplot(gs[2]);title(c,'c','Threshold sensitivity by category');tr['delta']=tr.q75-tr.q10;rain(c,tr,'delta');rscale(c,maxval=5000);c.set_xlabel('ΔR = R(q75) − R(q10)');foot(fig,'Primary: supplied ProteinGym labels. q10–q75: score percentiles; x positions are categorical.')
save(fig,'Fig2_Functional_thresholds','a, Atlas median R and stored 95% bootstrap intervals under five functional definitions. d, Corresponding percentages at or above R = 77 and stored 95% bootstrap intervals. b, Individual trajectories within each category; heavy lines indicate category medians. Lines connect percentile definitions only; squares and separate points show primary labels. Primary is not a common quantitative threshold between q25 and q50. '+SCALE+' c, Stored per-protein q75 minus q10 estimates, with median/IQR. No bootstrap sampling or threshold reclassification was performed.')

# Figure 3
fig=plt.figure(figsize=(7.2,6));gs=fig.add_gridspec(2,2,left=.12,right=.97,bottom=.13,top=.92,wspace=.6,hspace=.65)
a=fig.add_subplot(gs[0,:]);title(a,'a','Category-specific cumulative distributions')
for k in CATS:ecdf(a,p.loc[p.assay_type==k,'R_full'],COL[k],k)
rscale(a);a.set(xlabel='Full-length rarity, R',ylabel='Cumulative fraction',ylim=(0,1.03));legend(a,loc='lower right',ncol=3)
b=fig.add_subplot(gs[1,0]);title(b,'b','Category medians');sort=cat.sort_values('median_R_full')
for i,(k,r) in enumerate(sort.iterrows()):b.errorbar(r.median_R_full,i,xerr=[[r.median_R_full-r.ci_lower],[r.ci_upper-r.median_R_full]],fmt='o',ms=4,color=COL[k],lw=1,capsize=2)
b.set(yticks=range(5),yticklabels=sort.index,ylim=(4.5,-.5),xlabel='Median R (95% bootstrap CI)',xlim=(0,290))
c=fig.add_subplot(gs[1,1]);title(c,'c','Per-residue rarity');rain(c,p,'R_per_residue',labels=False);c.set(xlabel='Per-residue rarity, R/L',xlim=(-.02,1.1));foot(fig,RNOTE)
save(fig,'Fig3_Assay_categories','a, Category-specific ECDFs on a shared R axis. '+SCALE+' b, Category medians with existing 95% bootstrap confidence intervals. c, Individual stored R/L estimates, with category medians and IQRs. Ratios are calculated per protein in the source table, not from category medians. Category sample sizes are given in Figure 1.')

# Figure 4
names=['VIM-2 · Chen 2020','TEM · Deng 2012','TEM · Firnberg 2014','TEM · Jacquier 2013','TEM · Stiffler 2015']; BCO=['#174F4D','#287C79','#4C8B88','#6F9694','#355F68']; BM=['o','^','D','v','P']
fig=plt.figure(figsize=(7.2,6.2));gs=fig.add_gridspec(2,2,left=.22,right=.97,bottom=.16 if FINAL else .12,top=.92,wspace=.6,hspace=.65)
a=fig.add_subplot(gs[0,0]);title(a,'a','β-lactamase rarity estimates')
for i,(_,r) in enumerate(beta.iterrows()):
 for off,scale,col,mark in [(-.12,1,INK,'o'),(.12,150/r.length_full,GREY,'s')]:a.errorbar(r.R_full*scale,i+off,xerr=[[(r.R_full-r.R_ci_lower)*scale],[(r.R_ci_upper-r.R_full)*scale]],fmt=mark,color=col,ms=3,lw=.8)
a.set(yticks=range(5),yticklabels=names,ylim=(4.6,-.6),xlabel='Rarity, R',xlim=(0,170));ref(a);a.legend(handles=[Line2D([],[],marker='o',color=INK,lw=0,label='Full length'),Line2D([],[],marker='s',color=GREY,lw=0,label='150 residues')],frameon=False,loc='lower left',bbox_to_anchor=(0,-.34),ncol=2,fontsize=7)
b=fig.add_subplot(gs[0,1]);title(b,'b','Functional definition')
for i,(_,r) in enumerate(beta.iterrows()):
 g=ts[ts.assay_id==r.assay_id].set_index('threshold_label').loc[ORDER];b.plot([0,1,3,4],g.R_full.iloc[[0,1,3,4]],color=BCO[i],marker=BM[i],ms=3,lw=1,label=names[i]);b.scatter(2,g.R_full.iloc[2],color=BCO[i],marker='s',s=18)
b.set(xticks=range(5),xticklabels=LABEL,ylabel='Full-length R');ref(b,'y');legend(b,loc='upper left',fontsize=7)
c=fig.add_subplot(gs[1,0]);title(c,'c','Percentile within the atlas')
for i,(_,r) in enumerate(beta.iterrows()):c.plot([r.percentile_full,r.percentile_150],[i,i],color='#C5C8CA',lw=1);c.scatter(r.percentile_full,i,s=22,color=INK);c.scatter(r.percentile_150,i,s=22,color=GREY,marker='s')
c.set(yticks=range(5),yticklabels=names,ylim=(4.6,-.6),xlim=(0,100),xlabel='Atlas percentile')
d=fig.add_subplot(gs[1,1]);title(d,'d','Fitness-assay context');other=p[(p.assay_type=='Fitness') & (~p.beta_lactamase)];ecdf(d,other.R_full,GREY,label=f'Other fitness proteins (n = {len(other)})')
d.axvspan(beta.R_full.min(),beta.R_full.max(),color=COL['Fitness'],alpha=.22,label='β-lactamase assay range')
rscale(d);ref(d);d.set(xlabel='Full-length rarity, R',ylabel='Cumulative fraction',ylim=(0,1.03));legend(d,loc='upper left',bbox_to_anchor=(0,-.27),borderaxespad=0,fontsize=7) if FINAL else legend(d,loc='lower right',fontsize=7);foot(fig,'Dashed line: Axe reference R = 77. Panels a,c: circles, full length; squares, projection to 150 residues.')
save(fig,'Fig4_Beta_lactamase','a, Four TEM assays and one VIM-2 assay, with stored full-length uncertainty intervals; 150-residue values and interval endpoints are scaled by 150/L. b, Individual assay estimates across functional definitions; percentile definitions are connected and primary labels are separate squares. Teal shades and marker shapes distinguish fitness assays in this panel; they do not denote different assay categories. c, Stored empirical percentiles among 179 primary proteins; full-length estimates are compared with full-length atlas values, and 150-residue projections with consistently projected atlas values. Alternate TEM assays remain visible although only Deng is the primary TEM assay. d, The full-length range of the five β-lactamase assay estimates (shaded band) against the ECDF of the other primary fitness proteins. All five β-lactamase experiments are fitness assays. '+SCALE+' Axe’s historical R = 77 is a contextual reference with a different experimental basis.')

# Figure 5
fig=plt.figure(figsize=(7.2,6.7));gs=fig.add_gridspec(2,2,left=.11,right=.97,bottom=.12,top=.93,wspace=.4,hspace=.70 if FINAL else .55,height_ratios=[1,1.3])
a=fig.add_subplot(gs[0,0]);b=fig.add_subplot(gs[0,1]);title(a,'a','Protein length and rarity');title(b,'b','Protein length and per-residue rarity')
for k in CATS:
 g=p[p.assay_type==k]
 for ax,y in [(a,'R_full'),(b,'R_per_residue')]:ax.scatter(g.length_full,g[y],s=15,color=COL[k],alpha=.65,edgecolors='none',label=k)
for ax in [a,b]:ax.set_xscale('log');ax.set_xticks([50,200,1000,3000],['50','200','1,000','3,000']);ax.set_xlabel('Reference protein length (residues)')
rscale(a,'y');a.set_ylabel('Full-length R');b.set_ylabel('Per-residue rarity, R/L');legend(b,loc='upper center',bbox_to_anchor=(.5,-.24),fontsize=7,ncol=3) if FINAL else legend(b,loc='upper right',fontsize=7,ncol=2)
corr=read('correlation_results').set_index('variable')
if FINAL:
 corr.loc['length_full','spearman_rho'] = pd.read_csv(OUT/'statistics/length_correlations.csv').iloc[0].rho
a.text(.04,.94,f"Spearman ρ = {corr.loc['length_full','spearman_rho']:.3f}",transform=a.transAxes,va='top',fontsize=7)
ids=['BLAT_ECOLX_Deng_2012','GFP_AEQVI_Sarkisyan_2016','RL40A_YEAST_Roscoe_2014'];short=['TEM β-lactamase','GFP','Ubiquitin'];PC=['#4477AA','#287C79','#8870A5']
profiles=gs[1,0].subgridspec(3,1,hspace=.78 if FINAL else .55)
d=fig.add_subplot(gs[1,1]);title(d,'d','Concentration of positional contributions');d.plot([0,1],[0,1],color='#B8BDC1',lw=.8,ls='--')
for i,(assay,label,color) in enumerate(zip(ids,short,PC)):
 g=pos[(pos.assay_id==assay)&pos.in_region].sort_values('position');ax=fig.add_subplot(profiles[i]);ax.vlines(g.position,0,g.R_position,color=color,lw=.6);ax.set_ylim(0,1.35);ax.set_title(f'{label} · {len(g)} observed positions',loc='left',fontsize=7,pad=3);ax.set_ylabel(r'$R_i$',labelpad=2);ax.tick_params(labelsize=7)
 if i==0:ax.text(-.2,1.4,'c',fontweight='bold',fontsize=11,transform=ax.transAxes)
 if i==2:ax.set_xlabel('Reference position')
 v=np.sort(g.R_position.to_numpy())[::-1];d.plot(np.r_[0,np.arange(1,len(v)+1)/len(v)],np.r_[0,np.cumsum(v)/v.sum()],color=color,lw=1.4,label=label)
 r=p[p.assay_id==assay].iloc[0];a.scatter(r.length_full,r.R_full,s=35,facecolors='none',edgecolors=INK,lw=.7);a.annotate(['TEM','GFP','Ubiquitin'][i],(r.length_full,r.R_full),xytext=(([-39,11,-10][i],[14,-8,-28][i]) if FINAL else ([8,-22,7][i],[0,13,-13][i])),textcoords='offset points',fontsize=7,arrowprops=dict(arrowstyle='-',lw=.5,color=GREY))
d.set(xlim=(0,1),ylim=(0,1.02),xlabel='Fraction of observed positions\n(ranked by decreasing contribution)',ylabel='Cumulative fraction of observed R');legend(d,loc='lower right',fontsize=7);foot(fig,'Positional panels show stored contributions at observed in-region positions; unmeasured positions are excluded.')
save(fig,'Fig5_Length_and_constraints','a, Full-length R versus reference length, coloured by primary assay category; the Spearman correlation is copied from the completed correlation table. b, Stored per-residue R/L versus length. The length axes are logarithmic; '+SCALE+' c, Stored R_position values for TEM β-lactamase, GFP and ubiquitin, with reference numbering and observed-position counts. d, Cumulative sums of those stored contributions after ranking positions by decreasing R_position; the dashed diagonal indicates equal contributions. Both positional panels cover observed in-region positions only, not extrapolated full-length sums. Sorting and cumulative plotting do not define a new rarity estimator.')

if FINAL:
 replacements = {
  'The overall interval is the stored 95% bootstrap interval; category intervals are unavailable and omitted.':
   'The overall interval is a 95% Wilson interval. Category intervals are given in Table 1.',
  'and stored 95% bootstrap intervals. b,': 'and 95% Wilson intervals. b,',
  'stored 95% bootstrap intervals':'95% protein-bootstrap intervals',
  'existing 95% bootstrap confidence intervals':'95% protein-bootstrap confidence intervals',
  'No bootstrap sampling or threshold reclassification was performed.':'',
  'the Spearman correlation is copied from the completed correlation table':
   'the Spearman correlation is given in the length correlation table',
 }
 for old, new in replacements.items():
  CAPS = [(name, caption.replace(old, new)) for name, caption in CAPS]
 (OUT/'figures/FIGURE_CAPTIONS.md').write_text(
  '# Figure captions\n\n'+'\n\n'.join('## '+name+'\n\n'+caption for name, caption in CAPS)+'\n')
 (OUT/'audit/renderer_checks.json').write_text(json.dumps(RENDER_CHECKS,indent=2)+'\n')
 (OUT/'audit/figure_source_checksums.json').write_text(json.dumps(SOURCES,indent=2)+'\n')
 for filename, meta in SOURCES.items():
  assert hashlib.sha256((TABLE/filename).read_bytes()).hexdigest()==meta['sha256'], filename
 print('Rendered',len(CAPS),'main figures to',OUT/'figures')
 sys.exit(0)

# Supplementary collection: all stored diagnostics, no predictions or model fits generated.
def suppfig():return plt.subplots(1,3,figsize=(7.2,2.9),gridspec_kw={'left':.09,'right':.98,'bottom':.23,'top':.82,'wspace':.55})
def scatcat(ax,data,x,y,category='assay_category'):
 for k in CATS:
  g=data[data[category]==k];ax.scatter(g[x],g[y],s=9,alpha=.6,color=COL[k],edgecolors='none')
def diag(ax):ax.plot([0,1],[0,1],transform=ax.transAxes,color=GREY,lw=.7,ls='--',zorder=0)
m=read('rarity_model_comparison');fig,axs=suppfig()
for ax,y,l,t in zip(axs,['R_pooled','R_entropy','R_multi_primary'],'abc',['Pooled model','Entropy model','Multi-mutant model']):
 title(ax,l,t);scatcat(ax,m,'R_product',y);rscale(ax,maxval=5000);rscale(ax,'y',5000);ax.set(xlabel='Product-model R',ylabel=t+' R');diag(ax)
save(fig,'Supplementary_Fig1_Rarity_models','Stored assay-level estimates for product versus pooled, entropy and selected multi-mutant models. Colours follow the five assay categories in the main figures. Missing multi-mutant estimates are omitted; no models were refit. '+SCALE,supp=True)
single=read('validation_single_mutant');cal=read('validation_single_calibration');fig,axs=suppfig();title(axs[0],'a','Single-mutant calibration');axs[0].errorbar(cal.mean_predicted,cal.observed,yerr=[cal.observed-cal.ci_lower,cal.ci_upper-cal.observed],fmt='o',color=INK,ms=3,lw=.8);axs[0].set(xlim=(0,1),ylim=(0,1),xlabel='Mean predicted probability',ylabel='Observed functional fraction');diag(axs[0])
for ax,l,col,t in [(axs[1],'b','auc','Assay discrimination'),(axs[2],'c','brier_skill','Brier skill')]:title(ax,l,t);rain(ax,single.rename(columns={'assay_category':'assay_type'}),col,labels=False);ax.set_xlabel(col.replace('_',' ').upper() if col=='auc' else 'Brier skill score')
axs[2].set_xscale('symlog',linthresh=1,linscale=1);axs[2].set_xticks([-1000000,-1000,-1,0,1],[r'$-10^6$',r'$-10^3$','−1','0','1']);axs[2].tick_params(axis='x',labelsize=7);axs[2].set_xlabel('Brier skill (symmetric log scale)')
save(fig,'Supplementary_Fig2_Single_mutant_validation','a, Stored pooled calibration bins and confidence intervals. b, Stored assay AUCs. c, Stored assay Brier skill scores on a symmetric logarithmic axis (linear between −1 and 1), retaining the extreme negative value. Points are assays and bars/circles show descriptive IQRs/medians, with no new validation or interval estimation.',supp=True)
multi=read('validation_multimutant');mc=read('validation_multimutant_calibration');cv=read('validation_decay_cv');fig,axs=suppfig();title(axs[0],'a','Multi-mutant calibration');axs[0].errorbar(mc.mean_predicted,mc.observed,yerr=[mc.observed-mc.ci_lower,mc.ci_upper-mc.observed],fmt='o',ms=2.5,color=INK,lw=.6,alpha=.65);axs[0].set(xlim=(0,1),ylim=(0,1),xlabel='Mean predicted probability',ylabel='Observed functional fraction');diag(axs[0]);title(axs[1],'b','Assay discrimination');rain(axs[1],multi.rename(columns={'assay_category':'assay_type'}),'auc',labels=False);axs[1].set_xlabel('AUC');title(axs[2],'c','Leave-one-depth-out prediction');axs[2].scatter(cv.predicted,cv.observed,s=8,color=GREY,alpha=.5);axs[2].set(xlim=(0,1),ylim=(0,1),xlabel='Predicted functional fraction',ylabel='Observed functional fraction');diag(axs[2])
save(fig,'Supplementary_Fig3_Multi_mutant_validation','a, Stored multi-mutant calibration bins by depth with existing confidence intervals. b, Assay AUC distributions. c, Stored leave-one-depth-out predictions for the previously fitted decay models, including all model records. No validation was rerun.',supp=True)
fig,axs=suppfig();title(axs[0],'a','Substitution coverage');rain(axs[0],p,'substitution_coverage',labels=False);axs[0].set_xlabel('Substitution coverage');title(axs[1],'b','Interval width and coverage');q=p.copy();q['width']=q.R_ci_upper-q.R_ci_lower;scatcat(axs[1],q,'substitution_coverage','width','assay_type');rscale(axs[1],'y',5000);axs[1].set(xlabel='Substitution coverage',ylabel='Full-length R interval width');title(axs[2],'c','Uncertainty and estimate');scatcat(axs[2],q,'R_full','width','assay_type');rscale(axs[2],maxval=5000);rscale(axs[2],'y',5000);axs[2].set(xlabel='Full-length R',ylabel='Full-length R interval width')
save(fig,'Supplementary_Fig4_Coverage_and_uncertainty','Primary protein coverage and stored interval widths. a, Substitution coverage by category. b, Interval width versus substitution coverage. c, Interval width versus point estimate. These intervals reflect the uncertainty represented in the completed analysis and do not include all structural extrapolation uncertainty. '+SCALE,supp=True)
fig,axs=suppfig()
for ax,l,x,y,t,xlab,ylab in [(axs[0],'a','R_region','R_full','Region and full length','Region R','Full-length R'),(axs[1],'b','n_unmeasured_full','R_full','Unmeasured positions','Unmeasured full-length positions','Full-length R'),(axs[2],'c','extrapolation_horizon','R_per_residue','Extrapolation horizon','Stored extrapolation horizon','Per-residue R/L')]:
 title(ax,l,t);scatcat(ax,p,x,y,'assay_type');ax.set(xlabel=xlab,ylabel=ylab)
 if x in ['R_region','n_unmeasured_full']:rscale(ax,maxval=5000)
 if y=='R_full':rscale(ax,'y',5000)
 if x=='extrapolation_horizon':ax.set_xscale('log')
save(fig,'Supplementary_Fig5_Extrapolation','Stored primary-protein region/full-length estimates, numbers of unmeasured full-length positions and extrapolation horizons. No extrapolation was recomputed. Colours follow assay category. '+SCALE,supp=True)
fig,axs=suppfig();title(axs[0],'a','Primary and percentile definitions');axs[0].scatter(tr.q25,tr.primary,s=10,color=GREY,alpha=.55);rscale(axs[0],maxval=5000);rscale(axs[0],'y',5000);axs[0].set(xlabel='R(q25)',ylabel='Primary R');diag(axs[0]);title(axs[1],'b','Assay-level threshold sensitivity');tmp=ts.pivot(index='assay_id',columns='threshold_label',values='R_full').reset_index().merge(ts[['assay_id','assay_category']].drop_duplicates(),on='assay_id');tmp['delta']=tmp.q75-tmp.q10;rain(axs[1],tmp.rename(columns={'assay_category':'assay_type'}),'delta',labels=False);rscale(axs[1],maxval=5000);axs[1].set_xlabel('R(q75) − R(q10)');title(axs[2],'c','Within-protein assay variation');aa=read('rarity_exponents_assay_level');aa=aa[aa.rarity_model=='product'];counts=aa.groupby('uniprot_id').size();dup=aa[aa.uniprot_id.isin(counts[counts>1].index)];
for _,g in dup.groupby('uniprot_id'):
 r=g.R_full.to_numpy();axs[2].plot([r.min(),r.max()],[len(g),len(g)],lw=.7,color=GREY,alpha=.6);axs[2].scatter(r,np.full(len(r),len(g))+rng.uniform(-.09,.09,len(r)),s=8,color=COL.get(g.assay_type.iloc[0],INK),alpha=.7)
rscale(axs[2],maxval=5000);axs[2].set(xlabel='Assay-level full-length R',ylabel='Eligible assays per protein')
save(fig,'Supplementary_Fig6_Threshold_and_assay_details','a, Primary versus q25 estimates show that supplied labels need not occupy a fixed position in the percentile series. b, Sensitivity across all stored eligible assays, with category median/IQR. c, Individual product estimates for proteins with multiple eligible assays; horizontal spans show within-protein minima/maxima, and vertical jitter separates points. '+SCALE,supp=True)

# A contact sheet made only from final rendered figures.
files=sorted((OUT/'main').glob('*.png')); thumbs=[]
for f in files:
 im=Image.open(f).convert('RGB');im.thumbnail((1000,1000));tile=Image.new('RGB',(1060,1080),'#F0F1F2');tile.paste(im,((1060-im.width)//2,45));ImageDraw.Draw(tile).text((25,20),f.stem,fill=INK);thumbs.append(tile)
sheet=Image.new('RGB',(3180,2160),'#F0F1F2')
for i,im in enumerate(thumbs):sheet.paste(im,((i%3)*1060,(i//3)*1080))
sheet.save(OUT/'Main_figures_contact_sheet.png')
(OUT/'FIGURE_CAPTIONS.md').write_text('# Figure captions\n\n'+'\n\n'.join('## '+n+'\n\n'+c for n,c in CAPS)+'\n')
(OUT/'source_checksums.json').write_text(json.dumps(SOURCES,indent=2)+'\n')
for filename, meta in SOURCES.items():
 assert hashlib.sha256((TABLE/filename).read_bytes()).hexdigest()==meta['sha256'], 'Source changed: '+filename
print('Rendered',len(CAPS),'figures. Source table checksums recorded; no analysis modules imported.')
