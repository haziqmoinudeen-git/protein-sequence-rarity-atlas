# SPDX-License-Identifier: MIT
"""Build S14 from published S13 and source-anchored continuous scores."""
import argparse
from hashlib import sha256
from itertools import product
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np
import pandas as pd

from analyse_multisubstitution import GFP, bootstrap_proteins, parse_variant, report_rates, sign_p

ROOT = Path(__file__).resolve().parents[1]
SUP = ROOT / 'manuscript_final/supplementary'
GB1 = 'SPG1_STRSG_Olson_2014'
CREILOV = 'PHOT_CHLRE_Chen_2023'
HIS3 = 'HIS7_YEAST_Pokusaeva_2019'
MINIMUMS = [25, 100, 250]


def read_s13(name):
    return pd.read_csv(SUP / f'S13_Multisubstitution_{name}.csv')


def verify_s13():
    d = read_s13('depth')
    legacy = SUP/'S12_Multimutant_validation_depth.csv'
    previous = pd.read_csv(legacy if legacy.is_file() else ROOT/'data/discussion/validation_multimutant_by_depth.csv')
    index = ['assay_id', 'depth']
    a,b = [x.set_index(index).sort_index()[['n','observed','mean_predicted']] for x in (d,previous)]
    pd.testing.assert_frame_equal(a,b,rtol=1e-11,atol=1e-11)
    double = read_s13('doubles')
    check = double[double.assay_id.eq(GFP)].set_index(['passing_singles','DMS_score_bin']).n
    exact = pd.read_csv(ROOT/'data/discussion/gfp_double_counts.csv').set_index(check.index.names).n
    pd.testing.assert_series_equal(check,exact)
    overall = read_s13('overall').query("scope == 'All' and weighting == 'Variant records'").iloc[0]
    np.testing.assert_allclose([d.n.sum(), d.n_functional.sum()/d.n.sum(),
                                np.average(d.mean_predicted,weights=d.n)],
                               [overall.n,overall.observed,overall.mean_predicted])


def group_estimates(g, fields):
    protein = g.groupby('uniprot_id')[fields].mean()
    return [('Variant records',np.average(g[fields],weights=g.n,axis=0)),
            ('Assays',g[fields].mean().to_numpy()),('Proteins',protein.mean().to_numpy())]


def depth_comparisons(d):
    rows, changes = [], []
    for depth,g in d.groupby('depth'):
        for weight,(o,p) in group_estimates(g,['observed','mean_predicted']):
            rows.append(dict(scope='All available', minimum_records=0, depth_from=np.nan,
                             depth_to=np.nan,depth=depth,weighting=weight,n_assays=len(g),
                             n_proteins=g.uniprot_id.nunique(),**report_rates(g.n.sum(),o,p)))
    filters = {'All':d.assay_id.notna(),'Exclude GFP':d.assay_id.ne(GFP),
               'Exclude CreiLOV':d.assay_id.ne(CREILOV),
               'Exclude Activity':d.assay_category.ne('Activity'),
               'Activity only':d.assay_category.eq('Activity'),
               'Exclude GFP and CreiLOV':~d.assay_id.isin([GFP,CREILOV])}
    for minimum,end,(scope,mask) in product(MINIMUMS,[4,5,8],filters.items()):
        x = d[mask & d.n.ge(minimum) & d.depth.between(2,end)]
        assays = x.groupby('assay_id').depth.nunique()
        g = x[x.assay_id.isin(assays[assays.eq(end-1)].index)]
        if g.empty:
            continue
        for depth,part in g.groupby('depth'):
            for weight,(o,p) in group_estimates(part,['observed','mean_predicted']):
                rows.append(dict(scope=scope,minimum_records=minimum,depth_from=2,depth_to=end,
                                 depth=depth,weighting=weight,n_assays=len(part),
                                 n_proteins=part.uniprot_id.nunique(),**report_rates(part.n.sum(),o,p)))
        shifts = g.pivot(index=['assay_id','uniprot_id'],columns='depth',values='signed_gap_pp')
        diff = (shifts[end]-shifts[2]).groupby('uniprot_id').mean()
        lo,hi = bootstrap_proteins(diff)
        for key, value in diff.items():
            changes.append(dict(scope=scope,minimum_records=minimum,depth_from=2,depth_to=end,
                                uniprot_id=key,change_pp=value,n_proteins=len(diff),
                                mean_protein_change_pp=diff.mean(),ci_lower=lo,ci_upper=hi,
                                protein_sign_p=sign_p(diff)))
    return pd.DataFrame(rows),pd.DataFrame(changes)


def binary_tables(assays, contingency):
    p = contingency.pivot(index='assay_id',columns=['passing_singles','DMS_score_bin'],values='n')
    rows = []
    for ident in p.index:
        count = p.loc[ident]
        losses, retentions = count[2,0], count[0,1]+count[1,1]
        n_both, n_other = count[2].sum(),count[0].sum()+count[1].sum()
        n = n_both+n_other
        loss_rate = losses/n_both if n_both else np.nan
        retention_rate = retentions/n_other if n_other else np.nan
        rows.append(dict(assay_id=ident,n=n,n_both=n_both,n_other=n_other,losses=losses,
                         retentions=retentions,loss_rate=loss_rate,retention_rate=retention_rate,
                         conditional_gap_pp=100*(loss_rate-retention_rate),net_deficit=losses-retentions,
                         net_deficit_pp=100*(losses-retentions)/n if n else np.nan))
    keys = assays[['assay_id','uniprot_id','assay_category']]
    a = pd.DataFrame(rows).merge(keys,on='assay_id',validate='one_to_one')
    two_largest = assays.nlargest(2,'n').assay_id
    summaries = []
    protein_details = []
    for scope, g in [('All',a),('Exclude GFP',a[a.assay_id.ne(GFP)]),
                     ('Exclude two largest',a[~a.assay_id.isin(two_largest)]),
                     ('Exclude GFP and two largest',a[~a.assay_id.isin([GFP,*two_largest])])]:
        for metric in ['net_deficit_pp','conditional_gap_pp','loss_rate','retention_rate']:
            h = g[g[metric].notna()]
            prot = h.groupby('uniprot_id')[metric].mean()
            if metric in ['net_deficit_pp','conditional_gap_pp']:
                for key,v in prot.items():
                    protein_details.append(dict(scope=scope,metric=metric,uniprot_id=key,value=v))
            record = {
                'net_deficit_pp':lambda:100*h.net_deficit.sum()/h.n.sum(),
                'loss_rate':lambda:h.losses.sum()/h.n_both.sum(),
                'retention_rate':lambda:h.retentions.sum()/h.n_other.sum(),
                'conditional_gap_pp':lambda:100*(h.losses.sum()/h.n_both.sum()-h.retentions.sum()/h.n_other.sum()),
            }[metric]()
            lo,hi = bootstrap_proteins(prot)
            for weighting,value in [('Variant records',record),('Assays',h[metric].mean()),('Proteins',prot.mean())]:
                summaries.append(dict(scope=scope,metric=metric,weighting=weighting,value=value,
                                      n_assays=len(h),n_proteins=len(prot),n=h.n.sum(),
                                      n_positive=h[metric].gt(0).sum(),n_negative=h[metric].lt(0).sum(),
                                      n_protein_positive=prot.gt(0).sum(),n_protein_negative=prot.lt(0).sum(),
                                      protein_sign_p=sign_p(prot),
                                      ci_lower=lo if weighting=='Proteins' else np.nan,
                                      ci_upper=hi if weighting=='Proteins' else np.nan))
    return a,pd.DataFrame(summaries),pd.DataFrame(protein_details)


def checksum(path, registered):
    expected = dict(line.split()[::-1] for line in (ROOT/'data/input_checksums.sha256').read_text().splitlines())
    if sha256(path.read_bytes()).hexdigest() != expected[registered]:
        raise ValueError(f'Mismatched snapshot input: {path}')


def load_focal(archive, metadata, ident):
    meta = metadata.loc[ident]
    member = next(name for name in archive.namelist() if Path(name).name == meta.DMS_filename)
    with archive.open(member) as source:
        d = pd.read_csv(source,usecols=['mutant','mutated_sequence','DMS_score','DMS_score_bin'])
    d = d[d.DMS_score_bin.isin([0,1]) & np.isfinite(d.DMS_score)].copy()
    single = d[~d.mutant.str.contains(':',na=False)].drop_duplicates('mutant').set_index('mutant')
    double = d[d.mutant.str.count(':').eq(1)].copy()
    toks = double.mutant.str.split(':',expand=True)
    for i,suffix in enumerate(['a','b']):
        double[f'single_{suffix}'] = toks[i]
        double[f'sequence_{suffix}'] = toks[i].map(single.mutated_sequence)
        for column, name in [('DMS_score','score'),('DMS_score_bin','label')]:
            double[f'{name}_{suffix}'] = toks[i].map(single[column])
    double = double.dropna()
    reference = meta.target_seq
    double = double[double.mutant.map(lambda x: len(parse_variant(x,reference)) == 2)]
    return single,double


def expected_score(a,b,wt,base,background=None):
    if background is None:
        return a+b-wt
    signal = (base**a-background)*(base**b-background)/(base**wt-background)
    return np.log(background + signal)/np.log(base)


def classify(y, both, expected, observed, cutoff, margin, censored):
    discordance = y != both
    ambiguous = censored | (np.abs(expected-cutoff) <= margin) | (np.abs(observed-cutoff) <= margin)
    expected_pass = expected >= cutoff
    return np.select([~discordance,ambiguous,
                      (y==0)&~expected_pass,(y==1)&expected_pass,y==0],
                     ['Binary agreement','Ambiguous','Expected cumulative loss',
                      'Expected retention','Additional restrictive departure'],
                     default='Additional enhancing departure')


def epistasis(raw_dir, assays):
    metadata = next(raw_dir/name for name in ['DMS_substitutions.csv','DMS_substitutions.txt']
                    if (raw_dir/name).is_file())
    processed = raw_dir/'DMS_ProteinGym_substitutions.zip'
    raw = raw_dir/'substitutions_raw_DMS.zip'
    for path,name in [(metadata,'DMS_substitutions.csv'),(processed,processed.name),(raw,raw.name)]:
        checksum(path,name)
    m = pd.read_csv(metadata).set_index('DMS_id',verify_integrity=True)
    s = pd.read_csv(SUP/'S2_Eligible_assays.csv').set_index('assay_id')
    specs = []
    qualified = {
        GFP:('Additive log10 fluorescence','Experimental WT from depth-zero source record','10.1038/nature17995'),
        GB1:('Additive natural log of relative IgG binding','WT-relative W=1 by definition','10.1016/j.cub.2014.09.072'),
    }
    reasons = {CREILOV:'Imported mean fluorescence; log additivity used in the original study. Matched WT score unavailable in frozen archive.',
               HIS3:'Selection score spans zero; segment-specific normalization and matching WT anchor unresolved.',
               'CAPSD_AAV2S_Sinai_2021':'Included in S13/S14 aggregate binary analysis; continuous analysis unavailable.'}
    for x in assays.assay_id:
        row = s.loc[x]
        reason = reasons.get(x,'No verified common score scale, WT anchor and independent-effects null for this analysis.')
        if 'Somermeyer' in x:
            reason = 'Mean fluorescence has a nonlinear background. Matching WT score unavailable in frozen input.'
        if row.raw_phenotype == 'ddG_ML_float' and row.first_author == 'Tsuboyama':
            qualified[x] = ('Additive stability change in kcal/mol',
                            'Reference-relative ΔΔG; 0 by definition, ProteinGym sign oriented',
                            '10.1038/s41586-023-06328-6')
        null,anchor,doi = qualified.get(x,('','',''))
        notes = {
            GFP:'Log10 fluorescence with background and saturation; archived barcode spread is not an independent replicate SE.',
            GB1:'Natural log of WT-relative enrichment; 0.01 relative binding floor.',
            CREILOV:'Original assay aggregates replicate fluorescence estimates; published model uses log fluorescence.',
            HIS3:'Relative growth selection across orthologue-derived segment libraries.',
        }.get(x,'ProteinGym metadata identifies readout; scale and calibration not independently verified.')
        if row.raw_phenotype == 'ddG_ML_float':
            notes = 'WT-relative stability change in kcal/mol; domain-specific absolute assay bounds unavailable.'
        specs.append(dict(assay_id=x,assay_category=row.assay_category,experimental_phenotype=row.experimental_phenotype,
                          raw_phenotype=row.raw_phenotype,threshold_value=row.functional_threshold,
                          score_limitations=notes,null_model=null,anchor_source=anchor,publication_doi=doi or row.get('publication_doi',''),
                          eligibility_note='' if null else reason))
    with ZipFile(raw) as archive:
        member = next(name for name in archive.namelist() if name.endswith('/'+GFP+'.csv'))
        with archive.open(member) as source:
            gfp_source = pd.read_csv(source,usecols=['numAAMutations','aaSequence',
                    'mean_medianBrightness_per_aaseq','std_medianBrightness_per_aaseq'])
    wt_row = gfp_source[gfp_source.numAAMutations.eq(0)]
    assert len(wt_row) == 1
    assert 'M'+wt_row.aaSequence.item().upper() == m.loc[GFP,'target_seq']
    wt_gfp = wt_row.mean_medianBrightness_per_aaseq.item()
    wt_spread = wt_row.std_medianBrightness_per_aaseq.item()
    quantiles,parts,examples = [],[],[]
    spec = pd.DataFrame(specs).set_index('assay_id')
    with ZipFile(processed) as archive:
        setups = [(GFP,wt_gfp,10.),(GB1,0.,np.e)]
        setups.extend((ident,0.,None) for ident in qualified if ident not in [GFP,GB1])
        for ident,wt,base in setups:
            singles,d = load_focal(archive,m,ident)
            known = read_s13('doubles').query('assay_id == @ident').n.sum()
            if len(d) != known:
                raise ValueError(f'{ident}: continuous joins cover {len(d)} rather than {known} S13 doubles')
            cutoff = float(m.loc[ident,'DMS_binarization_cutoff'])
            spec.loc[ident,'n_evaluable_doubles'] = len(d)
            if d.empty:
                continue
            # Cutoff decomposition requires score orientation and agreement with supplied labels.
            if not np.array_equal((d.DMS_score >= cutoff).to_numpy(),d.DMS_score_bin.to_numpy()):
                raise ValueError(f'{ident}: nominal cutoff does not reproduce double labels')
            if ident == GFP:
                spreads = gfp_source.assign(target='M'+gfp_source.aaSequence.str.upper()).groupby(
                    'target').std_medianBrightness_per_aaseq.median()
                observed_spread = d.mutated_sequence.map(spreads).to_numpy()
                expected_spread = (d.sequence_a.map(spreads)+d.sequence_b.map(spreads)+wt_spread).to_numpy()
                available = np.isfinite(observed_spread)&np.isfinite(expected_spread)
                spec.loc[ident,'n_with_source_spread'] = available.sum()
                spec.loc[ident,'n_discordant_with_source_spread'] = (available & (d.DMS_score_bin != (d.label_a.eq(1) & d.label_b.eq(1)))).sum()
            spec.loc[ident,'reference_score'] = wt
            spec.loc[ident,'reference_score_spread'] = wt_spread if ident==GFP else np.nan
            # The GFP background proxy uses singles only. GB1 has a published floor of ln(0.01).
            floor = (singles.DMS_score.quantile(.025) if ident==GFP else
                     np.log(.01) if ident==GB1 else -np.inf)
            spec.loc[ident,'floor_score'] = floor if np.isfinite(floor) else np.nan
            a,b,y,observed = (d[c].to_numpy() for c in ['score_a','score_b','DMS_score_bin','DMS_score'])
            both = (d.label_a.eq(1)&d.label_b.eq(1)).to_numpy()
            near_floor = np.minimum(np.minimum(a,b),observed) <= floor+1e-10
            positions = np.array([[int(re.search(r'\d+',t)[0]) for t in (a,b)]
                                  for a,b in zip(d.single_a,d.single_b)])
            models = [('Log additive' if base else 'Additive stability change',expected_score(a,b,wt,base),np.zeros(len(d),dtype=bool))]
            if ident == GFP:
                models.append(('Background-adjusted',expected_score(np.maximum(a,floor),np.maximum(b,floor),
                                                                     wt,base,base**floor),near_floor))
            elif ident==GB1:
                models.append(('Floor-censored',expected_score(a,b,wt,base),near_floor))
            else:
                # The empirical support is a sensitivity screen, not a calibrated assay floor.
                pooled = np.r_[singles.DMS_score, observed]
                lower,upper = pooled.min()+.25,pooled.max()-.25
                prediction = expected_score(a,b,wt,base)
                edge = np.logical_or.reduce([(v<=lower)|(v>=upper) for v in [a,b,observed,prediction]])
                models.append(('Interior stability scores',prediction,edge))
            for model,pred,excluded in models:
                residual=observed-pred
                scored=~excluded
                vals=residual[scored]
                n=vals.size
                if not n:
                    continue
                # Site deletions are sensitivity bounds, not independent-variant inference.
                means=[residual[mask].mean() for site in np.unique(positions)
                       if (mask:=scored & (positions!=site).all(axis=1)).sum()>=n/2]
                for effect in ([1.25,1.5,2.0] if base else [.25,.5,1.0]):
                    fold = effect if base else np.nan
                    bound = np.log(fold)/np.log(base) if base else effect
                    q05,q25,median,q75,q95=np.quantile(vals,[.05,.25,.5,.75,.95])
                    quantiles.append(dict(assay_id=ident,null_model=model,n=n,reference_score=wt,
                                          fold_cut=fold,effect_cut=bound,effect_unit='Native log units' if base else 'kcal/mol',n_excluded=len(d)-n,
                                          mean_residual=vals.mean(),median_residual=median,
                                          q05_residual=q05,q25_residual=q25,q75_residual=q75,q95_residual=q95,
                                          n_negative=(vals < -1e-10).sum(),n_positive=(vals > 1e-10).sum(),
                                          n_substantial_negative=(vals<=-bound).sum(),n_substantial_positive=(vals>=bound).sum(),
                                          negative_fraction=(vals < -1e-10).mean(),positive_fraction=(vals > 1e-10).mean(),
                                          substantial_negative_fraction=(vals<=-bound).mean(),
                                          substantial_positive_fraction=(vals>=bound).mean(),
                                          delete_site_mean_min=min(means,default=np.nan),
                                          delete_site_mean_max=max(means,default=np.nan)))
                for sensitivity in ([1.0,1.1,1.25] if base else [0.,.1,.25]):
                    margin_fold = sensitivity if base else np.nan
                    margin = np.log(margin_fold)/np.log(base) if base else sensitivity
                    classes=classify(y,both,pred,observed,cutoff,margin,near_floor|excluded)
                    for expected_both in [True,False]:
                        discord=(y!=both)&(both==expected_both)
                        for label,count in pd.Series(classes[discord]).value_counts().items():
                            parts.append(dict(assay_id=ident,null_model=model,margin_fold=margin_fold,margin_score=margin,
                                              uncertainty_rule='Cutoff margin',both_singles_pass=expected_both,classification=label,n=count,
                                              n_discordant=discord.sum(),conditional_fraction=count/discord.sum()))
                    if ident==GFP and model=='Log additive' and margin_fold==1.1:
                        spread_ambiguous = (
                            ~np.isfinite(observed_spread) | ~np.isfinite(expected_spread) |
                            (abs(observed-cutoff)<=observed_spread) |
                            (abs(pred-cutoff)<=expected_spread))
                        for expected_both in [True,False]:
                            discord=(y!=both)&(both==expected_both)
                            categories=np.where(spread_ambiguous,'Ambiguous',classes)
                            for label,count in pd.Series(categories[discord]).value_counts().items():
                                parts.append(dict(assay_id=ident,null_model=model,margin_fold=margin_fold,
                                                  margin_score=margin,uncertainty_rule='Cutoff margin and source spread',
                                                  both_singles_pass=expected_both,classification=label,n=count,
                                                  n_discordant=discord.sum(),conditional_fraction=count/discord.sum()))
                        z=d.assign(expected_score=pred,residual=residual,classification=classes)
                        for label,g in z[classes!='Binary agreement'].groupby('classification'):
                            for row in g.iloc[g.residual.abs().to_numpy().argsort()[::-1][:2]].itertuples():
                                examples.append(dict(assay_id=ident,mutant=row.mutant,single_a=row.single_a,
                                                     single_b=row.single_b,score_a=row.score_a,score_b=row.score_b,
                                                     expected_score=row.expected_score,double_score=row.DMS_score,
                                                     threshold_value=cutoff,residual=row.residual,classification=label))
    return spec.reset_index(),pd.DataFrame(quantiles),pd.DataFrame(parts),pd.DataFrame(examples)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw-dir',required=True,type=Path)
    parser.add_argument('--output-dir',default=SUP,type=Path)
    args=parser.parse_args()
    verify_s13()
    assays=read_s13('assays')
    depth,changes=depth_comparisons(read_s13('depth'))
    binary,summary,proteins=binary_tables(assays,read_s13('doubles'))
    scales,residuals,thresholds,examples=epistasis(args.raw_dir,assays)
    args.output_dir.mkdir(parents=True,exist_ok=True)
    for name,table in dict(depth=depth,fixed_changes=changes,binary=binary,binary_summary=summary,
                           binary_proteins=proteins,score_models=scales,residuals=residuals,
                           threshold_crossing=thresholds,examples=examples).items():
        table.to_csv(args.output_dir/f'S14_Quantitative_epistasis_{name}.csv',index=False)


if __name__=='__main__':
    main()
