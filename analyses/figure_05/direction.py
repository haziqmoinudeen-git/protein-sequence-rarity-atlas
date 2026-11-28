"""Depth-specific directional bias, with fixed-cohort and protein-level contrasts."""
import itertools

import numpy as np
import pandas as pd

from analyze import GCN, read, save
from protein_rarity.multisubstitution import observations, classify, summarize, contrast

TOLERANCES = (0., .01, .025)
WINDOWS = ((3,4), (3,6), (3,8), (3,10))
METRICS = ('cumulative', 'marginal')












def main():
    raw = read('S13_Multisubstitution_depth')
    raw = raw[raw.assay_id.isin(read('Primary_slopes').assay_id)]
    series = {'design_aware':raw[~(raw.assay_id.eq(GCN)&raw.depth.gt(6))], 'unfiltered':raw}
    all_obs, summaries, contrasts, cohorts = [], [], [], []
    for design, frame in series.items():
        for minimum in (25,100,250):
            obs = observations(frame[frame.n.ge(minimum)])
            for neutral_band in TOLERANCES:
                data = classify(obs,neutral_band)
                key = dict(design=design,minimum=minimum,neutral_band=neutral_band)
                all_obs.append(data.assign(**key))
                fixed = {}
                for start, stop in WINDOWS:
                    complete = (data.query("metric=='cumulative' and @start<=depth<=@stop")
                                .groupby('assay_id').depth.nunique())
                    members = complete[complete.eq(stop-start+1)].index
                    cohort = f'fixed_{start}_{stop}'
                    cohorts.extend(dict(**key,cohort=cohort,assay_id=x) for x in members)
                    fixed[cohort] = data[data.assay_id.isin(members)&data.depth.between(start,stop)
                                         & (data.metric.eq('cumulative')|data.depth.gt(start))]
                for cohort, subset in {'all':data,**fixed}.items():
                    for metric in METRICS:
                        use = subset[subset.metric.eq(metric)]
                        meta = dict(**key,cohort=cohort,metric=metric)
                        for depth, group in use.groupby('depth'):
                            summaries.append(dict(**meta,depth=depth,**summarize(group)))
                        ends = np.sort(use.depth.unique())
                        if cohort!='all' and len(ends)>=2:
                            lo,hi = ends[[0,-1]]
                            linear = (ends-ends.mean())/np.sum((ends-ends.mean())**2)
                            for label, coeff in [('endpoint',{int(lo):-1,int(hi):1}),
                                                  ('linear',dict(zip(ends,linear)))]:
                                cells = use[use.depth.isin(coeff)]
                                contrasts.extend(dict(**meta,method=label,from_depth=lo,to_depth=hi,
                                                      **contrast(cells,coeff,outcome))
                                                 for outcome in ('bias','restrictive_fraction'))
                        if cohort=='all':
                            for k in ends:
                                cells = use[use.depth.isin([k-1,k])]
                                counts = cells.groupby('assay_id').depth.nunique()
                                cells = cells[cells.assay_id.isin(counts[counts.eq(2)].index)]
                                if len(cells):
                                    contrasts.extend(dict(**meta,method='adjacent_matched',from_depth=k-1,to_depth=k,
                                                          **contrast(cells,{int(k-1):-1,int(k):1},outcome))
                                                     for outcome in ('bias','restrictive_fraction'))
    cols = ['design','minimum','neutral_band','metric','assay_id','uniprot_id','depth','n',
            'n_functional','mean_predicted','value','lower','upper','category','sign','sign_low','sign_high']
    save(pd.concat(all_obs,ignore_index=True)[cols],'Direction_observations')
    save(summaries,'Direction_depth_summary')
    summary = pd.DataFrame(summaries)
    composition = []
    comparisons = [('fixed_3_4',3,4),('fixed_3_6',3,6),('fixed_3_8',6,8),('fixed_3_10',6,10)]
    for group_key, group in summary.groupby(['design','minimum','neutral_band','metric']):
        for cohort, low, high in comparisons:
            pair = group[group.cohort.isin(['all',cohort])&group.depth.isin([low,high])]
            if len(pair)!=4 or pair.unresolved.any():
                continue
            for outcome in ('bias','restrictive_fraction'):
                values = pair.pivot(index='cohort',columns='depth',values=outcome)
                all_change = values.loc['all',high]-values.loc['all',low]
                matched_change = values.loc[cohort,high]-values.loc[cohort,low]
                composition.append(dict(zip(['design','minimum','neutral_band','metric'],group_key),
                                        cohort=cohort,from_depth=low,to_depth=high,outcome=outcome,
                                        all_change=all_change,fixed_change=matched_change,
                                        composition_difference=all_change-matched_change))
    save(composition,'Direction_composition_comparison')
    save(contrasts,'Direction_matched_contrasts')
    save(cohorts,'Direction_fixed_cohorts')


if __name__ == '__main__':
    main()
