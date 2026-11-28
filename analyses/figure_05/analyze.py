"""Produce the Figure 6 tables from archived depth summaries and class aggregates."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize
from scipy.special import xlogy

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / 'data/figure_inputs/figure_05'
GFP = 'GFP_AEQVI_Sarkisyan_2016'
GCN = 'GCN4_YEAST_Staller_2018'
LABELS = dict(zip(['CAPSD', 'D7PM05', 'F7YBW8', 'GCN4', 'GFP',
                   'HIS7', 'PHOT', 'Q6WV12', 'Q8WTC7'],
                  ['AAV2 capsid', 'cgreGFP', 'ParD3', 'Gcn4', 'avGFP',
                   'His3', 'CreiLOV', 'ppluGFP2', 'amacGFP']))
TOL = 1e-10


def name(assay):
    return LABELS.get(assay.split('_')[0], assay)


def read(name):
    return pd.read_csv(TABLE / f'{name}.csv')


def save(data, filename):
    pd.DataFrame(data).to_csv(TABLE / f'{filename}.csv', index=False)


def rarity(frame):
    result = frame.copy()
    observed = result.observed.where(result.observed.gt(0))
    prediction = result.mean_predicted.where(result.mean_predicted.gt(0))
    result['r_observed'] = -np.log10(observed)
    result['r_predicted'] = -np.log10(prediction)
    result['delta_r'] = result.r_observed - result.r_predicted
    zero = result.n_functional.eq(0)
    result['zero_upper_p95'] = np.where(zero, -np.expm1(np.log(.05)/result.n), np.nan)
    result['zero_lower_delta95'] = np.log10(prediction / result.zero_upper_p95)
    return result


def likelihood(group, start_slope):
    """Binomial working likelihood with a log link and explicit probability constraints."""
    k = group.depth.to_numpy()
    center = k.mean()
    span = np.ptp(k)
    design = np.column_stack([np.ones(len(k)), (k-center)/span])
    base = np.log(group.mean_predicted.to_numpy())
    y = group.n_functional.to_numpy()
    n = group.n.to_numpy()
    if y.sum() == 0 or y.sum() == n.sum():
        return dict(count_fit_status='all failures or all passes')
    scale = n.sum()
    ln10 = np.log(10)

    def fit_loss(beta):
        logp = np.minimum(base - ln10 * (design @ beta), -1e-12)
        failp = -np.expm1(logp)
        loss = -(np.dot(y, logp) + xlogy(n-y, failp).sum())
        grad = ln10 * (design.T @ (y - (n-y)*np.exp(logp)/failp))
        return loss/scale, grad/scale

    limit = (base + 1e-12)/ln10
    beta0 = np.array([0., start_slope*span])
    beta0[0] = np.max(limit - design[:, 1]*beta0[1]) + .05
    fit = minimize(fit_loss, beta0, jac=True, method='SLSQP',
                   constraints={'type':'ineq', 'fun':lambda beta: design @ beta-limit,
                                'jac':lambda beta: design},
                   options={'ftol':1e-13, 'maxiter':500})
    if not fit.success or (design @ fit.x-limit).min() < -1e-8:
        return dict(count_fit_status=f'optimizer {fit.message}')
    ic, b = fit.x
    b /= span
    logp = np.minimum(base-ln10*(ic+b*(k-center)), -1e-12)
    saturated = xlogy(y, y/n).sum() + xlogy(n-y, (n-y)/n).sum()
    return dict(count_fit_status='boundary' if logp.max() > -1e-7 else 'converged',
                count_slope=b, count_intercept=ic-b*center,
                count_deviance=2*(saturated + scale*fit.fun),
                count_deviance_df=len(k)-2)


def fit_group(g, key, omitted, adjacent):
    g = rarity(g.sort_values('depth'))
    finite = g.dropna(subset=['delta_r'])
    x, y = finite.depth.to_numpy(), finite.delta_r.to_numpy()
    row = dict(**key, n_depths=len(g), n_finite=len(finite), n_zero=int(g.n_functional.eq(0).sum()),
               depths=','.join(map(str, g.depth)), min_depth=g.depth.min(),
               max_depth=g.depth.max(), records=g.n.sum())
    if len(x) >= 2:
        fit = stats.linregress(x, y)
        t = stats.t.ppf(.975, len(x)-2) if len(x) >= 3 else np.nan
        row.update(slope=fit.slope, intercept=fit.intercept, r_squared=fit.rvalue**2,
                   ci_low=fit.slope-t*fit.stderr, ci_high=fit.slope+t*fit.stderr,
                   finite_min_depth=x[0], finite_max_depth=x[-1],
                   theil_sen=stats.theilslopes(y, x).slope,
                   spearman=stats.spearmanr(x, y).statistic if np.ptp(y) else np.nan,
                   finite_endpoint_change=y[-1]-y[0], finite_endpoint_slope=(y[-1]-y[0])/(x[-1]-x[0]),
                   record_weighted_slope=np.polyfit(x, y, 1, w=np.sqrt(finite.n))[0])
        deletions = []
        for i, depth in enumerate(x):
            if len(x) > 2:
                value = stats.linregress(np.delete(x, i), np.delete(y, i)).slope
                omitted.append(dict(**key, omitted_depth=depth, estimator='finite_OLS', slope=value))
                deletions.append(value)
        if deletions:
            row.update(lodo_low=min(deletions), lodo_high=max(deletions))
        first, last = g.iloc[0], g.iloc[-1]
        width = last.depth-first.depth
        row['supported_endpoint_change'] = last.delta_r-first.delta_r
        row['supported_endpoint_slope'] = row['supported_endpoint_change']/width
        row['supported_endpoint_slope_lower'] = (last.zero_lower_delta95-first.delta_r)/width
        row['supported_endpoint_slope_upper'] = (last.delta_r-first.zero_lower_delta95)/width
        if 'delete_site_observed_min' in finite and finite.delete_site_observed_min.notna().all():
            coeff = (x-x.mean()) / np.sum((x-x.mean())**2)
            # Rectangular propagation is conservative relative to jointly deleting one site.
            low = np.log10(finite.delete_site_predicted_min/finite.delete_site_observed_max)
            with np.errstate(divide='ignore'):
                high = np.log10(finite.delete_site_predicted_max/finite.delete_site_observed_min)
            pos, neg = coeff > 0, coeff < 0
            row['site_envelope_low'] = np.dot(coeff[pos],low[pos]) + np.dot(coeff[neg],high[neg])
            row['site_envelope_high'] = np.dot(coeff[pos],high[pos]) + np.dot(coeff[neg],low[neg])
    for first, last in zip(g.itertuples(), list(g.itertuples())[1:]):
        change = last.delta_r-first.delta_r
        adjacent.append(dict(**key, depth_from=first.depth, depth_to=last.depth,
                             consecutive=last.depth-first.depth==1,
                             change=change, change_per_substitution=change/(last.depth-first.depth),
                             lower_bound=(last.zero_lower_delta95-first.delta_r),
                             upper_bound=(last.delta_r-first.zero_lower_delta95)))
    row.update(likelihood(g, row.get('slope',0.)))
    count_deletions = []
    for index, depth in zip(g.index, g.depth):
        without = likelihood(g.drop(index), row.get('slope',0.))
        count_deletions.append(without.get('count_slope', np.nan))
        omitted.append(dict(**key, omitted_depth=depth, estimator='count', **without))
    valid = np.asarray(count_deletions)
    valid = valid[np.isfinite(valid)]
    if valid.size:
        row.update(count_lodo_low=min(valid), count_lodo_high=max(valid),
                   count_lodo_valid=len(valid))
    row['direction'] = ('restrictive' if row.get('slope',0)>TOL else
                        'compensatory' if row.get('slope',0)<-TOL else
                        'flat' if 'slope' in row else 'unidentified')
    row['working_interval_crosses_zero'] = row.get('ci_low',1) <= 0 <= row.get('ci_high',-1)
    row['sign_changes_on_deletion'] = row.get('lodo_low',0)<0<row.get('lodo_high',0)
    return row


def aggregate(group, key):
    means = group.groupby('protein').slope.mean().dropna().to_numpy()
    slopes = group.slope.dropna().to_numpy()
    n = len(means)
    if not n:
        return dict(**key, n_assays=len(group), n_proteins=0)
    rng = np.random.default_rng(6913)
    means_draw = rng.choice(means, (20000,n), replace=True).mean(axis=1)
    values = [g.slope.dropna().to_numpy() for _,g in group.groupby('protein') if g.slope.notna().any()]
    indices = rng.integers(0,n,size=(20000,n))
    if all(len(v)==1 for v in values):
        median_draw = np.median(means[indices], axis=1)
    else:
        median_draw = [np.median(np.concatenate([values[i] for i in row])) for row in indices]
    positive, negative = sum(slopes>TOL), sum(slopes< -TOL)
    return dict(**key, n_assays=len(group), n_proteins=n, positive=positive, negative=negative,
                flat=len(slopes)-positive-negative, unidentified=len(group)-len(slopes),
                lodo_sign_changes=int(group.sign_changes_on_deletion.sum()),
                working_intervals_cross_zero=int(group.working_interval_crosses_zero.sum()),
                median_assay=np.median(slopes), median_low=np.quantile(median_draw,.025),
                median_high=np.quantile(median_draw,.975), mean_assay=np.mean(slopes),
                mean_protein=means.mean(), mean_low=np.quantile(means_draw,.025) if n>1 else np.nan,
                mean_high=np.quantile(means_draw,.975) if n>1 else np.nan,
                record_weighted_mean=np.average(group.dropna(subset=['slope']).slope,
                                                weights=group.dropna(subset=['slope']).records),
                sign_p=stats.binomtest(sum(means>TOL),sum(abs(means)>TOL)).pvalue if sum(abs(means)>TOL) else np.nan,
                all_four_positive=((group[['slope','theil_sen','finite_endpoint_slope','count_slope']]>TOL).all(axis=1)).sum(),
                all_four_negative=((group[['slope','theil_sen','finite_endpoint_slope','count_slope']]< -TOL).all(axis=1)).sum())


def main():
    depth = read('S13_Multisubstitution_depth')
    save(rarity(depth), 'Depth_rarity_all')
    save(rarity(depth[depth.n_functional.eq(0)]), 'Zero_retention')
    metadata = read('Redesign_Assay_Eligibility')
    classes = read('Gcn4_class_predictions').assign(assay_id=GCN, uniprot_id='GCN4_YEAST')
    primary_series = depth[~(depth.assay_id.eq(GCN)&depth.depth.gt(6))]
    exact = primary_series[primary_series.n_all_singles_measured.gt(0)].copy()
    exact_passes = exact.observed_complete*exact.n_all_singles_measured
    np.testing.assert_allclose(exact_passes, np.round(exact_passes), atol=1e-7)
    exact = exact.assign(n=exact.n_all_singles_measured, observed=exact.observed_complete,
                         mean_predicted=exact.predicted_complete, n_functional=exact_passes.round().astype(int))
    exact = exact.drop(columns=[c for c in exact if c.startswith('delete_site_')])
    fits, omitted, adjacent, inventory = [], [], [], []
    for minimum in (25,100,250):
        series = {'unfiltered':depth, 'design_aware':primary_series, 'exact_singles':exact,
                  'common_3_to_5':primary_series.query('3 <= depth <= 5'),
                  'Gcn4_high_block':depth.query('assay_id == @GCN and depth >= 31'),
                  'fluorescence_only':primary_series.query("assay_category == 'Activity'"),
                  'Somermeyer_only':primary_series[primary_series.assay_id.str.contains('Somermeyer')]}
        for library, frame in classes.groupby('library_class'):
            series[f'Gcn4_{library}'] = frame
        for scenario, frame in series.items():
            for assay, group in frame.groupby('assay_id'):
                g = group[group.n.ge(minimum)]
                key = dict(scenario=scenario, minimum=minimum, assay_id=assay,
                           label=name(assay), protein=group.uniprot_id.iloc[0])
                inventory.append(dict(**key,n_depths=len(g),eligible=len(g)>=3,
                                      depths=','.join(map(str,g.depth))))
                if len(g)>=3:
                    fits.append(fit_group(g,key,omitted,adjacent))
    slopes = pd.DataFrame(fits)
    primary = slopes.query("scenario == 'design_aware' and minimum == 100").copy()
    assert len(primary)==9 and primary.slope.notna().all()
    assert set(primary.assay_id)==set(metadata.loc[metadata.depths_ge_100.ge(3),'assay_id'])
    assert metadata.depths_ge_100.ge(4).sum()==8
    save(metadata[metadata.assay_id.isin(primary.assay_id)],'Nine_landscape_metadata')
    supported = rarity(depth[depth.assay_id.isin(primary.assay_id)&depth.n.ge(100)])
    supported['primary_fit_depth'] = ~((supported.assay_id==GCN)&(supported.depth>6))
    save(supported, 'Nine_landscape_depths')
    save(slopes, 'Slope_sensitivity')
    save(primary, 'Primary_slopes')
    save(omitted, 'Leave_one_depth_out')
    save(adjacent, 'Adjacent_depth_changes')
    save(inventory, 'Eligibility_by_scenario')
    aggs = [aggregate(g, dict(scenario=s, minimum=m))
            for (s,m),g in slopes.groupby(['scenario','minimum'])]
    for protein in primary.protein:
        aggs.append(aggregate(primary[primary.protein.ne(protein)],
                              dict(scenario=f'omit_{protein}',minimum=100)))
    study = primary.assign(protein=primary.assay_id.str.extract(r'(Somermeyer|Aakre|Chen|Pokusaeva|Sarkisyan|Sinai|Staller)',expand=False))
    aggs.append(aggregate(study,dict(scenario='study_cluster',minimum=100)))
    save(aggs, 'Aggregate_slopes')
    # Additional common depth contrast preserves all nine at 100 records per endpoint.
    common = rarity(primary_series[primary_series.assay_id.isin(primary.assay_id)].query('n >= 100 and depth in [3,4]'))
    common = common.pivot(index='assay_id',columns='depth',values='delta_r')
    contrast = (common[4]-common[3]).rename('delta_r_change').reset_index()
    save(contrast, 'Common_depth_3_to_4')
    assert len(contrast)==9 and contrast.delta_r_change.notna().all()


if __name__ == '__main__':
    main()
