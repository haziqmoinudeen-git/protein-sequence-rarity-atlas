# SPDX-License-Identifier: MIT
"""Position-factorised multisubstitution and consecutive-depth statistics."""
import itertools
import re

import numpy as np
import pandas as pd
from scipy.special import logsumexp

TOKEN = re.compile(r'^([A-Z])(\d+)([A-Z])$')

def parse_variant(annotation, reference):
    """Use the S12 grammar, reference check and distinct-position filter."""
    mutations = []
    for token in annotation.strip().split(':'):
        match = TOKEN.fullmatch(token)
        if not match:
            return ()
        wt, position, alt = match.groups()
        i = int(position) - 1
        if not 0 <= i < len(reference) or reference[i] != wt or wt == alt:
            return ()
        mutations.append((i, alt))
    if len({i for i, _ in mutations}) != len(mutations):
        return ()
    return tuple(sorted(mutations))

def report_rates(n, observed, predicted):
    return dict(n=n, observed=observed, mean_predicted=predicted,
                signed_gap_pp=100 * (predicted - observed),
                absolute_gap_pp=100 * abs(predicted - observed),
                predicted_to_observed=predicted / observed if observed > 0 else np.nan)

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

def observations(frame):
    out = rarity(frame).sort_values(['assay_id','depth'])
    out['value'] = out.delta_r
    out['lower'] = out.delta_r.fillna(out.zero_lower_delta95)
    out['upper'] = out.delta_r.fillna(np.inf)
    out['metric'] = 'cumulative'
    grouped = out.groupby('assay_id')
    prior = grouped[['depth','value','lower','upper']].shift()
    consecutive = out.depth.eq(prior.depth+1)
    marginal = out.loc[consecutive].copy()
    before = prior.loc[consecutive]
    marginal['value'] -= before.value
    marginal['lower'] -= before.upper
    marginal['upper'] -= before.lower
    marginal['metric'] = 'marginal'
    return pd.concat([out,marginal], ignore_index=True)

def classify(frame, tolerance):
    out = frame.copy()
    restrictive = out.lower.gt(tolerance)
    compensatory = out.upper.lt(-tolerance)
    neutral = out.lower.ge(-tolerance)&out.upper.le(tolerance)
    out['category'] = np.select([restrictive,compensatory,neutral],
                                ['restrictive','compensatory','neutral'],default='unresolved')
    out['sign'] = out.category.map({'restrictive':1.,'compensatory':-1.,'neutral':0.})
    out['sign_low'] = out.sign.where(
        out.sign.notna(), np.where(out.lower.ge(-tolerance),0.,-1.))
    out['sign_high'] = out.sign.where(out.sign.notna(), np.where(out.upper.le(tolerance),0.,1.))
    return out

def bootstrap(values, reducer):
    if len(values)<2:
        return (np.nan,np.nan)
    rng = np.random.default_rng(7216)
    draws = rng.choice(values,(10000,len(values)))
    return np.quantile(reducer(draws,axis=1),[.025,.975])

def summarize(frame):
    counts = frame.category.value_counts()
    r,c,neutral,u = (counts.get(a,0) for a in ('restrictive','compensatory','neutral','unresolved'))
    n = len(frame)
    per = frame.groupby('uniprot_id')[['value','sign','sign_low','sign_high','lower','upper']].mean()
    finite = frame.value.dropna()
    # Each protein appears once in the recovered cohort. Keep explicit grouping for inference.
    assert len(per)==n
    ci = bootstrap(per.value.dropna(), np.median)
    bias_ci = bootstrap(per.sign, np.mean) if not u else (np.nan,np.nan)
    return dict(restrictive=r,compensatory=c,neutral=neutral,unresolved=u,n_assays=n,
                n_proteins=len(per),n_finite=len(finite),restrictive_fraction=r/n,
                restrictive_fraction_upper=(r+sum(frame.sign.isna()&frame.sign_high.eq(1)))/n,
                bias=(r-c)/n,bias_low=frame.sign_low.mean(),bias_high=frame.sign_high.mean(),
                bias_ci_low=bias_ci[0],bias_ci_high=bias_ci[1],
                median_finite=finite.median(),median_ci_low=ci[0],median_ci_high=ci[1],
                median_lower=frame.lower.median(),median_upper=frame.upper.median(),
                mean_protein_finite=per.value.mean(),mean_protein_lower=per.lower.mean(),
                mean_protein_upper=per.upper.mean())

def contrast(frame, depth_coefficient, outcome):
    """Aggregate protein-level linear contrasts; propagate possible unresolved signs."""
    frame = frame.assign(coef=frame.depth.map(depth_coefficient))
    assert frame.coef.notna().all()
    frame = frame[frame.coef.ne(0)].copy()
    if outcome=='restrictive_fraction':
        frame['sign'] = frame.sign.map({-1.:0., 0.:0., 1.:1.})
        frame['sign_low'] = frame.sign_low.eq(1).astype(float)
        frame['sign_high'] = frame.sign_high.eq(1).astype(float)
        frame['sign'] = frame.sign.where(frame.sign_low.ne(frame.sign_high),frame.sign_low)
    frame['estimate'] = frame.coef*frame.sign
    frame['low'] = frame.coef*np.where(frame.coef.gt(0),frame.sign_low,frame.sign_high)
    frame['high'] = frame.coef*np.where(frame.coef.gt(0),frame.sign_high,frame.sign_low)
    group = frame.groupby(['uniprot_id','assay_id'])
    per = group[['low','high']].sum()
    per['estimate'] = group.estimate.agg(lambda x: x.sum() if x.notna().all() else np.nan)
    protein = per.groupby('uniprot_id')[['low','high','estimate']].mean()
    diff = protein.estimate.to_numpy()
    identified = np.isfinite(diff).all()
    ci_low = bootstrap(protein.low,np.mean)[0]
    ci_high = bootstrap(protein.high,np.mean)[1]
    if identified:
        signs = np.array(list(itertools.product((-1,1),repeat=len(diff))))
        p = np.mean(np.abs(signs@diff) >= abs(diff.sum())-1e-12)
    else:
        p = np.nan
    return dict(outcome=outcome,n_proteins=len(diff), n_resolved=int(np.isfinite(diff).sum()),
                estimate=diff.mean(), lower=protein.low.mean(), upper=protein.high.mean(),
                ci_low=ci_low,ci_high=ci_high, paired_sign_flip_p=p,
                n_increased=int(sum(diff>1e-12)),n_decreased=int(sum(diff< -1e-12)),
                n_unchanged=int(sum(np.abs(diff)<=1e-12)))


def retention_by_depth(records: pd.DataFrame, reference: str, site_tolerance: np.ndarray) -> pd.DataFrame:
    """Summarise measured records, keeping repeated measurements as records.

    Input columns are mutant and functional. Tolerances are one value per
    reference position. Fill unmeasured sites before calling this function.
    """
    from .assembly import canonical

    reference = canonical(reference)
    q = np.asarray(site_tolerance,dtype=float)
    if q.shape != (len(reference),) or not np.all((q >= 0)&(q <= 1)):
        raise ValueError('Supply one finite site tolerance in [0, 1] per position.')
    rows = []
    for mutation,label in records[['mutant','functional']].itertuples(index=False,name=None):
        parsed = parse_variant(mutation,reference) if isinstance(mutation,str) else ()
        if not parsed or label not in (0,1) or any(alt not in 'ACDEFGHIKLMNPQRSTVWY' for _,alt in parsed):
            raise ValueError(f'Invalid variant or functional label: {mutation}')
        logp = np.log((1+19*q[[i for i,_ in parsed]])/20).sum()
        rows.append((len(parsed),label,np.exp(logp),logp))
    frame = pd.DataFrame(rows,columns=['depth','observed','predicted','log_predicted'])
    grouped = frame.groupby('depth',as_index=False)
    result = grouped.agg(n=('observed','size'),observed=('observed','mean'),
                         mean_predicted=('predicted','mean'))
    log_mean = grouped.agg(log_total=('log_predicted',logsumexp))['log_total'] - np.log(result['n'])
    return result.assign(log10_predicted=log_mean/np.log(10))
