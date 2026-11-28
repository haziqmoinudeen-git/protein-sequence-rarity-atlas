# SPDX-License-Identifier: MIT
"""Estimate depth-retention trajectories from archived S13 counts."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize, minimize_scalar
from scipy.special import xlogy

ROOT = Path(__file__).resolve().parents[1]
SUP = ROOT/'manuscript_final/supplementary'
PREFIX = 'S15_Depth_scaling_'
SHAPES = ('Exponential','Generalised exponential')
GAPS = ('Position-factorised','Linear','Pairwise','Linear + pairwise','Power')
EPS = 1e-12


def coverage(depth):
    d = depth.copy()
    # Infinite ratios at zero observed retention are marked as undefined in
    # finite-coordinate plots, but never omitted from count fits.
    d['additional_R'] = np.log10(d.mean_predicted/d.observed.where(d.observed.gt(0)))
    rows = []
    universe = d[['assay_id','uniprot_id']].drop_duplicates().set_index('assay_id')
    for minimum in (1,10,25,100,250):
        g = d[d.n.ge(minimum)].groupby('assay_id')
        n = g.depth.size().reindex(universe.index,fill_value=0)
        for minimum_depths in (1,2,3,4,5,6,8,10):
            included = n.ge(minimum_depths)
            rows.append(dict(minimum_records=minimum,minimum_depths=minimum_depths,
                             n_assays=included.sum(),n_proteins=universe.loc[included,'uniprot_id'].nunique()))
    return d,pd.DataFrame(rows)


def cross_entropy(y,p):
    stable = np.clip(p,EPS,1-EPS)
    return -xlogy(y,stable)-xlogy(1-y,1-stable)


def design(model,k,beta=1.):
    if model in ('Exponential','Linear'):
        return k[:,None]
    if model in ('Generalised exponential','Power'):
        return (k**beta)[:,None]
    pair = k*(k-1)/2
    if model == 'Pairwise':
        return pair[:,None]
    return np.column_stack([k,pair])


def fit(model,k,y,w,baseline,train):
    """Weighted proportion likelihood, with probabilities constrained at all sampled depths."""
    offset = np.log(baseline) if model in GAPS else np.zeros(len(k))
    if model == 'Position-factorised':
        return np.array([]),np.nan,baseline,False

    def solve(beta):
        x = design(model,k,beta)
        scale = x.max(axis=0)
        x = x/scale
        weights = w[train]/w[train].sum()

        def loss(q):
            eta = offset-x@q
            p = np.exp(np.minimum(eta,0))
            return np.dot(weights,cross_entropy(y[train],p[train]))

        if x.shape[1] == 1:
            lower=max(-100.,float(np.max((offset-np.log1p(-EPS))/x[:,0])))
            opt=minimize_scalar(lambda v:loss(np.array([v])),
                                bounds=(lower,100.),method='bounded',
                                options={'xatol':1e-9})
            candidates=[opt.x,lower,100.]
            co=np.array([min(candidates,key=lambda v:loss(np.array([v])))])
            boundary=abs(co[0]-100.)<1e-5 or abs(co[0]-lower)<1e-5
        else:
            opt=minimize(loss,[0.,0.],method='SLSQP',bounds=[(-100.,100.)]*2,
                         constraints=[{'type':'ineq','fun':lambda v: x@v-offset+np.log1p(-EPS)}],
                         options={'maxiter':200,'ftol':1e-11})
            if not opt.success and np.min(x@opt.x-offset)<-1e-7:
                raise ValueError(f'Infeasible {model} optimisation: {opt.message}')
            co=opt.x
            boundary=np.any(np.abs(co)>99.999) or np.min(x@co-offset)<1e-7
        return loss(co),co/scale,np.exp(np.minimum(offset-x@co,0)),bool(boundary)

    beta=np.nan
    if model in ('Generalised exponential','Power'):
        opt=minimize_scalar(lambda b:solve(b)[0],bounds=(.15,4.),method='bounded',
                            options={'xatol':1e-5})
        beta=min([.15,opt.x,1.,4.],key=lambda b:solve(b)[0])
    _,params,p,at_bound=solve(beta if np.isfinite(beta) else 1.)
    return params,beta,p,at_bound or bool(np.isfinite(beta) and (beta<.1501 or beta>3.9999))


def fit_group(g,rho,target,models):
    k=g.depth.to_numpy(dtype=float)
    n=g.n.to_numpy(dtype=float)
    base=g.mean_predicted.to_numpy()
    y=g.observed.to_numpy() if target=='Observed' else base
    w=n/(1+(n-1)*rho)
    all_=np.ones(len(g),dtype=bool)
    rows,curves=[],[]
    for model in models:
        co,beta,p,bound=fit(model,k,y,w,base,all_)
        cv,co_cv,beta_cv=[],[],[]
        for i in range(len(g)):
            train=np.arange(len(g))!=i
            par,shape,p_cv,_=fit(model,k,y,w,base,train)
            cv.append(cross_entropy(y[i],p_cv[i])-cross_entropy(y[i],y[i]))
            co_cv.append(par)
            beta_cv.append(shape)
        units=np.log(10) if model in GAPS else 1.
        estimates=(list(co/units)+[np.nan,np.nan])[:2]
        c_range=np.asarray(co_cv)/units
        finite_beta=np.asarray(beta_cv)[np.isfinite(beta_cv)]
        row=dict(target=target,model=model,n_depths=len(k),n=int(n.sum()),
                 coefficient_1=estimates[0],coefficient_2=estimates[1],beta=beta,
                 coefficient_1_min=c_range[:,0].min() if len(co) else np.nan,
                 coefficient_1_max=c_range[:,0].max() if len(co) else np.nan,
                 coefficient_2_min=c_range[:,1].min() if len(co)>1 else np.nan,
                 coefficient_2_max=c_range[:,1].max() if len(co)>1 else np.nan,
                 beta_min=finite_beta.min() if len(finite_beta) else np.nan,
                 beta_max=finite_beta.max() if len(finite_beta) else np.nan,
                 boundary_fit=bound,
                 shape_identifiable=bool(np.isfinite(beta) and not bound and abs(co[0])>1e-6),
                 mean_cv_excess_loss=np.mean(cv),
                 fitted_excess_loss=np.average(cross_entropy(y,p)-cross_entropy(y,y),weights=w))
        rows.append(row)
        curves.extend(dict(target=target,model=model,depth=int(d),fitted_fraction=phat,
                           cv_excess_loss=error)
                      for d,phat,error in zip(k,p,cv))
    return rows,curves


def calculate(depth):
    depth,thresholds=coverage(depth)
    params,curves=[],[]
    # rho is stipulated rather than inferred from overlapping mutation sets.
    configurations=[('Primary',100,.01,False),('Loose record threshold',25,.01,False),
                    ('Strict record threshold',250,.01,False),('No dependence discount',100,0.,False),
                    ('Stronger dependence discount',100,.05,False),('Drop highest depth',100,.01,True)]
    for config,minimum,rho,drop in configurations:
        for key,group in depth[depth.n.ge(minimum)].groupby('assay_id'):
            g=group.sort_values('depth')
            if drop:
                g=g.iloc[:-1]
            if len(g)<6:
                continue
            keys=dict(assay_id=key,uniprot_id=g.uniprot_id.iloc[0],assay_category=g.assay_category.iloc[0],
                      fit_scope=config,minimum_records=minimum,dependence_rho=rho,
                      depth_from=g.depth.min(),depth_to=g.depth.max())
            for target,models in [('Observed',SHAPES+GAPS),('Position-factorised',SHAPES)]:
                fitted,points=fit_group(g,rho,target,models)
                params.extend(keys|r for r in fitted)
                if config=='Primary':
                    curves.extend(keys|r for r in points)
    # Three to five depths support a descriptive one-parameter fit, but not the
    # primary two-parameter comparison. Keep these results separate.
    for key,g in depth[depth.n.ge(100)].groupby('assay_id'):
        if not 3 <= len(g) < 6:
            continue
        keys=dict(assay_id=key,uniprot_id=g.uniprot_id.iloc[0],assay_category=g.assay_category.iloc[0],
                  fit_scope='Short trajectory',minimum_records=100,dependence_rho=.01,
                  depth_from=g.depth.min(),depth_to=g.depth.max())
        for target,models in [('Observed',('Exponential',)+GAPS[:3]),
                              ('Position-factorised',('Exponential',))]:
            fitted_rows,_=fit_group(g,.01,target,models)
            params.extend(keys|r for r in fitted_rows)
    fits=pd.DataFrame(params)
    fitted=pd.DataFrame(curves)
    summaries=[]
    for config, g in fits[fits.fit_scope.ne('Short trajectory')].groupby('fit_scope'):
        a=g[g.model.eq('Generalised exponential')].pivot(index=['assay_id','uniprot_id','assay_category'],
                                                         columns='target',values='beta').reset_index()
        bounds=g[g.model.eq('Generalised exponential')].pivot(index='assay_id',columns='target',values='shape_identifiable')
        a['identified']=a.assay_id.map(bounds.all(axis=1))
        check=g[g.model.eq('Generalised exponential')&g.target.eq('Observed')].set_index('assay_id')
        a['stable_acceleration']=a.assay_id.map(check.shape_identifiable & check.beta_min.gt(1))
        # Equal-depth direction gives each experimentally sampled depth one vote.
        cells=depth[depth.n.ge(g.minimum_records.iloc[0]) & depth.assay_id.isin(a.assay_id)].copy()
        limits=g.groupby('assay_id').depth_to.first()
        cells=cells[cells.depth.le(cells.assay_id.map(limits))]
        direction=cells.groupby('assay_id').signed_gap_pp.mean()
        a['average_gap_pp']=a.assay_id.map(direction)
        d=g[g.model.isin(GAPS)].pivot(index='assay_id',columns='model',values='mean_cv_excess_loss')
        for label, subset in [('All',a),('Exclude GFP and CreiLOV',a[~a.assay_id.isin(
                               ['GFP_AEQVI_Sarkisyan_2016','PHOT_CHLRE_Chen_2023'])]),
                              *list(a.groupby('assay_category'))]:
            strong=subset[subset.identified].groupby('uniprot_id')[['Observed','Position-factorised']].mean()
            scores=d.loc[subset.assay_id].join(subset.set_index('assay_id').uniprot_id).groupby('uniprot_id').mean()
            for model in GAPS:
                wins=scores.idxmin(axis=1).eq(model)
                signed=subset.groupby('uniprot_id').average_gap_pp.mean()
                stable=subset.groupby('uniprot_id').stable_acceleration.all()
                summaries.append(dict(fit_scope=config,scope=label,model=model,
                                      n_assays=len(subset),n_proteins=len(scores),
                                      n_identified=len(strong),
                                      n_accelerating=(strong.Observed>1).sum(),
                                      n_stable_acceleration=stable.sum(),
                                      n_observed_lower=signed.gt(0).sum(),
                                      n_observed_higher=signed.lt(0).sum(),
                                      n_beta_larger=(strong.Observed>strong['Position-factorised']).sum(),
                                      n_beta_smaller=(strong.Observed<strong['Position-factorised']).sum(),
                                      n_cv_wins=wins.sum(),
                                      median_cv_excess_loss=scores[model].median()))
    primary=fits[fits.fit_scope.eq('Primary')]
    shape=primary[primary.model.isin(SHAPES)].pivot(
        index=['assay_id','uniprot_id','assay_category','target'],columns='model',values='mean_cv_excess_loss')
    comparisons=(shape['Exponential']-shape['Generalised exponential']).rename(
        'generalised_cv_gain').reset_index()
    return dict(coverage=depth,eligibility=thresholds,fits=fits,curves=fitted,
                generality=pd.DataFrame(summaries),shape_comparison=comparisons)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir',type=Path,default=SUP)
    parser.add_argument('--output-dir',type=Path,default=SUP)
    args=parser.parse_args()
    d=pd.read_csv(args.input_dir/'S13_Multisubstitution_depth.csv')
    np.testing.assert_allclose(d.observed,d.n_functional/d.n)
    if d.duplicated(['assay_id','depth']).any() or (d.n<=0).any():
        raise ValueError('Expected one nonempty count cell per assay and depth')
    if not d.mean_predicted.between(0,1,inclusive='neither').all():
        raise ValueError('Position-factorised probabilities must lie strictly inside (0, 1)')
    results=calculate(d)
    args.output_dir.mkdir(parents=True,exist_ok=True)
    for name,frame in results.items():
        frame.to_csv(args.output_dir/f'{PREFIX}{name}.csv',index=False)


if __name__=='__main__':
    main()
