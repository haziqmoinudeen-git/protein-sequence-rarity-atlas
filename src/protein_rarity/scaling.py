# SPDX-License-Identifier: MIT
"""Protein-weighted length fits and paired cluster uncertainty."""
import numpy as np
from scipy.stats import spearmanr, t
from scipy.optimize import minimize, minimize_scalar

B = 2500
LOG20 = np.log10(20)

def slope(x,y,w):
    u=np.average(x,weights=w); v=np.average(y,weights=w)
    return np.sum(w*(x-u)*(y-v))/np.sum(w*(x-u)**2),u,v

def bootstrap(x,y,groups,draws=None, *, rng):
    # Protein weights sum to one within every cluster before sampling.
    group,index,count=np.unique(groups,return_inverse=True,return_counts=True)
    n=len(group)
    weights=rng.multinomial(n,np.repeat(1/n,n),size=B)[:,index]/count[index]
    yy=np.broadcast_to(y,weights.shape) if draws is None else np.log(draws[np.arange(len(x))[None,:],rng.integers(draws.shape[1],size=weights.shape)])
    w=weights.sum(1)
    mx=(weights@x)/w
    my=(weights*yy).sum(1)/w
    ss=(weights*(x-mx[:,None])**2).sum(1)
    with np.errstate(invalid='ignore',divide='ignore'):
        beta=(weights*(x-mx[:,None])*(yy-my[:,None])).sum(1)/ss
    return beta,my-beta*mx

def interval(x):
    return np.nanquantile(x,[.025,.975])

def fit(d,label,phenotype,L='length_region',R='R_region',cluster='protein_id',within=None, *, seed=261125, rng=None):
    import statsmodels.formula.api as smf
    rng = np.random.default_rng(seed) if rng is None else rng
    d=d.loc[d[L].gt(0)&d[R].gt(0)].copy()
    if len(d)<5 or d[L].nunique()<3 or d[cluster].nunique()<4:
        return None,None,None
    x=np.log(d[L].to_numpy()); y=np.log(d[R].to_numpy())
    group=d[cluster].to_numpy()
    w=1/d.groupby(cluster)[L].transform('size').to_numpy()
    beta,mx,my=slope(x,y,w)
    b0=my-beta*mx
    eta=slope(x,y-x,w)[0]
    assert np.isclose(beta,eta+1)
    bs,ins=bootstrap(x,y,group,within,rng=rng)
    low,high=interval(bs)
    residual=y-b0-beta*x
    r2=1-np.sum(w*residual**2)/np.sum(w*(y-my)**2)
    fitted=smf.wls('logR ~ logL', d.assign(logR=y,logL=x),weights=w).fit(cov_type='cluster',
          cov_kwds={'groups':group},use_t=True)
    se=fitted.bse.logL
    df=d[cluster].nunique()-1
    result=dict(cohort=label,phenotype=phenotype,n_assays=len(d),n_proteins=d.protein_id.nunique(),
       n_clusters=d[cluster].nunique(),n_distinct_lengths=d[L].nunique(),min_L=d[L].min(),max_L=d[L].max(),median_L=d[L].median(),
       median_R=d[R].median(),median_r=(d[R]/d[L]).median(),a=np.exp(b0),beta=beta,lo=low,hi=high,
       eta=eta,eta_lo=low-1,eta_hi=high-1,r2_log=r2,
       rho_R=spearmanr(d[L],d[R]).statistic,rho_r=spearmanr(d[L],d[R]/d[L]).statistic,
       p_constant=2*t.sf(abs(beta/se),df),p_proportional=2*t.sf(abs((beta-1)/se),df),
       p_superlinear=t.sf((beta-1)/se,df),se=se,length_field=L,rarity_field=R)
    return result,(bs,ins),d

def contrasts(row,draws,d):
    l=d[row['length_field']]
    q=l.quantile([.25,.5,.75])
    bs,ins=draws
    outputs=[]
    for label,l0,l1 in [('IQR',q.loc[.25],q.loc[.75]),('Median–Q3',q.loc[.5],q.loc[.75]),
                         ('Q1–median',q.loc[.25],q.loc[.5])]:
        if l0>=l1:
            continue
        r0=row['a']*l0**row['beta']; r1=row['a']*l1**row['beta']
        r0s=np.exp(ins+bs*np.log(l0)); r1s=np.exp(ins+bs*np.log(l1))
        delta=r1-r0; dlo,dhi=interval(r1s-r0s)
        req=20*10**(-r0/l1); est=20*10**(-r1/l1)
        gap=20*10**(-r1s/l1)-20*10**(-r0s/l1)
        lo,hi=interval(gap)
        total=(l1-l0)*LOG20
        outputs.append(dict(phenotype=row['phenotype'],contrast=label,L0=l0,L1=l1,
           n_inclusive=int(l.between(l0,l1).sum()),R0=r0,R1=r1,delta_R=delta,delta_lo=dlo,delta_hi=dhi,
           log_relative_density=-delta,density_ratio=10.**(-delta),density_ratio_lo=10.**(-dhi),
           density_ratio_hi=10.**(-dlo),anchor_alphabet=20*10**(-r0/l0),required_alphabet=req,
           estimated_alphabet=est,alphabet_gap=est-req,gap_lo=lo,gap_hi=hi,
           delta_log_total=total,delta_log_functional=total-delta,
           functional_lo=total-dhi,functional_hi=total-dlo))
    return outputs


def fit_proportional(length, rarity, weights=None) -> float:
    """Fit the unit-exponent coefficient by weighted log least squares."""
    x, y = _positive_pairs(length,rarity)
    return float(np.exp(np.average(np.log(y/x),weights=weights)))


def fit_constant_density(length, rarity, weights=None) -> float:
    """Fit constant log-density magnitude across lengths (exponent zero)."""
    _, y = _positive_pairs(length,rarity)
    return float(np.exp(np.average(np.log(y),weights=weights)))


def _positive_pairs(length, rarity):
    x,y = np.asarray(length,float),np.asarray(rarity,float)
    if x.shape != y.shape or not x.size or not np.all(np.isfinite(x)&np.isfinite(y)&(x>0)&(y>0)):
        raise ValueError('Provide nonempty, aligned positive finite lengths and rarities.')
    return x,y


def paired_length_change(length_from: float, length_to: float, draws, model: str = 'power') -> dict:
    """Evaluate paired bootstrap parameters at both lengths in log10 rarity units.

    Power-law draws have columns beta and intercept, with a natural-log
    intercept. Proportional draws have column proportional_a.
    """
    if min(length_from,length_to)<=0 or not np.isfinite([length_from,length_to]).all():
        raise ValueError('Supply positive finite lengths.')
    if model == 'power':
        coef,beta = np.exp(draws['intercept']),draws['beta']
    elif model == 'proportional':
        coef,beta = draws['proportional_a'],1.
    else:
        raise ValueError('Select power or proportional.')
    first, second = coef*length_from**beta, coef*length_to**beta
    diff = second-first
    return {'from_rarity':first,'to_rarity':second,
            'rarity_change':diff,'interval':tuple(np.quantile(diff,[.025,.975]))}


def models(d,label):
    x=d.length_region.to_numpy(float); y=d.R_region.to_numpy(float)
    lo,med,hi=x.min(),np.median(x),x.max()
    # Positive templates with explicit constraints across the common observed length support.
    definitions={
        'Constant':(1,lambda l,b:np.full_like(l,b[0])),
        'Proportional':(1,lambda l,b:b[0]*l/med),
        'Affine':(2,lambda l,b:b[0]+b[1]*(l-lo)/(hi-lo)),
        'Power':(2,lambda l,b:b[0]*(l/med)**b[1]),
        'Logarithmic':(2,lambda l,b:b[0]+b[1]*np.log(l/lo)/np.log(hi/lo)),
        'Saturating':(2,lambda l,b:b[0]*(l/(l+med*np.exp(b[1]))))}
    support=np.geomspace(lo,hi,200)
    rows=[]; predictions=[]
    for n,(k,predict) in definitions.items():
        def solve(xx,yy):
            if n == 'Saturating':
                def amplitude(log_k):
                    k_half=med*np.exp(log_k)
                    unconstrained=np.exp(np.mean(np.log(yy)-np.log(xx/(xx+k_half))))
                    return min(unconstrained, (lo+k_half)*LOG20)
                def profile_loss(log_k):
                    fit=predict(xx,[amplitude(log_k),log_k])
                    return np.mean((np.log(fit)-np.log(yy))**2)
                optimum=minimize_scalar(profile_loss,bounds=(-8,8),method='bounded')
                return [amplitude(optimum.x),optimum.x]
            guess=[min(np.median(yy),.85*lo*LOG20)]+([0] if k==2 else [])
            def loss(b):
                out=predict(xx,b)
                return np.mean((np.log(np.maximum(out,1e-10))-np.log(yy))**2)
            def admissible(b):
                z=predict(support,b)
                return np.r_[z-1e-7,support*LOG20-z]
            bounds=[(1e-7,10*hi*LOG20)]
            if k==2:
                bounds.append((-8,8) if n in ['Power','Saturating'] else (-hi*LOG20,hi*LOG20))
            z=minimize(loss,guess,method='SLSQP',bounds=bounds,constraints=[{'type':'ineq','fun':admissible}],
                       options={'maxiter':100,'ftol':1e-10})
            if not z.success or min(admissible(z.x)) < -1e-5:
                return np.full(k,np.nan)
            return z.x
        params=solve(x,y)
        r=predict(x,params)
        error=np.log(y)-np.log(r)
        m=len(y); K=k+1
        aicc=m*np.log(np.mean(error**2))+2*K+2*K*(K+1)/(m-K-1)
        loss=[]
        # Study-group validation where at least three studies are available.
        for _,g in d.groupby('study'):
            ix=d.index.isin(g.index)
            if (~ix).sum()<5:
                continue
            b=solve(x[~ix],y[~ix])
            pred=predict(x[ix],b)
            loss.extend(np.log(y[ix])-np.log(pred))
        cv=np.asarray(loss)
        rows.append(dict(phenotype=label,model=n,n=m,n_studies=d.study.nunique(),model_parameters=k,
                         parameter_1=params[0],parameter_2=params[1] if k==2 else np.nan,
                         fit_log_rmse=np.sqrt(np.mean(error**2)),AICc=aicc,
                         heldout_log_rmse=np.sqrt(np.nanmean(cv**2)) if np.isfinite(cv).any() else np.nan,
                         heldout_n=np.isfinite(cv).sum()))
        predictions.extend(dict(phenotype=label,model=n,assay_id=aid,length=l,observed_R=o,predicted_R=p,
                                residual_log=e) for aid,l,o,p,e in zip(d.assay_id,x,y,r,error))
    return rows,predictions
