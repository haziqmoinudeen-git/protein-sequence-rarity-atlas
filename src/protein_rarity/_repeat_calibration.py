# SPDX-License-Identifier: MIT
"""Frozen per-protein calibration kernels and independent motif null."""
from collections import Counter, defaultdict
from dataclasses import replace
from hashlib import sha256
from math import sqrt
from importlib.resources import files
import json
import time
import numpy as np

from ._repeat_search import AA, Candidate, approximate, exact_spans
from ._reuse_codec import ALIGNER

CONFIG = json.loads(files(__package__).joinpath('reuse_configuration.json').read_text())
THRESHOLDS = {'Strong': .05, 'Permissive': .10, 'Near-null': .20}

def composition(s):
    c=Counter(s)
    return {k:v/len(s) for k,v in c.items()}

def shuffled(seq,rng,kind):
    if kind=='uniform':
        return ''.join(rng.choice(list(AA),size=len(seq)))
    if kind=='composition':
        return ''.join(rng.permutation(list(seq)))
    if kind=='local':
        return ''.join(''.join(rng.permutation(list(seq[i:i+128]))) for i in range(0,len(seq),128))
    if kind=='dipeptide':
        edges=defaultdict(list)
        for a,b in zip(seq,seq[1:]):
            edges[a].append(b)
        for arr in edges.values():
            rng.shuffle(arr)
        walk=[seq[0]]
        out=[]
        while walk:
            item=walk[-1]
            if edges[item]:
                walk.append(edges[item].pop())
            else:
                out.append(walk.pop())
        return ''.join(reversed(out))
    raise ValueError(kind)

def compare(a,b):
    aln=ALIGNER.align(a,b)[0]
    ct=aln.counts()
    n=ct.identities+ct.mismatches
    if n==0:
        return None
    x,y=composition(a),composition(b)
    p=sum(v*y.get(c,0) for c,v in x.items())
    coverage=min(n/len(a),n/len(b))
    if coverage<.70:
        return None
    score=(ct.identities-n*p)/sqrt(max(.25,n*p*(1-p)))
    return dict(aligned=n,identity=ct.identities/n,coverage_a=n/len(a),coverage_b=n/len(b),
                expected_identity=p,score=score,alignment_score=aln.score,substitutions=ct.mismatches,
                inserted=len(b)-n,deleted=len(a)-n)

def stable_rng(s, purpose):
    return np.random.default_rng(int(sha256((purpose+sha256(s.encode()).hexdigest()).encode()).hexdigest()[:16],16))

def randomize(s,rng,kind):
    if kind.startswith('local'):
        width=int(kind[5:])
        return ''.join(''.join(rng.permutation(list(s[i:i+width]))) for i in range(0,len(s),width))
    return shuffled(s,rng,kind)

def exact_candidates(spans, minimum=10):
    out={}
    for a,b,c,d in spans:
        width=min(b-a,c-a)
        if width<minimum:
            continue
        ans=Candidate(a,a+width,c,c+width,width,width,0,0,0.,float(width),'suffix exact','',p=0.)
        out[ans.span]=ans
    return list(out.values())

def score_and_null(s,cfg,reps):
    before=time.perf_counter()
    exact_all=exact_spans(s,cfg['minimum_exact_scan'])
    observed=approximate(s,**cfg['approximate'])
    observed_time=time.perf_counter()-before
    rng=stable_rng(s,'expanded-shuffle-v1')
    maxima={}
    exact_null={}
    for kind in cfg['null_types']:
        values=[]
        exact_values=[]
        for _ in range(reps):
            control=randomize(s,rng,kind)
            rows=approximate(control,**cfg['approximate'])
            values.append(max((r.score for r in rows),default=0.))
            raw=exact_spans(control,cfg['minimum_exact_scan'])
            exact_values.append(max((min(x[1]-x[0],x[2]-x[0]) for x in raw),default=0))
        maxima[kind]=values
        exact_null[kind]=exact_values
    passed=[]
    for candidate in observed:
        tails={k:(1+sum(x>=candidate.score-1e-12 for x in v))/(len(v)+1) for k,v in maxima.items()}
        passed.append(replace(candidate,p=max(tails.values())))
    return exact_all,passed,maxima,exact_null,observed_time

def repeated_mask(seq,k=6,copies=4):
    words=Counter(seq[i:i+k] for i in range(len(seq)-k+1))
    mask=np.zeros(len(seq),bool)
    for i in range(len(seq)-k+1):
        if words[seq[i:i+k]]>=copies:
            mask[i:i+k]=True
    return mask

def shuffle_around(seq,mask,rng,width=128):
    output=np.asarray(list(seq))
    for i in range(0,len(seq),width):
        under=np.flatnonzero(~mask[i:i+width])+i
        output[under]=rng.permutation(output[under])
    return ''.join(output)

def max_p(h,dist):
    return (1+sum(v>=h.score-1e-12 for v in dist))/(len(dist)+1)

def motif_candidate(seq, hits, reps=19, *, return_maxima=False):
    mask=repeated_mask(seq)
    rng=stable_rng(seq,'comprehensive-independent-motif-null')
    maxima=[]
    for _ in range(reps):
        candidates=approximate(shuffle_around(seq,mask,rng),**CONFIG['approximate'])
        maxima.append(max((h.score for h in candidates),default=0.))
    calibrated = [replace(h,p=max(h.p,max_p(h,maxima))) for h in hits]
    return (calibrated, mask.mean(), maxima) if return_maxima else (calibrated, mask.mean())
