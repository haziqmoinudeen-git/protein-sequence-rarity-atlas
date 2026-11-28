# SPDX-License-Identifier: MIT
"""Annotation-informed analysis, separate from sequence-only credit."""
from collections.abc import Iterable
from types import SimpleNamespace

import numpy as np


def superrepeats(modules: Iterable[dict]) -> list[dict]:
    """Find repeated family patterns in a sorted nonoverlapping module partition.

    Module records use zero-based half-open start/end, family and sequence.
    """
    from ._reuse_codec import novel_superrepeats
    ordered = sorted(modules,key=lambda r:r['start'])
    previous = 0
    for record in ordered:
        if record['start'] < previous or record['end'] <= record['start']:
            raise ValueError('Supply valid nonoverlapping module coordinates.')
        previous = record['end']
    return novel_superrepeats([SimpleNamespace(gene=r.get('gene','sequence'),
                              **{name:r[name] for name in ('start','end','family','sequence')}) for r in ordered])


def weighted_identity(left: str, right: str) -> float:
    """Aligned identity times the minimum fraction aligned on either side."""
    from .assembly import canonical
    from ._reuse_codec import similarity
    identity, a, b = similarity(canonical(left),canonical(right))
    return identity*min(a,b)


def phase_contrast(iden,cov,family,rows,offsets,seed,reps=2000,adjacent=False):
    """Run the frozen within-family and blocked phase permutation comparisons.

    Use square identity and coverage matrices and aligned arrays of domain
    family, copy label and phase offset. Supply eligible same-phase and
    alternative-phase pairs with enough copies for leave-one-copy-out estimates.
    """
    # Pairs from different copies only. For Nebulin use adjacent blocks to limit distance confounding.
    a,b=np.triu_indices(len(rows),1)
    eligible=(family[a]==family[b])&(rows[a]!=rows[b])
    if adjacent:
        eligible &= abs(rows[a]-rows[b])==1
    a,b=a[eligible],b[eligible]
    same=offsets[a]==offsets[b]
    metrics=np.array([iden[a,b],cov[a,b],iden[a,b]*cov[a,b]])
    def effect(values,same):
        return values[:,same].mean(axis=1)-values[:,~same].mean(axis=1)
    effect_obs=effect(metrics,same)
    rng=np.random.default_rng(seed)
    null=[]
    draws=[]
    for mode in ('family','within-copy family'):
        key=family if mode=='family' else np.array([f'{f}|{c}' for f,c in zip(family,rows)])
        blocks=[np.flatnonzero(key==label) for label in np.unique(key)]
        permuted=np.arange(len(rows))
        samples=[]
        for i in range(reps):
            for block in blocks:
                permuted[block]=rng.permutation(block)
            values=np.array([iden[permuted[a],permuted[b]],cov[permuted[a],permuted[b]],
                             iden[permuted[a],permuted[b]]*cov[permuted[a],permuted[b]]])
            current=effect(values,same)
            samples.append(current)
            draws.append(dict(mode=mode,index=i+1,identity=current[0],coverage=current[1],weighted=current[2]))
        perm=np.array(samples)
        remove=[]
        for copy in np.unique(rows):
            keep=(rows[a]!=copy)&(rows[b]!=copy)
            if np.any(same&keep) and np.any(~same&keep):
                remove.append(effect(metrics[:,keep],same[keep]))
        sensitivity=np.array(remove)
        for i,name in enumerate(('identity','minimum coverage','identity × coverage')):
            null.append(dict(mode=mode,metric=name,copy_blocks=len(set(rows)),within_pairs=int(same.sum()),
                             between_pairs=int((~same).sum()),within=metrics[i,same].mean(),
                             between=metrics[i,~same].mean(),delta=effect_obs[i],
                             permutation_count=reps,p_upper=(1+sum(perm[:,i]>=effect_obs[i]-1e-12))/(reps+1),
                             null_025=np.quantile(perm[:,i],.025),null_975=np.quantile(perm[:,i],.975),
                             leave_copy_min=sensitivity[:,i].min(),leave_copy_max=sensitivity[:,i].max(),seed=seed))
    return null,draws


def annotation_catalogue(sequence: str, modules) -> dict:
    """Apply the annotation-informed domain reuse sensitivity.

    Supply a DataFrame of nonoverlapping zero-based half-open modules with
    id, start, end, sequence, family and topology columns. Pairs must share
    a family. The publication permits lower identity when topology agrees.
    """
    import pandas as pd
    from .assembly import canonical
    from ._reuse_codec import similarity
    from ._repeat_assignment import encode_partition

    seq=canonical(sequence)
    if not {'id','start','end','sequence','family','topology'} <= set(modules):
        raise ValueError('Missing module fields.')
    if not modules.id.is_unique or modules.id.isna().any():
        raise ValueError('Module identifiers must be unique and nonempty.')
    modules=modules.sort_values('start')
    previous=0
    for r in modules.itertuples():
        if not previous<=r.start<r.end<=len(seq) or seq[r.start:r.end]!=r.sequence:
            raise ValueError(f'Invalid module span or sequence: {r.id}')
        previous=r.end
    groups=[]
    for _,group in modules.groupby('family'):
        rows=list(group.itertuples())
        admitted=[]
        for i,a in enumerate(rows):
            for b in rows[i+1:]:
                identity,ca,cb=similarity(a.sequence,b.sequence)
                shared=pd.notna(a.topology) and a.topology==b.topology
                if (shared and identity>=.18 and min(ca,cb)>=.65) or (identity>=.30 and min(ca,cb)>=.70):
                    admitted.append((a.id,b.id))
        lookup=group.set_index('id')
        while admitted:
            counts={}
            for a,b in admitted:
                counts[a]=counts.get(a,0)+1
                counts[b]=counts.get(b,0)+1
            best=max(counts.values())
            representative=min(id_ for id_,score in counts.items() if score==best)
            copies=sorted({b if a==representative else a for a,b in admitted if representative in (a,b)})
            members=[representative,*copies]
            groups.append([(int(lookup.loc[m,'start']),int(lookup.loc[m,'end'])) for m in members])
            admitted=[(a,b) for a,b in admitted if a not in members and b not in members]
    return {**encode_partition(seq,groups),'reconstruction_verified':True,'representation':'annotation-informed'}
