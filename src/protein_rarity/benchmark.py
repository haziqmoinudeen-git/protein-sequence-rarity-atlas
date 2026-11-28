# SPDX-License-Identifier: MIT
"""Deterministic planted-repeat benchmark generation and scoring."""
from hashlib import sha256
from itertools import combinations

import numpy as np
from Bio.Align import substitution_matrices

from ._repeat_search import AA

LENGTHS=(10,20,40,80,100,160,320,640)
IDENTITIES=(1,.9,.7,.5,.4,.3,.25,.2)
BURDENS=(0,.025,.05,.1,.2)
ARCH=('tandem','dispersed','nested','copies','multidomain','intervening','partial-sharing','biased-repeat')
BACK=('uniform','protein-like','heterogeneous','dipeptide','natural')
SIZE=(400,1200,4000,12000,40000)
PROTEIN_FREQ=np.array([.083,.02,.055,.065,.04,.07,.023,.06,.059,.095,.024,.041,.047,.039,.055,.067,.053,.069,.011,.03])
PROTEIN_FREQ/=PROTEIN_FREQ.sum()
MATRIX=substitution_matrices.load('BLOSUM62')

def make_manifest(split):
    rows=[]
    replicates=30 if split=='holdout' else 3
    panels=[]
    for level in range(8):
        panels.append((f'identity{level}',100,IDENTITIES[level],.025,'dispersed','protein-like',1200))
        panels.append((f'length{level}',LENGTHS[level],.7,.025,'tandem','heterogeneous',4000))
        panels.append((f'architecture{level}',80,(.5,.7)[level%2],.05,ARCH[level],BACK[level%5],SIZE[level%5]))
    for i,burden in enumerate(BURDENS):
        panels.append((f'indel{i}',160,.7,burden,'dispersed','dipeptide',4000))
    for kind in ('uniform','protein-like','heterogeneous','dipeptide','motif','bias-negative'):
        panels.append((f'negative-{kind}',0,0,0,'negative',kind,4000))
    for condition,width,identity,indel,architecture,background,length in panels:
        for replicate in range(replicates):
            key=f'{split}/{condition}/{replicate}'
            seed=int(sha256(('AtlasRepeat20261127/'+key).encode()).hexdigest()[:16],16)
            rows.append(dict(key=key,split=split,condition=condition,width=width,target_identity=identity,
                             indel_burden=indel,architecture=architecture,background=background,
                             target_length=length,replicate=replicate,seed=seed))
    return rows

def mutate(source,rng,identity,indel,model):
    out=[]; origins=[]; identical=0; n=0
    budget=round(indel*len(source))
    deleted=set(); inserted={}
    for action in rng.permutation(['delete']*(budget//2)+['insert']*(budget-budget//2)):
        position=int(rng.integers(len(source)))
        if action=='delete': deleted.add(position)
        else: inserted.setdefault(position,[]).append(str(rng.choice(list(AA))))
    for p,c in enumerate(source):
        for a in inserted.get(p,[]): out.append(a); origins.append(-1)
        if p in deleted: continue
        n+=1
        if rng.random()<identity:
            out.append(c); identical+=1
        else:
            choices=[x for x in AA if x!=c]
            prob=None
            if model=='matrix':
                prob=np.array([2.0**(float(MATRIX[c,x])/2) for x in choices]); prob/=prob.sum()
            out.append(str(rng.choice(choices,p=prob)))
        origins.append(p)
    return ''.join(out),origins,identical,n

def generate(row, *, natural_sequence=None):
    rng=np.random.default_rng(row['seed'])
    w=row['width']; repeats=[]; mappings=[]; match=paired=0
    arch=row['architecture']; bg=row['background']; length=row['target_length']
    kind='matrix' if row['replicate']%2 else 'independent'
    def random(n,alphabet=AA,p=None): return ''.join(rng.choice(list(alphabet),n,p=p))
    if bg=='natural':
        if natural_sequence is None:
            raise ValueError('Supply the validated canonical sequence for natural background controls.')
        natural=natural_sequence
        first=int(rng.integers(max(1,len(natural)-length+1)))
        scaffold=(natural[first:]+natural)[:length]
    elif bg=='heterogeneous':
        scaffold=''.join(random(min(128,length-j),p=rng.dirichlet(18*PROTEIN_FREQ+.2)) for j in range(0,length,128))
    elif bg=='dipeptide':
        parent=random(length,p=PROTEIN_FREQ)
        scaffold=''.join(a if rng.random()>.28 or i==0 else parent[i-1] for i,a in enumerate(parent))
    elif bg=='bias-negative':
        scaffold=random(length, 'AGHKT', [.42,.24,.15,.10,.09])
    elif bg=='motif':
        scaffold=list(random(length,p=PROTEIN_FREQ))
        for pos in range(50,length-7,100): scaffold[pos:pos+6]=list('PGAGGS')
        scaffold=''.join(scaffold)
    else:
        scaffold=random(length,p=None if bg=='uniform' else PROTEIN_FREQ)
    if not w:
        return scaffold,[],[],np.nan,0
    source=random(w, 'AGHKT',[.36,.24,.15,.15,.10]) if arch=='biased-repeat' else random(w,p=PROTEIN_FREQ)
    if arch=='nested':
        source=(source[:max(1,w//3)]*4)[:w]
    copies=4 if arch in ('copies','multidomain','partial-sharing') else 2
    repeats.append(source); mappings.append(list(range(len(source))))
    for i in range(1,copies):
        segment, coords, nmatch,npaired=mutate(source,rng,row['target_identity'],row['indel_burden'],kind)
        if arch in ('intervening','multidomain'):
            at=len(segment)//2; gap=w//5
            segment=segment[:at]+random(gap)+segment[at:]
            coords=coords[:at]+[-1]*gap+coords[at:]
        if arch=='partial-sharing' and i%2:
            at=len(segment)//2
            segment=segment[:at]+random(len(segment)-at)
            coords=coords[:at]+[-1]*(len(segment)-at)
        repeats.append(segment); mappings.append(coords)
        match+=nmatch; paired+=npaired
    missing=length-sum(map(len,repeats))
    assert missing>=0
    gaps=(np.zeros(copies+1,dtype=int) if arch=='tandem' else rng.multinomial(missing,np.repeat(1/(copies+1),copies+1)))
    if arch=='tandem':
        gaps[0]=int(rng.integers(missing+1)); gaps[-1]=missing-gaps[0]
    seq=[]; truth=[]; cursor=background_cursor=0
    for gap,segment in zip(gaps,repeats):
        seq.append(scaffold[background_cursor:background_cursor+gap])
        cursor+=gap; background_cursor+=gap
        truth.append((cursor,cursor+len(segment)))
        seq.append(segment); cursor+=len(segment)
    seq.append(scaffold[background_cursor:background_cursor+gaps[-1]])
    return ''.join(seq),truth,mappings,match/paired,kind

def overlap(a,b):
    return max(0,min(a[1],b[1])-max(a[0],b[0]))

def candidate_matches(spans,truth):
    a,b=spans
    labels=[]
    for i,j in combinations(range(len(truth)),2):
        if min(overlap(a,truth[i])/(truth[i][1]-truth[i][0]),
               overlap(b,truth[j])/(truth[j][1]-truth[j][0]))>=.5:
            labels.append((i,j))
    return labels

def metrics(seq,truth,all_edges,accepted,groups,mappings):
    possible=set(combinations(range(len(truth)),2))
    def pairs(spans):
        matched=[candidate_matches(span,truth) for span in spans]
        return {k for subset in matched for k in subset},sum(bool(x) for x in matched)
    discovered,n_true=pairs(all_edges)
    passed,n_pass=pairs(accepted)
    picked, _=pairs([tuple(sorted((g[0],b))) for g in groups for b in g[1:]])
    # Choose an equivalent representative mask that maximises correctly credited residues.
    pred=np.zeros(len(seq),bool)
    for group in groups:
        for a,b in group[1:]: pred[a:b]=True
    eligible=[np.flatnonzero(np.asarray(mapping)>=0)+span[0] for span,mapping in zip(truth,mappings)]
    if eligible:
        chosen=max(range(len(eligible)),key=lambda i:(sum(pred[x].sum() for j,x in enumerate(eligible) if i!=j)/
                     max(1,sum(len(x) for j,x in enumerate(eligible) if i!=j)),-i))
        target=np.concatenate([x for i,x in enumerate(eligible) if i!=chosen])
    else:
        target=np.array([],int)
    correct=int(pred[target].sum())
    designed_truth=min((truth[j][1]-truth[j][0] for j in range(len(truth))),default=0)
    return dict(n_truth_pairs=len(possible),n_candidates=len(all_edges),n_matching_candidates=n_true,
                discovered_pairs=len(discovered),passed_pairs=len(passed),assigned_pairs=len(picked),
                credited=int(pred.sum()),correct_credits=correct,truth_credits=len(target),
                false_credits=int(pred.sum())-correct,effective_error=len(target)-int(pred.sum()),
                first_failure=('none' if picked else 'assignment' if passed else 'acceptance' if discovered else 'discovery') if truth else 'control')
