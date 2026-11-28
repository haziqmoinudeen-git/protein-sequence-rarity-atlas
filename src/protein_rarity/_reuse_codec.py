# SPDX-License-Identifier: MIT
"""Align modules, form complete-linkage clusters and encode representative edits."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import math

from Bio import Align
from Bio.Align import substitution_matrices
import numpy as np
from scipy.cluster.hierarchy import fcluster,linkage
from scipy.spatial.distance import squareform

ALIGNER = Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),
                              open_gap_score=-10,extend_gap_score=-.5)

@lru_cache(maxsize=100000)
def similarity(a,b):
    if a==b:
        return 1.,1.,1.
    if not set(a+b)<=set(ALIGNER.substitution_matrix.alphabet):
        return 0.,0.,0.
    aln=ALIGNER.align(a,b)[0]
    co=aln.counts()
    paired=co.identities+co.mismatches
    return (co.identities/paired if paired else 0.,paired/len(a),paired/len(b))

def group_by(objects,key):
    groups=defaultdict(list)
    for obj in objects:
        groups[key(obj)].append(obj)
    return list(groups.values())

def alignment_tables(modules):
    rows=[]
    matrices={}
    for group in group_by(modules,lambda m:m.family):
        family=group[0].family
        n=len(group)
        identity=np.eye(n)
        coverage=np.eye(n)
        for i,j in combinations(range(n),2):
            a,b=group[i],group[j]
            ident,ca,cb=similarity(a.sequence,b.sequence)
            identity[i,j]=identity[j,i]=ident
            coverage[i,j]=coverage[j,i]=min(ca,cb)
            rows.append(dict(gene=a.gene,family=family,left=a.id,right=b.id,
                             identity=ident,coverage_left=ca,coverage_right=cb))
        matrices[family]=(group,identity,coverage)
    return matrices, rows

def identity_clusters(matrices, threshold, minimum_coverage, method):
    groups=[]
    for group,identity,coverage in matrices.values():
        if len(group)<2:
            groups.append(group)
            continue
        if threshold==1:
            groups.extend(group_by(group,lambda m:m.sequence))
            continue
        if method=='complete':
            distance=np.where(coverage>=minimum_coverage,1-identity,1.1)
            np.fill_diagonal(distance,0)
            hierarchy=linkage(squareform(distance),method='complete')
            memberships=fcluster(hierarchy,1-threshold+1e-10,criterion='distance')
            groups.extend([[m for m,l in zip(group,memberships) if l==label] for label in sorted(set(memberships))])
        else:
            available=set(range(len(group)))
            for i in sorted(available,key=lambda i:(-identity[i].mean(),group[i].start)):
                if i not in available:
                    continue
                cluster=sorted(j for j in available if identity[i,j]>=threshold and coverage[i,j]>=minimum_coverage)
                groups.append([group[j] for j in cluster])
                available.difference_update(cluster)
    assert sum(map(len,groups))==sum(len(g[0]) for g in matrices.values())
    return groups

def choose(group, strategy):
    eligible=[m for m in group if m.complete] or group
    if len(eligible)==1:
        return eligible[0]
    if strategy=='shortest':
        return min(eligible,key=lambda m:(m.length,m.start))
    if strategy=='median':
        median=np.median([m.length for m in eligible])
        return min(eligible,key=lambda m:(abs(m.length-median),m.start))
    return max(eligible,key=lambda m:(sum(similarity(m.sequence,n.sequence)[0] for n in group),-m.start))

def edits(rep,target):
    """Return coordinate operations in source order with 0-based boundaries."""
    if rep==target:
        return []
    aln=ALIGNER.align(rep,target)[0]
    out=[]
    for (a,b),(c,d) in zip(aln.coordinates.T,aln.coordinates.T[1:]):
        a,b,c,d=map(int,(a,b,c,d))
        if a==c:
            out.append([a,c,target[b:d],'insert'])
        elif b==d:
            out.append([a,c,'','delete'])
        else:
            assert c-a==d-b
            for i,(x,y) in enumerate(zip(rep[a:c],target[b:d])):
                if x!=y:
                    out.append([a+i,a+i+1,y,'substitute'])
    assert apply_edits(rep,out)==target
    return out

def apply_edits(rep,ops):
    last=0
    result=[]
    for start,end,alt,_ in ops:
        assert last<=start<=end<=len(rep)
        result.extend((rep[last:start],alt))
        last=end
    return ''.join(result)+rep[last:]

def novel_superrepeats(modules,calculate_identity=True):
    tokens=[m.family for m in modules]
    results=[]
    for width in range(2,min(36,len(tokens)//2+1)):
        for i in range(len(tokens)-2*width+1):
            pattern=tokens[i:i+width]
            if len(set(pattern))<2 or tokens[i+width:i+2*width]!=pattern:
                continue
            if i and tokens[i-1]==tokens[i+width-1]:
                continue
            if any(width%k==0 and pattern==pattern[:k]*(width//k) for k in range(2,width)):
                continue
            copies=2
            while tokens[i+copies*width:i+(copies+1)*width]==pattern:
                copies+=1
            instances=[modules[i+j*width:i+(j+1)*width] for j in range(copies)]
            comparisons=[similarity(a.sequence,b.sequence)[0] for a,b in zip(instances[0]* (copies-1),
                          [m for instance in instances[1:] for m in instance])] if calculate_identity else []
            results.append(dict(gene=modules[0].gene,start=instances[0][0].start+1,end=instances[-1][-1].end,
                                first_module_index=i,pattern='|'.join(pattern),domains_per_copy=width,copies=copies,
                                covered_modules=width*copies,copy_spans=[ins[-1].end-ins[0].start for ins in instances],
                                copy_starts=[ins[0].start+1 for ins in instances],
                                corresponding_identity=np.mean(comparisons) if comparisons else np.nan))
    return sorted(results,key=lambda r:(-r['covered_modules'],r['start']))

def varint(buffer,value):
    while value>=128:
        buffer.append((value&127)|128)
        value>>=7
    buffer.append(value)

def decode_int(data,index):
    shift=0
    number=0
    while True:
        a=data[index]
        index+=1
        number|=(a&127)<<shift
        if a<128:
            return number,index
        shift+=7

def encode_model(dictionary,ordered):
    """Lossless binary model with varint instructions and literal ASCII sequences."""
    buffers={k:bytearray() for k in ('dictionary','order','edits','residual')}
    d=buffers['dictionary']
    varint(d,len(dictionary))
    for seq in dictionary:
        varint(d,len(seq))
        d.extend(seq.encode())
    stream=bytearray(d)
    for index, literal, ops in ordered:
        order=buffers['order']
        payload=bytearray()
        if index is None:
            varint(payload,0)
            addition=bytearray()
            varint(addition,len(literal))
            addition.extend(literal.encode())
            buffers['residual'].extend(addition)
        else:
            varint(payload,index+1)
            addition=bytearray()
            varint(addition,len(ops))
            for start,end,alt,_ in ops:
                varint(addition,start)
                varint(addition,end-start)
                varint(addition,len(alt))
                addition.extend(alt.encode())
            buffers['edits'].extend(addition)
        order.extend(payload)
        stream.extend(payload+addition)
    return bytes(stream),{name:8*len(buf) for name,buf in buffers.items()}

def decode_model(data):
    count,i=decode_int(data,0)
    dictionary=[]
    for _ in range(count):
        n,i=decode_int(data,i)
        dictionary.append(data[i:i+n].decode())
        i+=n
    result=[]
    while i<len(data):
        code,i=decode_int(data,i)
        count,i=decode_int(data,i)
        if code==0:
            result.append(data[i:i+count].decode())
            i+=count
            continue
        ops=[]
        for _ in range(count):
            start,i=decode_int(data,i)
            deletion,i=decode_int(data,i)
            addition,i=decode_int(data,i)
            ops.append((start,start+deletion,data[i:i+addition].decode(),''))
            i+=addition
        result.append(apply_edits(dictionary[code-1],ops))
    return ''.join(result)
