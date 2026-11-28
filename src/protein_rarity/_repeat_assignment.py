# SPDX-License-Identifier: MIT
"""Coordinate assignment with direct representative support and exact decoding."""
from collections import defaultdict, Counter
from dataclasses import asdict
from math import inf
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

from ._repeat_calibration import compare
from ._reuse_codec import edits, encode_model, decode_model

def priority(edge, order='score'):
    a,b = edge.span
    width = max(a[1]-a[0], b[1]-b[0])
    if order=='length':
        return (-width,edge.p,-edge.score,edge.span)
    return (edge.p,-edge.score,-width,edge.span)

def complete_link(seq, initial, hits, order='score'):
    """Generalise original grouping to variable-length interval pairs."""
    taken=np.zeros(len(seq),dtype=bool)
    groups=[]
    labels={}
    edges={e.span:e for e in sorted(hits,key=lambda e:priority(e,order))}
    def add(node, group):
        groups[group].append(node)
        labels[node]=group
        taken[slice(*node)]=True
    for group in initial:
        groups.append([])
        for node in group: add(node,len(groups)-1)
    for a,b in edges:
        ga,gb=labels.get(a),labels.get(b)
        if ga is not None and gb is not None:
            continue
        if ga is None and gb is None:
            if taken[slice(*a)].any() or taken[slice(*b)].any():
                continue
            groups.append([])
            add(a,len(groups)-1)
            add(b,len(groups)-1)
        else:
            new,g=(a,gb) if ga is None else (b,ga)
            if taken[slice(*new)].any():
                continue
            if all(tuple(sorted((new,c))) in edges or seq[slice(*new)] == seq[slice(*c)] for c in groups[g]):
                add(new,g)
    return groups

def star_greedy(seq, hits, order):
    adjacency=defaultdict(list)
    for edge in sorted(hits,key=lambda e:priority(e,order)):
        a,b=edge.span
        adjacency[a].append(b)
        adjacency[b].append(a)
    ranked=sorted(adjacency,key=lambda a:(-sum(x[1]-x[0] for x in adjacency[a]),a))
    if order=='score':
        ranked=list(adjacency)
    taken=np.zeros(len(seq),dtype=bool)
    groups=[]
    for a in ranked:
        if taken[slice(*a)].any():
            continue
        taken[slice(*a)]=True
        copies=[]
        for b in adjacency[a]:
            if not taken[slice(*b)].any():
                copies.append(b)
                taken[slice(*b)]=True
        if copies:
            groups.append([a,*copies])
        else:
            taken[slice(*a)]=False
    return groups

def orient_medoid(seq, groups):
    """Use the archived catalogue medoid and tie rules after grouping."""
    output=[]
    for group in groups:
        members=[seq[a:b] for a,b in group]
        if len(set(members))==1:
            output.append(group)
            continue
        idx=max(range(len(members)),key=lambda i:(
            sum((compare(members[i],other) or {}).get('identity',0.) for other in members),-i))
        output.append([group[idx],*(node for j,node in enumerate(group) if j!=idx)])
    return output

def credits(groups):
    return sum(b-a for group in groups for a,b in group[1:])

def star_milp(hits, time_limit=2.0, max_edges=1800):
    """Maximise interval credits with selected reps and only direct support."""
    if not hits:
        return [],'empty',0
    reduced={edge.span for edge in hits}
    if len(reduced)>max_edges:
        return [],'too_many_edges',np.nan
    nodes=sorted(set(node for pair in reduced for node in pair))
    ids={node:i for i,node in enumerate(nodes)}
    directed=[link for a,b in sorted(reduced) for link in ((a,b),(b,a))]
    col={link:len(nodes)+i for i,link in enumerate(directed)}
    inbound=defaultdict(list)
    rr=[]; cc=[]; vv=[]; bounds=[]
    def add(row,hi):
        k=len(bounds)
        for ix,v in row:
            rr.append(k); cc.append(ix); vv.append(v)
        bounds.append(hi)
    for link,index in col.items():
        a,b=link
        inbound[b].append(index)
        add([(index,1),(ids[a],-1)],0)
    event=defaultdict(lambda: ([],[]))
    for node in nodes:
        event[node[0]][0].append(node)
        event[node[1]][1].append(node)
    active=set()
    for x in sorted(event):
        starts,ends=event[x]
        active.difference_update(ends)
        active.update(starts)
        if starts:
            add([(j,1) for node in sorted(active) for j in (ids[node],*inbound[node])],1)
    count=len(nodes)+len(directed)
    A=coo_matrix((vv,(rr,cc)),shape=(len(bounds),count)).tocsc()
    objective=np.array([0]*len(nodes)+[-(b[1]-b[0]) for a,b in directed],dtype=float)
    fit=milp(objective, integrality=np.ones(count),bounds=Bounds(0,1),
             constraints=LinearConstraint(A,-np.inf,bounds),options={'time_limit':time_limit})
    if fit.x is None:
        return [],f'status_{fit.status}_no_incumbent',getattr(fit,'mip_gap',np.nan)
    groups=defaultdict(list)
    for (a,b),j in col.items():
        if fit.x[j]>.5: groups[a].append(b)
    return [[a,*v] for a,v in sorted(groups.items())],f'status_{fit.status}',getattr(fit,'mip_gap',np.nan)

def optimize(seq,hits,min_credit=0,solver=True):
    variants=[(star_greedy(seq,hits,o),o,np.nan) for o in ('score','length')]
    if solver:
        variants.append(star_milp(hits))
    winner=max(variants,key=lambda x:credits(x[0]))
    certified=next((v for v in variants if v[1].startswith('status_0')),None)
    if certified is not None:
        assert credits(winner[0])==credits(certified[0])
        return certified
    return winner

def encode_partition(seq,groups):
    """Use explicit first member as reference, emit lossless archive codec."""
    representatives=[seq[a:b] for (a,b),*_ in groups]
    assignments=sorted((a,b,i,(a,b)==group[0]) for i,group in enumerate(groups) for a,b in group)
    packed=[]; rows=[]; last=0; statistics=Counter()
    for a,b,i,is_rep in assignments:
        assert a>=last and b>a and b<=len(seq)
        if a>last:
            packed.append((None,seq[last:a],[]))
        operations=edits(representatives[i],seq[a:b])
        packed.append((i,'',operations))
        for left,right,alternate,operation in operations:
            statistics[operation]+=len(alternate) if operation!='delete' else right-left
        rows.append({'start':a,'end':b,'kind':'representative' if is_rep else 'credited',
                     'rep_start':groups[i][0][0],'rep_end':groups[i][0][1],'edits':operations})
        last=b
    if last<len(seq):
        packed.append((None,seq[last:],[]))
    blob,_=encode_model(representatives,packed)
    assert decode_model(blob)==seq
    return {'credited':credits(groups),'effective':len(seq)-credits(groups),'codec_bytes':len(blob),
            'substitutions':statistics['substitute'],'insertions':statistics['insert'],
            'deletions':statistics['delete'],'coordinates':rows,'ordered_segments':len(packed)}
