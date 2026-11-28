# SPDX-License-Identifier: MIT
"""Suffix-array exact matches and multiscale seed-and-local-align search."""
from collections import Counter, defaultdict
from dataclasses import dataclass
import math

import numpy as np
from numba import njit

import parasail
from pydivsufsort import divsufsort, kasai

AA = 'ACDEFGHIKLMNPQRSTVWY'
ALPHA = ('AG', 'C', 'DENQ', 'FWY', 'HKR', 'ILMV', 'P', 'ST')
LOOKUP = np.zeros(256, dtype=np.int64)
for k, group in enumerate(ALPHA):
    for c in group:
        LOOKUP[ord(c)] = k

@dataclass(frozen=True)
class Candidate:
    a: int
    b: int
    c: int
    d: int
    paired: int
    identities: int
    ins: int
    delete: int
    raw_score: float
    score: float
    method: str
    alignment: str
    expected: float = 0.0
    p: float = 1.0

    @property
    def span(self):
        return (self.a, self.b), (self.c, self.d)

@njit(cache=True)
def exact_index(sa, lcp, seq, min_len):
    result = []
    for i in range(len(sa) - 1):
        common = len(sa)
        for j in range(i + 1, len(sa)):
            common = min(common, lcp[j - 1])
            if common < min_len:
                break
            a, b = min(sa[i], sa[j]), max(sa[i], sa[j])
            if a and seq[a - 1] == seq[b - 1]:
                continue
            result.append((a, int(a + common), b, int(b + common)))
    return result

def exact_spans(seq, minimum=6):
    """All pairwise left/right maximal exact matches, including overlaps."""
    encoded = np.frombuffer(seq.encode('ascii'), dtype=np.uint8).copy()
    sa = divsufsort(encoded)
    lcp = kasai(encoded, sa)
    return sorted(exact_index(sa, lcp, encoded, minimum))

@njit(cache=True)
def seed_counts(encoded, positions, width, cap):
    count = len(encoded) - positions[-1]
    grid = (len(encoded) + width - 1) // width
    # Store count and summed pairs of positions in each tile-diagonal bin.
    votes = np.zeros((grid * grid * 5, 3), dtype=np.int32)
    if count <= 0:
        return votes
    codes = np.zeros(count, dtype=np.int64)
    for pos in positions:
        codes = 8 * codes + encoded[pos:pos + count]
    order = np.argsort(codes)
    lo = 0
    while lo < count:
        hi = lo + 1
        while hi < count and codes[order[hi]] == codes[order[lo]]:
            hi += 1
        if 1 < hi - lo <= cap:
            word = codes[order[lo]]
            mask = 0
            for _ in positions:
                mask |= 1 << (word % 8)
                word //= 8
            if mask & (mask - 1):
                for i in range(lo, hi):
                    for j in range(i + 1, hi):
                        a, b = min(order[i], order[j]), max(order[i], order[j])
                        if b - a < 9:
                            continue
                        x, y = a // width, b // width
                        offset = 2 + min(2, max(-2, ((b - a) - (y - x) * width) // max(1, width // 5)))
                        k = (x * grid + y) * 5 + offset
                        votes[k, 0] += 1
                        votes[k, 1] += a
                        votes[k, 2] += b
        lo = hi
    return votes

def anchor_windows(seq, widths=(64, 192, 480), cap=48, limit=300, masked=False,
                   seed_scheme='fixed'):
    raw = np.frombuffer(seq.encode(), dtype=np.uint8)
    encoded = LOOKUP[raw]
    patterns = (np.array([0,1,2,3,4]), np.array([0,1,3,5,7]))
    if seed_scheme=='four':
        patterns = (np.array([0,1,2,3]), np.array([0,1,3,5]))
    alphabets=[encoded]
    if seed_scheme=='two-alphabets':
        alternative=np.zeros(256,dtype=np.int64)
        for k,group in enumerate(('AGST','C','DE','NQ','KRH','ILMV','FWY','P')):
            for a in group:
                alternative[ord(a)]=k
        alphabets.append(alternative[raw])
    for width in widths:
        totals = sum(seed_counts(digits, p, width, cap) for digits in alphabets for p in patterns)
        eligible = np.flatnonzero(totals[:, 0] >= 3)
        order = eligible[np.lexsort((eligible, -totals[eligible, 0]))][:limit]
        for i in order:
            n, sx, sy = totals[i]
            a, c = int(sx / n), int(sy / n)
            reach = width // 2
            a0, a1 = max(0,a-reach), min(len(seq),a+reach)
            c0, c1 = max(0,c-reach), min(len(seq),c+reach)
            if masked:
                def entropy(segment):
                    return -sum((n/len(segment))*math.log2(n/len(segment)) for n in Counter(segment).values())
                if min(entropy(seq[a0:a1]), entropy(seq[c0:c1])) < 2.2:
                    continue
            if min(a1-a0,c1-c0) >= 10:
                yield a0,a1,c0,c1,width

def alignment(seq, a, b, c, d, matrix='blosum62', method='seed', minimum_paired=10):
    """Find a local alignment within proposed regions; trim diagonals by splitting windows."""
    if b > c:
        split = (a+b+c+d)//4
        b,c = min(b,split),max(c,split)
    if min(b-a, d-c) < minimum_paired:
        return None
    matrix_obj = getattr(parasail, matrix)
    gap_open, gap_extend = (11, 1) if matrix == 'blosum62' else (15, 2)
    result = parasail.sw_trace_striped_16(seq[a:b], seq[c:d], gap_open, gap_extend, matrix_obj)
    if result.saturated:
        result = parasail.sw_trace_striped_32(seq[a:b], seq[c:d], gap_open, gap_extend, matrix_obj)
    return alignment_hit(seq, a+result.end_query, c+result.end_ref,
                         result.traceback.query, result.traceback.ref, result.score,
                         method, minimum_paired)

def alignment_hit(seq, end_a, end_b, x, y, raw_score, method, minimum_paired=10):
    if not x or not y:
        return None
    ins, delete = x.count('-'), y.count('-')
    n = len(x) - ins - delete
    if n < minimum_paired:
        return None
    matches = sum(i==j for i,j in zip(x,y))
    b, d = end_a+1, end_b+1
    a, c = b-(len(x)-ins), d-(len(y)-delete)
    if a>c:
        a,b,c,d,x,y,ins,delete = c,d,a,b,y,x,delete,ins
    if b>c or min(n/(b-a),n/(d-c))<.65:
        return None
    first, second = Counter(seq[a:b]), Counter(seq[c:d])
    expectation = sum(v*second[k] for k,v in first.items()) / ((b-a)*(d-c))
    score = (matches - n*expectation) / math.sqrt(max(.25,n*expectation*(1-expectation)))
    return Candidate(a,b,c,d,n,matches,ins,delete,raw_score,score,method,x+'|'+y,expectation)

def approximate(seq, widths=(64,192,480), cap=48, limit=240, matrices=('blosum62',),
                masked=False, seed_scheme='fixed'):
    hits = {}
    for a,b,c,d,width in anchor_windows(seq,widths,cap,limit,masked,seed_scheme):
        for matrix in matrices:
            hit = alignment(seq,a,b,c,d,matrix,f'seed/{width}/{matrix}')
            if hit is not None:
                previous = hits.get(hit.span)
                if previous is None or hit.score > previous.score:
                    hits[hit.span] = hit
    return list(hits.values())

def exhaustive_tiles(seq,width=80):
    """Audit each pair of disjoint whole tiles; one optimum per tile pair."""
    hits = []
    for a in range(0, len(seq)-9,width//2):
        b=min(len(seq),a+width)
        for c in range(b,len(seq)-9,width//2):
            hit=alignment(seq,a,b,c,min(len(seq),c+width),method='tile audit')
            if hit is not None:
                hits.append(hit)
    return hits
