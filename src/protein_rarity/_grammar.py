# SPDX-License-Identifier: MIT
"""Construct and validate binary straight-line grammars for token sequences."""
from collections import Counter, defaultdict
import heapq
import math

class Grammar:
    def __init__(self, tokens):
        self.alphabet = sorted(set(tokens))
        self.lookup = {token:i for i,token in enumerate(self.alphabet)}
        self.rules = {}
        self.pairs = {}
        self.lengths = [1]*len(self.alphabet)

    def binary(self, left, right):
        key = (left,right)
        if key not in self.pairs:
            node = len(self.lengths)
            self.pairs[key] = node
            self.rules[node] = key
            self.lengths.append(self.lengths[left]+self.lengths[right])
        return self.pairs[key]

    def balanced(self, nodes):
        while len(nodes)>1:
            nodes = [self.binary(a,b) for a,b in zip(nodes[::2],nodes[1::2])] + (nodes[-1:] if len(nodes)%2 else [])
        return nodes[0]

    def expand(self, root):
        todo = [root]
        while todo:
            node = todo.pop()
            if node in self.rules:
                left,right = self.rules[node]
                todo.extend((right,left))
            else:
                yield self.alphabet[node]

    def accounting(self, root):
        references = Counter({root:1})
        dependencies = Counter()
        depth = [0]*len(self.lengths)
        for parent, (left,right) in self.rules.items():
            assert left<parent and right<parent
            depth[parent]=1+max(depth[left],depth[right])
        for parent in sorted(self.rules,reverse=True):
            if references[parent]:
                for child in self.rules[parent]:
                    references[child]+=references[parent]
                    dependencies[child]+=1
        reusable = [i for i in self.rules if references[i]>1]
        maximal_residues = 0
        todo = [(root,0)]
        positions = defaultdict(list)
        while todo:
            node,start = todo.pop()
            if node not in self.rules:
                continue
            positions[node].append(start)
            left,right = self.rules[node]
            todo.extend(((right,start+self.lengths[left]),(left,start)))
        todo = [root]
        while todo:
            node = todo.pop()
            if references[node]>1 and node in self.rules:
                maximal_residues += self.lengths[node]
            elif node in self.rules:
                todo.extend(self.rules[node])
        metrics = dict(operations=len(positions), terminal_types=len(self.alphabet),
                       reusable_rules=len(reusable), reuse_events=sum(references[i]-1 for i in reusable),
                       direct_shared_rules=sum(dependencies[i]>1 for i in positions),
                       max_depth=depth[root], largest_reused=max((self.lengths[i] for i in reusable),default=0),
                       residues_under_maximal_reuse=maximal_residues)
        return metrics, positions, references, dependencies, depth

def repair(tokens):
    """Greedy adjacent-pair replacement with an indexed linked token stream."""
    g = Grammar(tokens)
    stream = [g.lookup[t] for t in tokens]
    n = len(stream)
    next_ = list(range(1,n))+[-1]
    prev = [-1]+list(range(n-1))
    starts = defaultdict(set)
    heap = []
    for i in range(n-1):
        starts[stream[i],stream[i+1]].add(i)
    for pair, positions in starts.items():
        if len(positions)>1:
            heapq.heappush(heap,(-len(positions),pair))
    while heap:
        neg_count,pair = heapq.heappop(heap)
        if len(starts[pair]) != -neg_count:
            continue
        occurrences = []
        pending = -1
        for left in sorted(starts[pair]):
            if left != pending:
                occurrences.append(left)
                pending = next_[left]
        if len(occurrences)<2:
            continue
        replacement = g.binary(*pair)
        changed = set()
        for left in occurrences:
            right = next_[left]
            before,after = prev[left],next_[right]
            for pos in (before,left,right):
                if pos>=0 and next_[pos]>=0:
                    k=(stream[pos],stream[next_[pos]])
                    starts[k].remove(pos)
                    changed.add(k)
            stream[left]=replacement
            next_[left]=after
            if after>=0:
                prev[after]=left
            for pos in (before,left):
                if pos>=0 and next_[pos]>=0:
                    k=(stream[pos],stream[next_[pos]])
                    starts[k].add(pos)
                    changed.add(k)
        for k in changed:
            if len(starts[k])>1:
                heapq.heappush(heap,(-len(starts[k]),k))
    skeleton = []
    i=0
    while i>=0:
        skeleton.append(stream[i])
        i=next_[i]
    return g,g.balanced(skeleton),len(skeleton)

def content_chunks(tokens):
    """Recursive content-defined chunk grammar with hash-consed binary rules."""
    g=Grammar(tokens)
    nodes=[g.lookup[t] for t in tokens]
    while len(nodes)>1:
        chunks=[]
        start=0
        for i,node in enumerate(nodes,1):
            span=i-start
            boundary=((node*2654435761)^(nodes[i-2]*2246822519))%5==0
            if span>=7 or (span>=2 and boundary):
                chunks.append(g.balanced(nodes[start:i]))
                start=i
        if start<len(nodes):
            chunks.append(g.balanced(nodes[start:]))
        nodes=chunks
    return g,nodes[0],None

def longest_previous(tokens):
    """Greedy longest non-overlapping previous factors, translated to binary rules."""
    g=Grammar(tokens)
    bases=[g.lookup[t] for t in tokens]
    occurrences=defaultdict(list)
    for i in range(len(bases)):
        occurrences[tuple(bases[i:i+2])].append(i)
    phrases=[]
    start=0
    while start<len(bases):
        best=1
        for previous in occurrences[tuple(bases[start:start+2])]:
            if previous>=start:
                break
            stop=min(start-previous,len(bases)-start)
            if stop<=best:
                continue
            if bases[previous:previous+best+1]!=bases[start:start+best+1]:
                continue
            length=best+1
            while length<stop and bases[previous+length]==bases[start+length]:
                length+=1
            best=length
            if best==len(bases)-start:
                break
        phrases.append(g.balanced(bases[start:start+best]))
        start+=best
    return g,g.balanced(phrases),len(phrases)

METHODS = {'Re-Pair':repair,'Content-defined':content_chunks,'LPF':longest_previous}

def minimum_short(sequence):
    """Exhaustive breadth-first search over distinct constructible substrings."""
    assert 1<=len(sequence)<=10
    starts=frozenset(sequence)
    if len(sequence)==1:
        return 0
    layer={starts}
    for cost in range(1,len(sequence)):
        candidate=set()
        for available in layer:
            for a in available:
                for b in available:
                    word=a+b
                    if word==sequence:
                        return cost
                    if word in sequence and word not in available:
                        candidate.add(available|{word})
        layer=candidate
    raise AssertionError(sequence)

def bounds(length):
    return math.ceil(math.log2(length)),length-1
