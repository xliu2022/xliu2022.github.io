"""Direct minimum distances on symmetry representatives; different pair bit order from C++."""
from collections import Counter
from itertools import combinations, permutations
from math import factorial, prod
import json

def verify(source, representatives, profiles, edge):
    pair=list(combinations(range(6),2))
    idx={p:i for i,p in enumerate(pair)}
    def masks(edges):
        return {sum(1<<idx[tuple(sorted((p[i],p[j])))] for i,j in edges)
                for p in permutations(range(6))}
    target=masks([(0,1),(0,2),(1,3),(2,3),(0,4),(1,5)])
    detectors=set()
    for raw in json.loads((source/'detector-edges.json').read_text()).values():detectors.update(masks(raw))
    assert len(target)==360 and target.isdisjoint(detectors)
    other=set(range(32768))-target-detectors
    costs=[];coeff=[]
    for labels in representatives:
        fixed=sum(1<<k for k,(i,j) in enumerate(pair) if labels[i]!=labels[j])
        induced=sum(1<<k for k,(i,j) in enumerate(pair) if edge(labels[i],labels[j]))
        costs.append(tuple(min(((t^induced)&fixed).bit_count() for t in fam) for fam in (target,detectors,other))
                     +(int(len(set(labels))==1),))
        coeff.append(720//prod(factorial(m) for m in Counter(labels).values()))
    rows=Counter();ordered=Counter()
    neighbor=[int(edge(0,i)) for i in range(27)]
    for labels,i in profiles.items():
        key=(labels.count(0),sum(map(neighbor.__getitem__,labels)))+costs[i]
        rows[key]+=1;ordered[key]+=coeff[i]
    table={tuple(a[:-2]):tuple(a[-2:]) for line in (source/'occupancy.tsv').read_text().splitlines()
           for a in [list(map(int,line.split()))]}
    assert {k:(v,ordered[k]) for k,v in rows.items()}==table
    assert sum(rows.values())==906192 and sum(ordered.values())==27**6
    return len(rows)
