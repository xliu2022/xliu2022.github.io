"""Reconstruct the marker types, their wildcard distances, and all labelled single-error placements."""
from itertools import combinations,permutations
from collections import Counter
from pathlib import Path
from fractions import Fraction
import argparse,json
ROOT=Path(__file__).resolve().parents[1]
labels=list(combinations(range(5),2))
def edge(i,j):return int(set(labels[i]).isdisjoint(labels[j]))
def mask(edges):return sum(1<<(max(i,j)*(max(i,j)-1)//2+min(i,j)) for i,j in edges)
def orbit(k,edges):return {mask([(p[i],p[j]) for i,j in edges]) for p in permutations(range(k))}
def main():
    target=[(0,1),(0,2),(0,5),(1,3),(4,5)]
    specs=[('F26',6,target),('F47',6,[(0,2),(0,3),(0,4),(1,3),(1,5),(4,5)]),('C6',6,[(i,(i+1)%6) for i in range(6)]),('P5',5,[(i,i+1) for i in range(4)]),('C5',5,[(i,(i+1)%5) for i in range(5)])]
    census={};out=[];blocks=[]
    for name,k,edges in specs:
        types=orbit(k,edges);sets=[];dists=Counter()
        for S in combinations(range(10),k):
            if mask([(i,j) for i,j in combinations(range(k),2) if edge(S[i],S[j])]) not in types:continue
            sets.append(S)
            dists[min(sum(edge(i,h)!=edge(j,h) for h in S if h not in (i,j)) for i,j in combinations(range(10),2))]+=1
        root={'F26':(0,7,8,3,1,9),'F47':(0,1,7,9,8,5)}.get(name,sets[0])
        if name=='F26':blocks=sets
        aut=sum(mask([(p[i],p[j]) for i,j in edges])==mask(edges) for p in permutations(range(k)))
        out.append(' '.join(map(str,[name,k,aut,*root])))
        census[name]={'copies':len(sets),'distances':dict(dists),'chosen':root,'aut':aut}
    pairs=Counter(e for S in blocks for e in combinations(S,2));assert set(pairs.values())=={20}
    print(json.dumps({'markers':census,'design':[len(pairs),20],'curvature':str(Fraction(18,25)-15*Fraction(480,11111)/10000)},indent=2))
    return '\n'.join(out)+'\n'
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('marker_file',type=Path);a=p.parse_args();a.marker_file.write_text(main())
