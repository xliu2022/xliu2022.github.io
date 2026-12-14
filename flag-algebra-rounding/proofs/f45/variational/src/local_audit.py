"""Second enumeration of colour collisions, template defects and their supporting satellite subsets."""
from independent import *
from embeddings import base
from mass_bounds import local,summary
from collections import Counter
from itertools import combinations_with_replacement
from functools import lru_cache
from math import factorial,prod
def go():
    B=base();A,K,*_=tables();expected=local(C/'local-counts.txt')
    for x,y,mode in [(0,7,'missing'),(0,6,'extra')]:
        hist=Counter();dets=[[],[]]
        @lru_cache(None)
        def profile(fixed,free):
            mask=free;lo=1
            while True:
                h=fixed|mask;lo=min(lo,int(h in A)-int((h^1) in A))
                if not mask:break
                mask=(mask-1)&free
            return lo
        for arr in combinations_with_replacement(range(27),4):
            six=(x,y)+arr;f=card(B,six)
            free=sum(bit(i,j) for i,j in combinations(range(6),2) if six[i]==six[j])
            hist[profile(f,free)]+=24//prod(factorial(v) for v in Counter(arr).values())
            if not free:
                assert f not in K
                if f^1 in K:dets[K[f^1]-1].append(arr)
        e=expected[mode];assert [hist[i] for i in (-1,0,1)]==e['payoff']
        assert [len(a) for a in dets]==e['witnesses']
        for k,v in enumerate(dets):
            c1=Counter(i for a in v for i in a);c2=Counter(p for a in v for p in combinations(a,2))
            assert [c1[i] for i in range(27)]==e['witness-end'+str(k)]
            assert [c2[p] for p in combinations(range(27),2)]==e['witness-couple'+str(k)]
if __name__=='__main__':go();print('PASS independent template counts, repeated-colour payoffs and all witness incidences')
