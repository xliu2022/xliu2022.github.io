"""Combinatorial check of the regional products by symmetrizing the omitted points."""
from itertools import permutations,combinations,combinations_with_replacement
from math import factorial,comb
from functools import lru_cache
from collections import Counter
from root import T,E,fac,ranks,std
def eval_local(f,kind):
    candidates={}
    w=f['products'].tolist();assert min(w)>=0
    for j in (2,3,4):
        n=(6-j)*factorial(6-j)
        c=[]
        for I in combinations_with_replacement(range(4),j):
            if len(set(I))==1:continue
            c.append((I,w[:n]))
            w=w[n:]
        candidates[j]=c
    assert not w
    def ways(key):
        x,y=100*(key//2),100*(key%2)
        return [28-x,x-18,y-x,72-y]if kind=='lower'else[28-x,x-18,y-72,x+y-100]
    @lru_cache(None)
    def sumterms(events,I):
        if not I:return factorial(len(events))
        return sum(ways(k)[I[-1]]*sumterms(events[:h]+events[h+1:],I[:-1])for h,k in enumerate(events))
    @lru_cache(None)
    def scores(events):
        j=len(events)
        scale,r=divmod(420*E,comb(5,j)*factorial(j)*100**j);assert r==0
        return [scale*T*sum(sumterms(events,I)*w[h]for I,w in candidates[j])for h in range(len(candidates[j][0][1]))]
    gram={}
    for k,fam in [(1,combinations(range(4),2)),(2,[(h,)for h in range(4)])]:
        gram[k]={a:fac(f,'Z'+''.join(map(str,a)),4 if k==1 else 18)for a in fam}
    @lru_cache(None)
    def localmat(k,events):
        scale,r=divmod(420*E,comb(5,2*k)*(comb(2*k,k)//2)*factorial(len(events))*100**(3-k))
        assert r==0
        return [[scale*sum(sumterms(events,I)*A[i][j]for I,A in gram[k].items())for i in range(k*14-10)]for j in range(k*14-10)]
    def value(p,i,t,rest):
        evt={j:2*int(j<i)+int(p[j]<p[i])for j in rest}
        def pos(a):
            s=tuple(sorted(a+(i,)))
            return factorial(len(s))*s.index(i)+ranks[t[s]]
        def other(a):
            return tuple(j for j in rest if j not in a)
        def signs(a):
            return tuple(sorted(evt[j] for j in a))
        res=0
        for k in (1,2,3):
            for a in combinations(rest,k):
                res+=scores(signs(other(a)))[pos(a)]
        for k in (1,2):
            for c in combinations(rest,2*k):
                M=localmat(k,signs(other(c)))
                for a in combinations(c[1:],k):
                    res+=M[pos(a)][pos(tuple(j for j in c if j not in a))]
        return res
    return value
