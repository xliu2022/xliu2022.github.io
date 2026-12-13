"""Exact worst completion with two fixed-colored roots and four free vertices."""
from model import *
import numpy as np,sys
from itertools import combinations_with_replacement
from root_profiles import position
def tables(case,i,j):
    F=edges(case);valid={sum(1<<position(p[u],p[v]) for u,v in F) for p in permutations(range(6))}
    correct=template(case,i,j);assert correct>=0
    out=Counter()
    for c in combinations_with_replacement(range(6),4):
        n=tuple(c.count(z) for z in range(6));mult=24//prod(factorial(s) for s in n)
        default=0;inner=[];open1=[];open2=[]
        for s,t in combinations(range(6),2):
            if (s,t)==(4,5):continue
            a=(c+(i,j))[s];b=(c+(i,j))[t];pres=template(case,a,b);bit=1<<position(s,t)
            if pres==1:default|=bit
            if pres<0:(inner if t<4 else open1 if t==4 else open2).append(bit)
        def subsets(lst):
            opts=[0]
            for b in lst:opts.extend([v|b for v in opts])
            return opts
        rest=subsets(inner)
        for x in subsets(open1):
            for y in subsets(open2):
                least=1
                for z in rest:
                    g0=default|x|y|z;g1=g0|(1<<14)
                    d=(int(g1 in valid)-int(g0 in valid))*(2*correct-1)
                    least=min(least,d)
                    if least<0:break
                if least:out[n,len(open1),x.bit_count(),len(open2),y.bit_count()]+=least*mult
    return out
if __name__=='__main__':
    for case in (34,62):
        allrows=[]
        for i,j in [(0,1),(0,3),(0,4),(3,4),(3,3)]:
            t=tables(case,i,j);result=[]
            for (n,s,k,v,l),m in t.items():allrows.append([i,j,*n,s,k,v,l,m])
            for x,y in product(np.linspace(0,1,21),repeat=2):
                w=[1/9]*3+[2/9]*3
                result.append(sum(m*prod(a**b for a,b in zip(w,n))*x**k*(1-x)**(s-k)*y**l*(1-y)**(v-l) for (n,s,k,v,l),m in t.items()))
            print(case,i,j,min(result),max(result),flush=True)
        np.savetxt(ROOT/f'local/F{case}-pair.tsv',allrows,fmt='%d')
