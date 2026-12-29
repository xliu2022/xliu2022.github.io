from itertools import permutations
from math import comb
import sys
def mov(g,p):
    def bit(i,j):
        i,j=sorted((i,j));return 1<<(j*(j-1)//2+i)
    return sum(bit(p[i],p[j])for j in range(len(p))for i in range(j)if g&bit(i,j))
def local():
    for t in [1,3,5]:
        m=(7+t)//2; b=comb(t,2)
        labels={}
        flags=[]
        for g in range(1<<(comb(m,2)-b)):
            k=min(mov(g<<b,tuple(range(t))+p)for p in permutations(range(t,m)))
            flags.append(labels.setdefault(k,len(labels)))
        for g in range(1<<b):
            if min(mov(g,(0,)+p)for p in permutations(range(1,t)))==g:
                yield dict(t=t,root=g,n=len(labels),flag=flags)
if __name__=='__main__':
    v=list(local()); print(len(v))
    for q in v:print(q['t'],q['root'],q['n'],len(q['flag']),*q['flag'])
