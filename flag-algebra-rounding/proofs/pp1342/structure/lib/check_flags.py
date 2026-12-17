"""Exact all-host verification, with an independent combinatorial encoding.
Only NumPy (to read npz) and Python exact integer arithmetic are required.
"""
import sys,math
from pathlib import Path
import numpy as np
from fractions import Fraction as Q
from itertools import combinations as choose, permutations
from functools import lru_cache
def order(p):
    return tuple(sorted(range(len(p)),key=p.__getitem__))
def perm(p):
    q=order(p)
    return tuple(q.index(i) for i in range(len(q)))
P=tuple(range(7))
ranks={p:i for n in range(1,6) for i,p in enumerate(permutations(range(n)))}
D=tuple(permutations(range(4),2))
target=(0,2,3,1)
@lru_cache(None)
def code(v):return perm(v)
@lru_cache(None)
def pattern(w,I):return code(tuple(w[i]for i in I))
def layouts(n):
    k=(7+n)//2
    dic={}
    offset={1:0,3:1,5:7}[n]
    count=[0]*math.factorial(n)
    for positions in choose(range(k),n):
        for p in permutations(range(k)):
            rank=ranks[pattern(p,positions)]
            dic[positions,p]=(rank+offset,count[rank])
            count[rank]+=1
    assert min(count)==max(count)=={1:96,3:200,5:36}[n]
    def flag(root,extra):
        t=tuple(sorted(root+extra))
        return t,tuple(t.index(j)for j in root)
    def once():
        for r in choose(P,n):
            free=tuple(i for i in P if i not in r)
            for a in choose(free,k-n):
                if free[-1] in a:continue
                b=tuple(i for i in free if i not in a)
                yield flag(r,a),flag(r,b)
    return dic,tuple(once())
def verify(fname,threshold=None,export=False,alpha=None,band=None):
    f=np.load(fname,allow_pickle=False)
    L,U=Q(str(f['lo'])),Q(str(f['up']))
    assert 0<L<U<1
    T=1<<int(f['power'])
    nc=[96]+[200]*6+[36]*120
    if 'q127' in f:nc+=[5]*120
    extra=len(nc)>127
    lin=f['lin']
    assert lin.dtype==np.int64 and lin.shape in ((192,),(480,)) and min(lin)>=0
    lin=lin.tolist()
    terms=[layouts(t) for t in (1,3,5)]
    def gram(k,n):
        z=f['q'+str(k)]
        assert z.dtype==np.int64 and z.ndim==2 and z.shape[0]==n
        vec=z.tolist()
        return [[sum(x*y for x,y in zip(row1,row2)) for row2 in vec]for row1 in vec]
    G=[gram(k,n)for k,n in enumerate(nc)]
    den=math.lcm(L.denominator,U.denominator)
    low,up=int(den*L),int(den*U)
    common=420*den*T*T
    if alpha is not None:
        assert len(alpha)==128 and min(alpha)>=0 and T==2**42 and not extra and len(lin)==192
    def host(p):
        R={a:pattern(p,a) for i in (4,5,6) for a in choose(P,i)}
        val=sum(v==target for v in R.values())*12*den*T*T
        weights=0
        weighted=0
        lower_mass=0
        for (dic,comb),mult in zip(terms,[6,4,20]):
            g=0
            for (a,r),(b,s) in comb:
                h,i=dic[r,R[a]]
                k,j=dic[s,R[b]]
                assert h==k
                g+=G[h][i][j]
                if alpha is not None:weighted+=mult*den*G[h][i][j]*alpha[h+1]
                if mult==6:
                    for t,flag in ((i,R[b]),(j,R[a])):
                        q=den*int(flag==target)
                        val+=3*T*((q-low)*lin[t]+(up-q)*lin[96+t])
                        weights+=3*T*lin[96+t]
                        lower_mass+=3*T*lin[t]
                        if alpha is not None:weighted+=3*T*((q-low)*lin[t]+(up-q)*lin[96+t])*alpha[0]
            val+=mult*den*g
        if extra:
            for r in choose(P,5):
                a,b=(i for i in P if i not in r)
                W=G[127+ranks[R[r]]]
                for i,x in enumerate(r):
                    for j,y in enumerate(r[:i+1]):
                        if i==j:
                            indicator=a<x<b and p[a]<p[b]<p[x]
                        else:
                            indicator=R[tuple(sorted((a,b,x,y)))]==target
                        coeff=20*W[i][j]*(1 if i==j else 2)
                        val+=coeff*(up-den*indicator)
                        weights+=coeff
        if len(lin)>192:
            for r in choose(P,4):
                a=192+ranks[R[r]]*12
                rest=tuple(i for i in P if i not in r)
                for j,(s,t)in enumerate(D):
                    root=r[s]
                    seq=tuple(p[i]if i!=root else p[r[t]] for i in sorted(rest+(root,)))
                    coeff=12*T*lin[a+j]
                    val+=coeff*(up-den*int(code(seq)==target))
                    weights+=coeff
        return val,weights,weighted,lower_mass
    allvals=[host(p) for p in permutations(P)]
    value=max(s for s,w,_,_ in allvals)
    weight=max(w for s,w,_,_ in allvals)
    if band is not None:
        assert not extra and len(lin)==192
        # At a maximizing permuton the two stationary quantities at the
        # actual density cancel exactly. Subtract density from each host line.
        lines=[(s-up*w+low*r,common-den*(w-r)) for s,w,_,r in allvals]
        if band=="rows":return lines,common
        print('band',fname,'nominal row max',float(Q(value,common)))
        print('lower endpoint',float(max(Q(a,b) for a,b in lines if b>0)))
        print('upper endpoint',float(min([Q(a,b) for a,b in lines if b<0]+[Q(1)])))
        for x in map(Q,band):
            margin=min(b*x-a for a,b in lines)/common
            print('at',x,'smallest margin',float(margin))
            assert margin>0
        assert Q(band[0])<=Q(band[1])
        print('PASS two endpoints of the entire interval',band)
        return
    assert value>common*L and value<common*U
    print('PASS',Path(fname).name,len(allvals),'permutations,',len(G),'Gram matrices,',len(lin),'nonnegative coefficients')
    print('Upper',Q(value,common),float(Q(value,common)))
    print('Max coefficient of a putative excess over U',float(Q(weight,common//den)))
    if weight<=common//den:print('No a priori upper bound needed.')
    else:print('Uses prior upper bound',U)
    if threshold is not None:assert value<common*Q(threshold)
    if export:
        assert (L,U)==(Q(".198836597"),Q(".198837287")) and weight<=common//den and value<common*Q(".198837082")
        return [v for v,_,_,_ in allvals],common,[u for _,_,u,_ in allvals]
    return Q(value,common)
if __name__=='__main__':
    if len(sys.argv)==4:verify(sys.argv[1],band=sys.argv[2:])
    else:verify(*sys.argv[1:])
