"""Check the detector and mass iteration by distinct rooted embeddings and all 45 color pairs."""
from fractions import Fraction as F
from itertools import combinations,product,permutations
from math import comb,factorial,isqrt
from functools import lru_cache
from pathlib import Path
from collections import Counter
import json
from patterns import ROOT,HERE,EDGES,bit,mask,subid,ORB,PATTERNS,L

def up(v):
    den=10**12;n=isqrt(int(v*den*den))
    return F(n+(F(n,den)**2<v),den)
@lru_cache(None)
def witnesses():
    out=[];p=mask(EDGES)
    for u,v in combinations(range(10),2):
        fam=[]
        for k in (3,4):
            for s in combinations([i for i in range(10) if i not in (u,v)],k):
                h=tuple(sorted((u,v,*s)));g=subid(p^bit(u,v),h);name=ORB[k+2].get(g)
                if name in ('P6','bull','house'):fam.append(s)
        assert Counter(map(len,fam))==(Counter({4:12}) if (u,v) in EDGES else Counter({3:8,4:4}));out.append(fam)
    return out
def packed(s,e,mu):
    h=F(1,10)-up(9*s/10);ws={}
    for k,z in ((3,F(405,1000)),(4,F(273375,10**6))):
        rest=50*s+sum(comb(k,d)*up(100*s/k)**d for d in range(3,k+1))
        ws[k]=factorial(k+2)*max(h**k,(1-10*up(F(k*(10-k),10)*s)-rest)/10**k)/z
    a=[];b=[];c=[]
    for fam in witnesses():
        den=sum(ws[len(s)] for s in fam);a.append(den)
        b.append(max(sum(ws[len(s)] for s in fam if j in s) for j in range(10))/(h*den))
        c.append(max(sum(ws[len(s)] for s in fam if j in s and i in s) for i,j in combinations(range(10),2))/(h*h*den))
    return min(a)*(1-max(b)*mu-max(c)*e)

@lru_cache(None)
def nominal():
    # Start with the labelled copies of the tree. Every prescribed cross-color
    # bit, apart from the root pair, must match. Count weak color assignments.
    edges=PATTERNS['F26'][1];copies=sorted({mask((p[i],p[j]) for i,j in edges) for p in permutations(range(6))});out=[]
    allbits=(1<<15)-1
    for root in (7,1):
        good=Counter()
        for tail in product(range(10),repeat=4):
            a=(0,root,*tail);forced=0;free=1
            for j in range(2,6):
                for i in range(j):
                    if a[i]==a[j]:free|=bit(i,j)
                    elif tuple(sorted((a[i],a[j]))) in EDGES:forced|=bit(i,j)
            if any(g&(allbits^free)==forced for g in copies):good[tuple(a.count(i) for i in range(10))]+=1
        N=sum(good.values());A=[[sum(w*(10*n[i]-6)*(10*n[j]-6) for n,w in good.items()) for j in range(10)] for i in range(10)]
        tr=sum(sum(w*y*y for y in n) for n,w in good.items());u=min(sum(A[i][i] for i in range(10)),max(sum(abs(t) for t in row) for row in A))
        out.append((N,up(F(N*u,100)),up(F(N*tr))))
    assert [n for n,x,y in out]==[1056,746]
    return out
def radial(s,e,mu):
    h=F(1,10)-up(9*s/10);H=F(1,5)-h
    g0=max(H**4*(10*x+(1/h-10)*y) for n,x,y in nominal());c0=max(n for n,x,y in nominal())*H**4
    b={r:up(t/h**2-F(r*r,10)/H**2+(6-r)/h) for r,t in ((2,2),(3,5),(4,8))}
    g=30*min(b[2],g0+2*mu*b[3]+6*e*b[4]);v=30*min(1,c0+2*mu+6*e)
    A=json.loads((ROOT/'certificates/deficit.json').read_text());slope=2*F(A['quadratic'])-sum(k*up(F(n))*up(s)**(k-2) for k,n in enumerate(A['squared_norms'],3))
    U=F(json.loads((ROOT/'certificates/outcome.json').read_text())['upper'])
    assert slope>0 and h>0 and up(10*H**10)*h<=1-10*H**6 and U<2*L
    return min((g+6*v/h)*e,(g*e+6*U*up(10*H**10)))/slope,(g+6*v/h)/slope

def run():
    m=json.loads((HERE/'conclusions.json').read_text());old=json.loads((HERE/'detection.json').read_text());S=F(647,10**6)
    assert F(old['general_C'])>=radial(S,S,F(2))[1]**2
    assert packed(S,S,F(1,25))==F(old['packed_at_mu_04'])
    for t,v in m['same_partition'].items():
        s=e=S;mu=F(t)
        for row in v['iterations']:
            ne,ns=map(F,row);c=packed(s,e,mu);assert ne<=e and (ne==e or (c>0 and ne*c>=F(v['Q'])))
            assert ns<=s and (ns==s or ns>=radial(s,ne,mu)[0]**2)
            s,e=ns,ne
        assert s+e==F(v['total']) and e+s<F(15,10**5)
    return dict(all_color_pairs=45,ordered_tail_words=20000,ideal_tail_counts=[q[0] for q in nominal()],conditional_moment_thresholds=list(m['same_partition']))
if __name__=='__main__':
 v=run();print(v,flush=True)
