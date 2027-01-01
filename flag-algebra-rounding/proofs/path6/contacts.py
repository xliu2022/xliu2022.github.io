"""Exact pair and adjacent error bounds. Enumerate color strings in the path order."""
from fractions import Fraction as Q
from itertools import product, combinations
from collections import Counter, defaultdict
from math import factorial as fac,prod
def typ(i,j):
    return int(j==i+1)+2*int(i==j+1)
def arc(i,j):
    return int(j==(i+1)%7)+2*int(i==(j+1)%7)
def tables():
    pair=defaultdict(set);triple=defaultdict(set)
    for w in product(range(7),repeat=6):
        if 0 not in w:continue
        bad={(i,j) for i,j in combinations(range(6),2) if w[i]!=w[j] and typ(i,j)!=arc(w[i],w[j])}
        for x in range(6):
            if w[x]:continue
            for y in range(6):
                j=w[y]; r=typ(x,y); xy=tuple(sorted((x,y)))
                if j==0 or xy not in bad:continue
                if len(bad)==1:
                    pair[j,r].add(tuple(sorted((c,typ(x if c==0 else y,i) if c in (0,j)else 0)for i,c in enumerate(w)if i not in (x,y))))
                elif len(bad)<=3:
                    for z in range(6):
                        if z in (x,y) or any(i not in (x,y,z)for a in bad for i in a):continue
                        triple[j,r,w[z],typ(x,z),typ(y,z)].add(tuple(sorted(c for i,c in enumerate(w)if i not in (x,y,z))))
    return pair,triple
def fall(a,h):return prod(range(a-h+1,a+1))
def weights(bag,j,x,y):
    f=Counter(bag)
    a=Q(24,prod(fac(z)for z in f.values()))
    for c,h in ((0,x),(j,y)):
        t=[f[c,i] for i in range(3)]
        a*=Q(prod(fall(u,v)for u,v in zip(h,t)),fall(sum(h),sum(t)))
    return a
def polys(d=6):
    pair,triple=tables()
    grid=[(a,b,d-a-b) for a in range(d+1)for b in range(d+1-a)]
    for j in range(1,7):
        outer=set(range(7))-{0,j}
        for r in range(3):
            if r==arc(0,j):continue
            good=[(Q(24),w) for w in combinations(outer,4)]
            slots=sorted(pair[j,r])
            for x,y in product(grid,repeat=2):
                bad=[(-weights(b,j,x,y),tuple(i for i,s in b)) for b in slots]
                yield 4,(j,r,x,y),good+bad
            for h,a,b in product(range(7),range(3),range(3)):
                if (h==0 or arc(0,h)==a) and (h==j or arc(j,h)==b):continue
                good=[(Q(6),w)for w in combinations(outer-{h},3)] if h in outer else []
                wrong=[(Q(6,prod(fac(x)for x in Counter(w).values())),w) for w in triple[j,r,h,a,b]]
                yield 3,(j,r,h,a,b),good+wrong
from itertools import permutations
from functools import lru_cache
from math import sqrt
def compressed(poly):
    d=defaultdict(Q)
    for a,k in poly:d[tuple(sorted(k))]+=a
    return [(a,x)for x,a in d.items()if a]
@lru_cache(None)
def dot(x,y):
 if not x:return 1
 return sum((7*(x[0]==u)-1)*dot(x[1:],y[:i]+y[i+1:])for i,u in enumerate(y))
@lru_cache(None)
def inner(x,y):
 if x>y:return inner(y,x)
 d=len(x)
 return tuple(sum(dot(i,j)for i in combinations(x,k)for j in combinations(y,k)) for k in range(1,d+1))
def norms(poly):
 P=compressed(poly);s=sum(a for a,x in P)
 if not P:return []
 d=len(P[0][1]);b=[Q(0)]*d
 for i,(a,x) in enumerate(P):
  for k0 in range(i+1):
   v,y=P[k0];z=a*v*(1 if k0==i else 2);D=inner(x,y)
   for k,c in enumerate(D):b[k]+=z*c
 return [s/7**d]+[v/(7**(2*d+j)*fac(j)) for j,v in enumerate(b,1)]
def canonical(p):
 g=compressed(p);return tuple(sorted(g))
def collect():
 seen=set();a=[];h={}
 for d,k,y in polys(6):
    if d==3:
        j,r,v,x,z=k
        if v==0 or x==arc(0,v):continue
        if v!=j and z!=arc(j,v):
            # all three pairs incorrect
            y=y[:4]+[(c/3,w)for c,w in y[4:]]
        h[k]=norms(y)or [Q(0)]*4
        continue
    u=canonical(y)
    if u in seen:continue
    seen.add(u);a.append((k,norms(y)))
 return a,h
def stationary(G,S):
    # Every maximizer of minimal support has a nonsingular bordered matrix.
    # Compute its possible stationary value by exact row reduction.
    n=len(S)
    R=[[Q(G[x][y]) for y in S]+[Q(-1),Q(0)]for x in S]+[[Q(1)]*n+[Q(0),Q(1)]]
    for i in range(n+1):
       a=next((z for z in range(i,n+1) if R[z][i]),None)
       if a is None:return
       R[a],R[i]=R[i],R[a]
       v=R[i][i]
       R[i]=[x/v for x in R[i]]
       for j in range(n+1):
          if j!=i and R[j][i]:
             u=R[j][i];R[j]=[x-y*u for x,y in zip(R[j],R[i])]
    if all(R[j][-1]>0 for j in range(n)):return R[-1][-1]
def verify():
 assert __debug__
 a,h=collect()
 assert len(h)==432
 assert all(z[0]>=Q('.02949')and all(u<=Q(k)**2 for u,k in zip(z[1:],['.0593','.0355','.016','.00376'])) for _,z in a)
 assert all(all(u<=Q(k)**2 for u,k in zip(z[1:],['.09885','.0714','.0157']))for z in h.values())
 T=[(j,i)for j in range(1,7)for i in range(3)if i!=arc(0,j)]
 G=[[max(h[j,f,v,g,t][0]for t in range(3))for v,g in T]for j,f in T]
 assert all(G[x][y]==G[y][x]for x in range(12)for y in range(12))
 top=Q(0);cnt=0
 for m in range(1,1<<12):
   S=[i for i in range(12)if m>>i&1]
   # Every two active coordinates must have strictly negative second variation.
   if any(G[i][i]+G[j][j]>=2*G[i][j]for i,j in combinations(S,2)):continue
   y=stationary(G,S)
   if y is not None:top=max(top,y)
   cnt+=1
 assert top==Q(242,2401)<Q('.1008')
 print('PASS contact tensors',len(a),len(h),'systems',cnt,'maximum',top,flush=True)
 for row in G:print(*[343*x for x in row])
def other():
 # Four roots: incidence graph of the two missing positions is loopless and K4-free.
 f=defaultdict(set)
 for p in permutations(range(6)):
    z=tuple(typ(x,y)for x,y in combinations(p[:4],2))
    u,v=(tuple(typ(x,y)for x in p[:4])for y in p[4:])
    assert u!=v
    f[z].add((u,v))
 assert len(f)==72
 for E in f.values():
    V=set(x for x,y in E)
    assert all((y,x)in E for x,y in E)
    assert all(not all(ij in E for ij in combinations(q,2)) for q in combinations(V,4))
 for i,j in combinations(range(7),2):
    U={v for v in range(7)if v!=i and v!=j and arc(i,v)!=arc(j,v)}
    assert len(U)>=2
    if len(U)==2:assert arc(i,j)!=0
 for i in range(7):
    pairs=[{v for v in range(7)if v not in [i,j]and arc(i,v)!=arc(j,v)}for j in [(i-1)%7,(i+1)%7]]
    assert not(pairs[0]&pairs[1])
 print('PASS four-anchor extensions and differentiating sets')
if __name__=='__main__':other();verify()
