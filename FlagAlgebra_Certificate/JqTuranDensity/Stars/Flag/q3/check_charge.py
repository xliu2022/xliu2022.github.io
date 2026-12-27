"""Exact verification of the two weighted extension inequalities for PG(2,3).
No external packages. Each bit in a mask indexes a possible set of absent edges.
"""
from itertools import combinations, product
from pathlib import Path
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
import json

def require(v):
    if not v:
        raise ArithmeticError("check failed")

def normal(t):
    a=next(k for k in t if k)
    return tuple(a*k%3 for k in t)

P=[(1,i,j) for i,j in product(range(3),repeat=2)]+[(0,1,i) for i in range(3)]+[(0,0,1)]
V=range(13)
allpts=8191
def elements(u):
    return [i for i in V if (u>>i)&1]
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))%3
lines=[sum(1<<j for j in V if dot(a,P[j])==0) for a in P]
L=[[l for l in lines if l&(1<<i)] for i in V]
require(all(len(row)==4 for row in L))
require(all((u&v).bit_count()==1 for u,v in combinations(lines,2)))

def count_high():
    # Fix the first choice to L[0][0]. Each bit position encodes the
    # six choices at 7,...,12. The other 6 choices are the outer loop.
    N=4**6
    full=(1<<N)-1
    suffix=[]
    for i in range(6):
        block=4**i
        mask=full//((1<<(4*block))-1)*((1<<block)-1)
        suffix.append({l:mask<<(k*block) for k,l in enumerate(L[7+i])})
    def add(planes,x):
        k=0
        while x:
            x,planes[k]=x&planes[k],x^planes[k]
            k+=1
    H=[0]*5
    for i,j in combinations(range(7,13),2):
        l,=set(L[i])&set(L[j])
        add(H,suffix[i-7][l]&suffix[j-7][l])
    count=0
    for t in product(*L[1:7]):
        A=(L[0][0],)+t
        z=sum(x==y for x,y in combinations(A,2))
        B=H[:]
        for i in range(z):add(B,full)
        for u in A:
            for d in suffix:
                if u in d:add(B,d[u])
        count+=(B[4]|B[3]|(B[2]&B[1]&B[0])).bit_count()
    return count

def transformations():
    # Map a chosen incidence at each point by an invertible matrix.
    # Encode the image choice by the corresponding two bits.
    for t in product(range(3),repeat=9):
        if next((x for x in t if x),0)!=1:continue
        a,b,c,d,e,f,g,h,i=t
        if (a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))%3==0:continue
        m=[P.index(normal(((a*x+b*y+c*z)%3,(d*x+e*y+f*z)%3,
                           (g*x+h*y+i*z)%3))) for x,y,z in P]
        require(sorted(m)==list(V))
        tags={l:sum(1<<m[j] for j in elements(l)) for l in lines}
        require(set(tags.values())==set(lines))
        yield [[L[m[j]].index(tags[l])<<(2*m[j]) for l in L[j]] for j in V]


def read(name):
    return json.loads(Path(__file__).with_name(name+".json").read_text("utf8"))

def classify():
    group=list(transformations())
    require(len(group)==5616)
    require({g[0][0] for g in group if max(g[0])==3}==set(range(4)))
    codes=read("orbits")+read("low")
    bottom=set()
    cnt=0
    out=[]
    for code in codes:
        require(type(code)==int and 0<=code<4**13 and code%4==0)
        q=[(code>>(2*j))&3 for j in V]
        A=[L[j][q[j]] for j in V]
        c=sum(x==y for x,y in combinations(A,2))
        require(7<=c<=15 and c!=14)
        if c==15:
            centers=[j for j in V if all(x>>j&1 for x in A)]
            require(len(centers)==1)
            i=centers[0]
            k=[(u&~(1<<i)).bit_count() for u in L[i]]
            require(k==[3]*4)
        orbit=set()
        for g in group:
            v=sum(g[j][q[j]] for j in V)
            if v%4==0:orbit.add(v)
        require(code in orbit and min(orbit) not in bottom)
        bottom.add(min(orbit))
        cnt+=len(orbit)
        out.append((c,A))
    require(count_high()==cnt)
    print("Geometric orbits",len(out),"with a fixed initial choice",cnt,flush=True)
    return out

def cover_cost(mask,M):
    # Exact minimum vertex deletions to leave a graph that can be
    # made triangle-free by deleting at most h more edges, 0 <= h <= 6.
    T=[]
    for i,j,k in combinations(elements(mask),3):
        if M[i]>>j&1 and M[i]>>k&1 and M[j]>>k&1:T.append((i,j,k))
    @lru_cache(None)
    def remove(triangles):
        if not triangles:return 0
        return 1+min(remove(tuple(t for t in triangles if i not in t or j not in t))
                     for i,j in combinations(triangles[0],2))
    ans=[mask.bit_count()]*7
    for d in range(mask.bit_count()+1):
        for points in combinations(elements(mask),d):
            U=set(points)
            k=remove(tuple(t for t in T if not U.intersection(t)))
            for h in range(k,7):
                ans[h]=min(ans[h],d)
        if ans[0]<=d:break
    return ans


unit=10**6
rates=read('charge')
settings=[(422000,785000),(90000,2270000)]
def price(t,j,b,s):
    return rates[t][min(9,j)][min(3,b)][min(3,s)]

def rates_check():
    for t in (0,1):
        for j in range(10):
            for b in range(4):
                f=[price(t,j,b,s) for s in range(10)]
                require(all(type(x)==int and 0<=x<=2010000 for x in f))
                require(sorted(f)==f)
                for s,x in enumerate(f):
                    if b:require(x<=price(t,j,b-1,s))
                    if j+s>=9:require(x<=750010+140000*s)
                    if 2*s>=b:require(x>=750000)
                    else:
                        a=F(x,unit)
                        e=F(f[b-s],unit)
                        require(F(2,3)-e+F(3,16)*(F(2,3)+e-a)**2<=0)
        alg,loss=settings[t]
        require(13*750010+3*225000+loss-980000<=9*(2*unit-alg-2*140000-150000))

def bound(t,c,H):
    alg,loss=settings[t]
    return 980000+(2*unit-alg)*(15-c+H)-loss*(c!=15)

def profile(M,Wset):
    cache={}
    out=[]
    for i,(W,m,g) in enumerate(Wset):
        B=[3]*7
        for x,y in product(W,repeat=2):
            if x&y not in cache:cache[x&y]=cover_cost(x&y,M)
            for k,t in enumerate(cache[x&y]):
                B[k]=min(B[k],2*m-x.bit_count()-y.bit_count()+t)
        out.append((m,g,B))
    return out

def loose(c,h,P,t):
    D=15-c+h
    dp={0:0}
    for m,g,B in P:
        nd={}
        for a in range(min(h,m-g)+1):
            k=h-a
            s=g+a
            b=B[k] if k<=6 else 0
            require(D>=s)
            z=price(t,D-s,b,s)+225000*(m-s<=6)
            for total,w in dp.items():
                if total+a<=2*h:
                    nd[total+a]=max(nd.get(total+a,0),w+z)
        dp=nd
    return dp[2*h]

def center(h,t):
    # At the common point the score is bounded by f(h,0,0).
    # For each 3-point class of the four-partite graph the total a_i
    # is the number d of deletions touching this part.
    best={}
    for d in range(h+1):
        b=max(0,3-(h-d)//3)
        best[d]=max(sum(price(t,h-i,b,i)+225000*(i>=3) for i in p)
                    for p in product(range(d+1),repeat=3) if sum(p)==d)
    return price(t,h,0,0)+225000+max(sum(best[d] for d in p)
                    for p in product(range(h+1),repeat=4) if sum(p)==2*h)

def exact(c,h,M,Wset,first=None):
    edges=[(i,j) for i,j in combinations(V,2) if M[i]>>j&1]
    require(len(edges)==39+c)
    if c==15 and h>=4:
        if first is None:
            Z=[exact(c,h,M,Wset,j) for j in range(len(edges)-h+1)]
            return [max(p) for p in zip(*Z)]
        cuts=[(first,)+q for q in combinations(range(first+1,len(edges)),h-1)]
    else:cuts=list(combinations(range(len(edges)),h))
    N=len(cuts)
    bit=[bytearray((N+7)//8) for e in edges]
    for a,cut in enumerate(cuts):
        for p in cut:bit[p][a>>3]|=1<<(a&7)
    bit=[int.from_bytes(x,"little") for x in bit]
    ix={e:i for i,e in enumerate(edges)}
    tri=[]
    for q in combinations(V,3):
        if all(e in ix for e in combinations(q,2)):
            a,b,d=[bit[ix[e]] for e in combinations(q,2)]
            tri.append((sum(1<<j for j in q),a|b|d))
    full=(1<<N)-1
    cache={}
    def ok(mask):
        if mask not in cache:
            r=full
            for u,bits in tri:
                if u&mask==u:
                    r&=bits
                    if not r:break
            cache[mask]=r
        return cache[mask]
    rules=[]
    D=15-c+h
    for i,(W,m,g) in enumerate(Wset):
        B=[0,0,0]
        for x,y in product(W,repeat=2):
            z=2*m-x.bit_count()-y.bit_count()
            w=x&y
            for k in range(3-z):
                for pts in combinations(elements(w),k):
                    B[z+k]|=ok(w^sum(1<<j for j in pts))
        # d_i = m-g-a. The exact b is the least set bit index,
        # with 3 as default. Packed bytes avoid an integer shift of length N.
        tables=[]
        for a in range(min(h,m-g)+1):
            s=g+a
            require(s<=D)
            tables.append([tuple(price(t,D-s,b,s)+225000*(m-s<=6)
                                 for t in (0,1)) for b in range(4)])
        rules.append((tables,[x.to_bytes((N+7)//8,'little') for x in B]))
    maxima=[0,0]
    for j,cut in enumerate(cuts):
        a=[0]*13
        for ind in cut:
            x,y=edges[ind];a[x]+=1;a[y]+=1
        q=j>>3;r=1<<(j&7)
        u=v=0
        for i,(tables,(b0,b1,b2)) in enumerate(rules):
            k=0 if b0[q]&r else 1 if b1[q]&r else 2 if b2[q]&r else 3
            p0,p1=tables[a[i]][k]
            u+=p0;v+=p1
        if u>maxima[0]:maxima[0]=u
        if v>maxima[1]:maxima[1]=v
    return maxima

def run():
    rates_check()
    cases=classify()
    highs={}
    for c,A in sorted(cases,reverse=True):
        M=[sum(1<<j for j in V if not (A[i]>>j&1 or A[j]>>i&1)) for i in V]
        Wset=[]
        for i in V:
            mask=sum(1<<j for j in V if not (A[j]>>i&1))
            W=[mask&~ell for ell in L[i]]
            m=max(z.bit_count() for z in W)
            g=m-M[i].bit_count()
            require(0<=g<=3 and m<=9)
            Wset.append((W,m,g))
        require(sum(g for W,m,g in Wset)<=2*(15-c))
        if c==15:
            zero,=[i for i in V if not M[i]]
            parts=[line&~(1<<zero) for line in L[zero]]
            for i,(W,m,g) in enumerate(Wset):
                if i==zero:
                    require(m==0)
                    continue
                require(m==9 and g==0 and M[i] in W)
                require(all(x==M[i] or (x.bit_count()<=7 and all((x&v).bit_count()==2
                          for v in parts if not v>>i&1)) for x in W))
        P=None
        for h in range(c-6):
            if c<=8 or (11<=c<=13 and 1<=h<=min(4,c-8)) or (c==15 and 1<=h<=5):
                scores=exact(c,h,M,Wset)
            elif c==15:
                scores=[center(h,t) for t in (0,1)]
            else:
                if P is None:P=profile(M,Wset)
                scores=[loose(c,h,P,t) for t in (0,1)]
            for t,z in enumerate(scores):
                if z>bound(t,c,h):raise ValueError((t,c,h,z,bound(t,c,h),A))
                highs[t,c,h]=min(highs.get((t,c,h),10**9),bound(t,c,h)-z)
    for t in (0,1):
        print("Rule",t,"minimum surplus in millionths",min(y for (i,c,h),y in highs.items() if i==t))
        for c in sorted(set(c for c,A in cases)):
            print(c,[highs[t,c,h] for h in range(c-6)])
    print("Both extension inequalities passed.")

if __name__=="__main__":run()

