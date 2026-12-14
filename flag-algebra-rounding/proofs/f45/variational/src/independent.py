"""Direct enumeration on labelled subsets. Independent of the compiled table and its mask extraction."""
from itertools import combinations,permutations
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as Fr
from math import comb
import json
ROOT=Path(__file__).resolve().parents[1];C=ROOT/'certificates'
P=[(i,i+1) for i in range(5)]
T=[(0,2),(0,3),(1,2),(1,3),(2,3),(0,4),(3,5)]
F=[(0,1),(0,2),(1,3),(2,3),(0,4),(1,5)]
L=Fr(345600,7174453);D=630*90*40320*2**92;U=Fr(4830250357321271604764341340279,100273143182115802266829062144000)
def bit(i,j):
    i,j=sorted((i,j));return 1<<(j*(j-1)//2+i)
def encode(edges,order):
    return sum(bit(order[u],order[v]) for u,v in edges)
def read_graph(h):
    n=ord(h[0])-63
    return [[int(bool((ord(h[1+((bit(i,j).bit_length()-1)//6)])-63)&(1<<(5-(bit(i,j).bit_length()-1)%6)))) if i!=j else 0 for j in range(n)] for i in range(n)]
def card(B,vertices):
    return sum(1<<u for u,(x,y) in enumerate(( (vertices[i],vertices[j]) for j in range(len(vertices)) for i in range(j))) if B[x][y])
@lru_cache(None)
def tables():
    flags=json.loads((C/'orbits.json').read_text())
    A={encode(F,p) for p in permutations(range(6))}
    det={};pairs={}
    for z,es in enumerate((P,T),1):
        for p in permutations(range(6)):
            m=encode(es,p);det[m]=z
            for j,d in enumerate(flags['orbits']):
                if d['shape']!=('P6','T')[z-1]:continue
                a,b=d['pair'];pairs[m,tuple(sorted((p[a],p[b])))]=j
    assert len(det)==1080 and len(pairs)==1080*15 and len(A)==360
    rooted={};five={}
    for k,(g,v) in enumerate(flags['five_rooted_flags']):
        es=[(i,j) for i,j in combinations(range(5),2) if g&bit(i,j)]
        for p in permutations(range(5)):rooted[encode(es,p),p[v]]=k
    for g in range(1024):
        if g in five:continue
        u=max(five.values(),default=-1)+1
        es=[(i,j) for i,j in combinations(range(5),2) if g&bit(i,j)]
        for p in permutations(range(5)):five[encode(es,p)]=u
    assert len(rooted)==5120 and len(five)==1024
    return A,det,pairs,rooted,five
def count(h,pairs_needed=True,extra_block=False):
    B=read_graph(h);A,K,orbits,rooted,five=tables();V=tuple(range(10))
    cs={v:card(B,v) for v in combinations(V,6)};cv={v:card(B,v) for v in combinations(V,5)}
    f=p=t=0;s=[0]*24;hit=[0]*90;allv=[0]*90;joint=[0]*595;extra=[]
    for v,m in cv.items():
        for i in range(5):allv[rooted[m,i]]+=1
        if v[0]==0:
            rest=tuple(i for i in V if i not in v)
            a,b=sorted((five[m],five[cv[rest]]));joint[b*(b+1)//2+a]+=1
    for v,m in cs.items():
        if m not in A and m not in K:continue
        rest=tuple(i for i in V if i not in v)
        if m in A:
            f+=1
            for a in v:
                u=tuple(sorted(rest+(a,)));hit[rooted[cv[u],u.index(a)]]+=1
            if extra_block:
                deg={i:sum(B[i][j] for j in v) for i in rest}
                def ix(x,y):
                    a,b=sorted((deg[x],deg[y]));return 2*(b*(b+1)//2+a)+B[x][y]
                for k in range(1,4):
                    other=[x for i,x in enumerate(rest) if i not in (0,k)]
                    extra.append((ix(rest[0],rest[k]),ix(*other)))
        else:
            p+=K[m]==1;t+=K[m]==2
            if pairs_needed:
                for i,j in combinations(range(6),2):
                    a,b=v[i],v[j];u=tuple(sorted(rest+(a,b)));g=cs[u]
                    s[orbits[m,(i,j)]]+=int(g in A)-int((g^bit(u.index(a),u.index(b))) in A)
    return f,p,t,s,hit,allv,joint,extra
def er():
    p=Fr(2,5);r=360*p**6*(1-p)**9;q=360*p**5*(1-p)**10+720*p**7*(1-p)**8
    v=[Fr(0)]*90;rt=tables()[3]
    for g in range(1024):
        k=g.bit_count();v[rt[g,0]]+=p**k*(1-p)**(10-k)
    return r,q,v
def er_extension():
    p=Fr(2,5);d=[comb(6,j)*p**j*(1-p)**(6-j) for j in range(7)]
    return [d[a]*d[b]*(1+(a!=b))*(p if e else 1-p) for b in range(7) for a in range(b+1) for e in (0,1)]
