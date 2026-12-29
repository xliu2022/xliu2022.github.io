"""Rooted localizing LP for an arbitrary vertex of X."""
import os,numpy as np
from itertools import combinations,permutations
from scipy import sparse
from fractions import Fraction as Q
from pathlib import Path
if not __debug__:raise RuntimeError('assertions required')
h=Q(720,7619)
g=Q(197523360,24380792381)
L=Q('.0408541203371268')
U=Q('.040858428')
def bit(a,b):
    i,j=sorted((a,b))
    return 1<<(i+j*(j-1)//2)
def mask(p):
    return sum(bit(p[i],p[j]) for i,j in [(0,1),(0,3),(0,4),(1,3),(1,2),(4,2)])
def sub(m,p):
    return sum(((m & bit(p[i],p[j]))!=0)*bit(i,j) for j in range(len(p)) for i in range(j))
def labels(n,rt):
    index=np.full(1<<(n*(n-1)//2),-1,'i4')
    representatives=[]
    for code in range(len(index)):
        if index[code]>=0:continue
        neigh=[sub(code,(*range(rt),*p)) for p in permutations(range(rt,n))]
        assert np.min(neigh)==code
        index[neigh]=len(representatives)
        representatives.append(code)
    return np.array(representatives),index
def compute():
    # enumerate undistinguished 6 graphs and binary adjacency words, quotient by automorphisms
    gg=np.zeros(1<<15,bool)
    lab=[]
    perms=list(permutations(range(6)))
    vec=np.arange(64,dtype='i8')
    poly=np.array([sum((vec >> p[j]&1)<<j for j in range(6))for p in perms])
    for x in range(len(gg)):
        if gg[x]:continue
        ext=np.array([sub(x,p) for p in perms])
        gg[ext]=1
        roots=np.min(poly[ext==x],axis=0)
        lab.extend(x+(z<<15) for z in np.unique(roots))
    A=np.array(lab);assert len(A)==5096
    M=len(A); idx=np.arange(M)
    H=np.zeros(1024,'i8');H[[mask(p) for p in permutations(range(5))]]=1
    F=np.zeros(1<<15,'i8');F[[mask(p) for p in permutations(range(6))]]=1
    assert H.sum()==60 and F.sum()==360
    n6,key=labels(6,1)
    assert len(n6)==544
    U=range(6)
    M0=np.zeros((M,544),'i8')
    M1=np.zeros_like(M0)
    PF=np.zeros((M,8),'i8'); PH=np.zeros_like(PF)
    cols={k:np.zeros((M,2),'i8') for k in ['f','h','rF','rH','freq']}
    for v in U:
        C=tuple(t for t in U if t!=v)
        near=(A&bit(v,6)>0).astype('i8')
        typ=key[sub(A,(6,*C))]
        M0[idx,typ]+=1;M1[idx,typ]+=near
        cols['f'][idx,near]+=F[sub(A,(v,*C))]
        cols['h'][idx,near]+=sum(H[sub(A,(v,*p))]for p in combinations(C,4))
        cols['rF'][idx,near]+=F[sub(A,(6,*C))]
        cols['rH'][idx,near]+=sum(H[sub(A,(6,*p))]for p in combinations(C,4))
        cols['freq'][idx,near]+=1
        for witness in C:
            T=tuple(t for t in C if t!=witness)
            cat=sub(A,(6,v,witness))
            c6=sub(A,(6,v,*T))
            PF[idx,cat]+=4*(F[c6]-F[c6^1])
            for U3 in combinations(T,3):
                c5=sub(A,(6,v,*U3))
                PH[idx,cat]+=H[c5]-H[c5^1]
    cols.update(M0=M0,M1=M1,PH=PH,PF=PF,code=A)
    return cols
def rows(c,lo,hi,l,r):
    # all rows are >=0, parameters exact. lo <= degree <= hi, l<=d<=r.
    blo=1-r;bhi=1-l
    flo=(L-blo**5*h)/r**5
    fhi=U/l**5
    k=5*bhi/l; k0=5*blo/r
    hl=(L-5*r*bhi**4*h-bhi**5*g)/r**5
    gl=Q(197523360,24380792381)
    hl=max(hl,Q('.090049'))
    yield 'root+', 5*c['rF'].sum(1),k,c['rH'].sum(1),-30*flo
    yield 'root-', -5*c['rF'].sum(1),-k0,c['rH'].sum(1),30*fhi
    yield 'H', c['h'].sum(1),Q(0),0,-30*hl
    yield 'Hmax', -c['h'].sum(1),Q(0),0,30*h
    yield 'G',c['f'].sum(1),Q(0),0,-6*gl
    yield 'Gh',5*c['f'].sum(1),6*blo/r,c["h"].sum(1), -30*(gl+6*blo/r*h)
    for j in (0,1):
        yield 'vert+'+str(j),5*c['f'][:,j],k,c['h'][:,j],-5*flo*c['freq'][:,j].astype(object)
        yield 'vert-'+str(j),-5*c['f'][:,j],-k0,c['h'][:,j],5*fhi*c['freq'][:,j].astype(object)
    for j in range(8):
        z=c['PH'][:,j]
        if max(z)*min(z)!=0:
            yield 'pairsign'+str(j),c['PF'][:,j],4*blo/r,z, (4*bhi/l-4*blo/r)*np.maximum(z,0).astype(object)
            continue
        yield 'pair'+str(j),c['PF'][:,j],4*bhi/l if z.max()>0 else 4*blo/r,z,0
    for j in range(544):
        yield 'lo'+str(j),c['M1'][:,j],-lo,c['M0'][:,j],0
        yield 'hi'+str(j),-c['M1'][:,j],hi,c['M0'][:,j],0
