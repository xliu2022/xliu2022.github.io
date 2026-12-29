"""Rooted localizing LP for an arbitrary vertex for F63."""
import os,numpy as np
from itertools import combinations,permutations
from scipy import sparse
from fractions import Fraction as Q
from pathlib import Path
if not __debug__:raise RuntimeError('assertions required')
L=Q('.08991073600177990580')
U=Q('.0905122898419605')
def bit(a,b):
    i,j=sorted((a,b))
    return 1<<(i+j*(j-1)//2)
def mask(p):
    return sum(bit(p[i],p[j]) for i,j in [(0,1),(0,2),(0,3),(0,5),(1,2),(1,3),(4,5)])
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
    F=np.zeros(1<<15,'i8');F[[mask(p) for p in permutations(range(6))]]=1
    assert F.sum()==360
    n6,key=labels(6,1)
    assert len(n6)==544
    U=range(6)
    M0=np.zeros((M,544),'i8')
    M1=np.zeros_like(M0)
    PF=np.zeros((M,8),'i8')
    cols={k:np.zeros((M,2),'i8') for k in ['f','rF','freq']}
    for v in U:
        C=tuple(t for t in U if t!=v)
        near=(A&bit(v,6)>0).astype('i8')
        typ=key[sub(A,(6,*C))]
        M0[idx,typ]+=1;M1[idx,typ]+=near
        cols['f'][idx,near]+=F[sub(A,(v,*C))]
        cols['rF'][idx,near]+=F[sub(A,(6,*C))]
        cols['freq'][idx,near]+=1
        for witness in C:
            T=tuple(t for t in C if t!=witness)
            cat=sub(A,(6,v,witness))
            c6=sub(A,(6,v,*T))
            PF[idx,cat]+=4*(F[c6]-F[c6^1])
    cols.update(M0=M0,M1=M1,PF=PF,code=A)
    return cols
def rows(c,lo,hi,l=L,r=U):
    yield 'root+',5*c['rF'].sum(1),Q(0),0,-30*l
    yield 'root-',-5*c['rF'].sum(1),Q(0),0,30*r
    for j in (0,1):
        yield 'vert+'+str(j),c['f'][:,j],Q(0),0,-l*c['freq'][:,j].astype(object)
        yield 'vert-'+str(j),-c['f'][:,j],Q(0),0,r*c['freq'][:,j].astype(object)
    for j in range(8):
        yield 'pair'+str(j),c['PF'][:,j],Q(0),0,0
    for j in range(544):
        yield 'lo'+str(j),c['M1'][:,j],-lo,c['M0'][:,j],0
        yield 'hi'+str(j),-c['M1'][:,j],hi,c['M0'][:,j],0
