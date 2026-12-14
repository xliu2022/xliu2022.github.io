"""Rebuild the slacks for the complement of the butterfly from the public Gram data."""
from fractions import Fraction
from itertools import permutations
from math import comb
from pathlib import Path
import gzip
import json
import numpy as np

def induced(graphs, vertices):
    bits=[(graphs >> (comb(vertices[j],2)+vertices[i]) & 1) << (comb(j,2)+i)
          for j in range(len(vertices)) for i in range(j)]
    return sum(bits)

def check_psd(M):
    # Fraction-free symmetric elimination. A zero diagonal forces a zero row.
    prev=1
    while len(M):
        pivot=M[0,0]
        assert pivot>=0
        if not pivot:
            assert not M[0].any()
            M=M[1:,1:]
            continue
        T=pivot*M[1:,1:]-M[1:,0:1]*M[0,1:]
        assert not (T%prev).any()
        M=T//prev
        prev=pivot

def matrix(upper,n):
    assert len(upper)==n*(n+1)//2 and all(type(x) is int for x in upper)
    M=np.zeros((n,n),dtype=object)
    i,j=np.triu_indices(n)
    M[i,j]=M[j,i]=upper
    check_psd(M)
    return M

def typed_flags(t,blocks):
    k=(7+t)//2
    lookup=np.full(1<<comb(k,2),-1,dtype='i4')
    # Unused types contribute zero. Each root ordering labels a separate flag.
    products=[]
    size=1
    for block in blocks:
        if block['t']!=t:continue
        flags=block['flags']
        n=len(flags)
        M=matrix(block['upper'],n)
        products.append((size,M))
        for i,g in enumerate(flags):
            assert 0<=g<len(lookup)
            for p in permutations(range(t,k)):
                order=list(range(t))+list(p)
                h=sum(((g>>(comb(max(a,b),2)+min(a,b)))&1)<<(comb(j,2)+i0)
                      for j,b in enumerate(order) for i0,a in enumerate(order[:j]))
                assert lookup[h] in (-1,size+i)
                lookup[h]=size+i
        size+=n
    G=np.zeros((size,size),dtype=object)
    for start,M in products:
        G[start:start+len(M),start:start+len(M)]=M
    lookup[lookup<0]=0
    return lookup,G

def slacks(table,hits):
    data=json.loads(gzip.decompress(Path(__file__).with_name('butterfly.json.gz').read_bytes()))
    den=data['denominator']
    assert type(den) is int and den>0
    assert all(b['t'] in (1,3,5) for b in data['blocks'])
    # Sum over every labelled graph on seven vertices. Table indexes the complement,
    # since the stored Gram matrices refer to the complement problem.
    orbit=np.bincount(table)
    assert len(orbit)==1044 and min(orbit)>0 and len(table)==2**21
    acc=np.zeros(1044,dtype=object)
    for t in (1,3,5):
        k=(7+t)//2
        lookup,G=typed_flags(t,data['blocks'])
        for a in range(0,len(table),1<<16):
            masks=np.arange(a,a+(1<<16),dtype='i8')
            left=lookup[masks&((1<<comb(k,2))-1)]
            right=lookup[induced(masks,list(range(t))+list(range(k,7)))]
            np.add.at(acc,table[masks^((1<<21)-1)],G[left,right])
    return np.array([Fraction(5,32)-Fraction(int(h),21)-Fraction(int(g),den*int(z))
                     for h,g,z in zip(hits,acc,orbit)],dtype=object)
