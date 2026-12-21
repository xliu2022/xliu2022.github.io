"""Second check on the interval arithmetic. Interpolate weighted rows of degree
five from six rational evaluations. No power-basis or endpoint-product code.
"""
from fractions import Fraction as F
from math import comb
from rows import rows, projections
import numpy as np
import json
import os
from concurrent.futures import ProcessPoolExecutor

def gather(node,A=425000,B=575000,d=0,h=820000):
    if node[0]=='q':
        _,r,x,y=node
        assert d<r<h
        yield from gather(x,A,B,d,r)
        yield from gather(y,A,B,r,h)
    elif node[0]=='a':
        _,r,x,y=node
        assert A<r<B
        yield from gather(x,A,r,d,h)
        yield from gather(y,r,B,d,h)
    else:
        yield node,A,B,d,h

def inverse():
    mat=[[F(comb(5,j)*i**j*(5-i)**(5-j),5**5) for j in range(6)]+
         [F(int(i==j)) for j in range(6)] for i in range(6)]
    for i in range(6):
        z=mat[i][i]
        mat[i]=[w/z for w in mat[i]]
        for j in range(6):
            if i!=j:mat[j]=[v-mat[j][i]*w for v,w in zip(mat[j],mat[i])]
    return np.array([r[6:] for r in mat],object)

def check(box):
    (left,right),A,B,d,h=box
    R,D=projections()
    R=R.astype(object)*F(1,D)
    values=[]
    for i in range(6):
        a=F((5-i)*A+i*B,5*10**6)
        rows0=rows(a,F(d,10**6),F(h,10**6))
        assert all(type(x) in (int,F) for x in rows0.flat)
        M=np.vstack((rows0,R))
        s=np.zeros(44,object)
        for group,weight in [(left,5-i),(right,i)]:
            for j,m in group:
                assert type(m)==int and m>0 and 0<=j<len(M)
                s=s+M[j]*(weight*m)
        values.append(s)
    coeff=inverse()@np.array(values,object)
    for r in coeff:assert r[0]+sum(max(0,x) for x in r[1:])<0
    return 6

if __name__=='__main__':
    assert __debug__
    with open("boxes.json") as f:boxes=list(gather(json.load(f)))
    workers = min(10, int(os.environ.get('OMP_NUM_THREADS', '8').split(',')[0]))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        print("independent degree-five interpolation, controls",sum(pool.map(check,boxes)))
