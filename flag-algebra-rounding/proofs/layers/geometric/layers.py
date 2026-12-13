"""Exact arithmetic for the ordered-layer construction in oriented graph 22."""
import json
from fractions import Fraction as F
from math import comb
from pathlib import Path

def split_bernstein(v):
    left=[];right=[]
    while v:
        left.append(v[0]);right.append(v[-1])
        v=[(a+b)/2 for a,b in zip(v,v[1:])]
    return left,right[::-1]

def geometric_upper():
    # b is the weight outside the middle layer and q the ratio of tail weights.
    U=F(244054,10**6)
    A=[1,1,1]; B=[1,1,1,1]
    coeff=[[F(0) for _ in range(7)] for _ in range(5)]
    for i in range(len(A)):
        for j in range(len(B)):
            for power,value in [(0,2*U),(2,-6),(3,12),(4,-6)]:
                coeff[power][i+j]+=value
    for i in range(len(B)):
        coeff[3][1+i]-=6;coeff[3][2+i]+=6
    for i in range(len(A)):
        coeff[4][1+i]+=3;coeff[4][2+i]-=3
    u,v=4,6
    start=[[sum(coeff[a][b]*F(comb(i,a),comb(u,a))*F(comb(j,b),comb(v,b))
                for a in range(i+1) for b in range(j+1)) for j in range(v+1)] for i in range(u+1)]
    queue=[(start,0)]; leaves=depth=0
    while queue:
        x,k=queue.pop()
        if min(map(min,x))>0:
            leaves+=1;depth=max(depth,k);continue
        assert k<60
        for half in zip(*(split_bernstein(list(row)) for row in zip(*x))):
            transposed=list(zip(*half))
            for quarter in zip(*(split_bernstein(list(row)) for row in transposed)):
                queue.append((list(quarter),k+1))
    return U,leaves,depth

def verify(file):
    doc=json.loads(Path(file).read_text()); a=doc['weights'];d=doc['denominator']
    assert min(a)>=0 and sum(a)==d
    left=0;value=F(0)
    for x in a:
        value+=F(12*left*x*x*(d-left-x),d**4);left+=x
    upper,n,depth=geometric_upper()
    assert value==F(doc['lower']) and value>upper
    print('geometric family below',upper,'subdivision leaves',n,'max depth',depth,
          'finite construction',float(value),'nonempty layers',sum(x>0 for x in a))
    return value
if __name__=='__main__':
    import sys
    verify(sys.argv[1])
