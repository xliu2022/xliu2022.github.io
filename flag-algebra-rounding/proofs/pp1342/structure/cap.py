"""Upper tail of the plot. Prove the scalar inequalities using products of exact
one-variable Bernstein coefficients and simultaneous subdivision."""
from math import comb
from fractions import Fraction as Q
from itertools import product
def powerpoly(f,n):
    # A Q polynomial with variables h,s,g (the unused axes have degree zero)
    z=[tuple(range(i+1))for i in n]
    m=1
    for ni in n:
        m*=ni+1
    def values(j,prefix):
        if j==len(n):return f(*prefix)
        vals=[values(j+1,prefix+[Q(a,n[j]) if n[j] else Q(0)]) for a in z[j]]
        return vals
    # converting tensor-grid interpolation to Bernstein form
    def flatten(a):
        if isinstance(a,list):return sum((flatten(b) for b in a),[])
        return [a]
    t=flatten(values(0,[]))
    assert len(t)==m
    ind=list(product(*z))
    lines=[]
    for j,d in enumerate(n):
        if not d:continue
        A=[[Q(comb(d,k)*i**k*(d-i)**(d-k),d**d)for k in range(d+1)]for i in z[j]]
        for i in range(len(A)):A[i]+=[Q(j==i)for j in z[j]]
        for i in z[j]:
            p=A[i][i];A[i]=[v/p for v in A[i]]
            for k in z[j]:
                if k!=i:A[k]=[v-A[k][i]*u for v,u in zip(A[k],A[i])]
        row=[[ind.index(pt[:j]+(k,)+pt[j+1:]) for k in z[j]]for pt in ind if not pt[j]]
        lines.append(row)
        for L in row:
            vv=[t[i]for i in L]
            for k,i in enumerate(L):t[i]=sum(c*v for v,c in zip(vv,A[k][d+1:]))
    return t,lines

def prove(funcs,n):
    mats=[]
    for f in funcs:
        mat,lines=powerpoly(f,n)
        mats.append(mat)
    def go(mats,d=0):
        if any(max(m)<0 for m in mats):return 1
        assert d<55
        def split(M):
            L=M[:];R=M[:]
            for ix in lines[d%len(lines)]:
                v=[M[i]for i in ix]
                for k in range(len(ix)):
                    L[ix[k]]=v[0];R[ix[-1-k]]=v[-1]
                    v=[(a+b)/2 for a,b in zip(v,v[1:])]
            return L,R
        left,right=zip(*(split(m)for m in mats))
        return go(left,d+1)+go(right,d+1)
    return go(mats)
K=Q(19883,600000)
# For 0<=h<=.055 use the s>=4h bound after clearing s; also handle the rest.
def small(h,s,g):
    h*=Q(55,1000)
    s=4*h*s
    A=1-h-s
    return s*A*A/4+A*h*h/2-K
def big(h,s,g):
    h*=Q(55,1000)
    s=4*h+(1-5*h)*s
    A=1-h-s
    return 2*A*A*h*(s-2*h)+s*A*h*h/2-s*K
# At the origin (s=h=0) use s/4+h^2/2 if s is tiny.
def low(h,s,g):
    h*=Q(55,1000)
    s=4*h+(1-5*h)*s
    return s/4+h*h/2-K
def middle(h,s,g):
    h=Q(55,1000)+Q(205,1000)*h
    s=(1-h)*s
    A=1-h-s
    return s*A*A/4+A*h*h/2-K
def high(l,pen):
    def f(h,s,g):
        h=Q(26,100)+Q(47,1000)*h
        A=1-s-h
        B=1-s-g
        a=(s+g)*B*B/4
        b=(A-g)*h*h/2+s*A*A/4
        return l*b+(1-l)*a-pen*l*(1-l)*s*(h-g)**2/4-K
    return f
def outside(h,s,g):return 1-s-Q(26,100)-Q(47,1000)*h-g
def notlarge(h,s,g):return g-Q(26,100)-Q(47,1000)*h
def notsmall(h,s,g):return -notlarge(h,s,g)
if __name__=='__main__':
    print('small h',prove([small],(3,3,0)),prove([big,low],(4,4,0)),flush=True)
    print('middle h',prove([middle],(3,3,0)),flush=True)
    print('g >= h',prove([outside,notlarge,high(0,0),high(1,0)],(3,3,3)),flush=True)
    ls=[Q(i,20)for i in (0,8,10,12,13,14,15,16,17,18,19,20)]
    print('g <= h',prove([outside,notsmall]+[high(l,1)for l in ls],(3,3,3)),flush=True)
    print('PASS top .307 consists of records')
