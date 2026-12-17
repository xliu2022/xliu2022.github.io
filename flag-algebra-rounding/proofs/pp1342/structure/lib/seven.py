"""All checks for the interior of the seven-block template are exact.
No link to SDP files. Run after simplex.cpp, which treats its exterior.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import sys,json
from pathlib import Path
from density import density,w0
Y=(1,3,5,7,6,4,2)
C=(217413,17060,51610,434072,147990,76446,55409)
w=[F(c,10**6) for c in C]
assert sum(w)==1
def tag(i):
    a,b,c,d=sorted(i)
    if d==0:return -1
    if a==0 and b==6:return 2
    return int(Y[a]<Y[d]<Y[b]<=Y[c])
N=range(7)
def matrix(p,mu):
    return [0-p,1-p,mu-p,0]
def hess(w,p,mu):
    m=matrix(p,mu)
    return [[12*sum(w[k]*w[l]*m[tag((i,j,k,l))]for k,l in product(N,repeat=2)) for j in N]for i in N]
def check_hessian():
    m0=F(46410161513775459,10**17)
    assert (m0+3)**2>12>(m0+3-F(1,10**17))**2
    H=hess(w,F(198836597027729,10**15),m0)
    M=[[(-H[i][j]+H[i][6]+H[6][j]-H[6][6])-F(1+(i==j),5) for j in range(6)]for i in range(6)]
    for k in range(6):
        assert M[k][k]>0
        for i in range(k+1,6):
            for j in range(k+1,6):
                M[i][j]-=M[i][k]*M[k][j]/M[k][k]
    assert 7*12*(2*7*F(1,10000)+F(1,10**5))<F(12,100)
    print('PASS uniform Hessian < -0.08 on zero-sum subspace')
def middle():
    lower=[t-F(3,1000) for t in w]
    upper=[t+F(3,1000) for t in w]
    margins=[]
    for i in range(1,6):
        x=sum(upper[j] for j in range(i) if Y[j]<Y[i])
        z=upper[i]
        b=sum(lower[j]*lower[k] for j in range(i)for k in range(i+1,7)if Y[j]<Y[k]<Y[i])
        t=min(z,(x+z)/2)
        margins.append(b-(x+z-t)*t/2)
    assert min(margins)>F(1,1000)
    assert upper[6]<lower[0] and 1**2*3<2**2
    print('PASS five internal repair margins',*map(str,margins))
def gen():
    import mpmath as m
    m.mp.dps=135
    x=list(map(m.mpf,w0))
    mu=2*m.sqrt(3)-3
    def f(*t):
        return density([*t,1-sum(t)],mu)
    def g(*t):
        return [m.diff(lambda a:f(*(t[:i]+(a,)+t[i+1:])),t[i])for i in range(6)]
    z=list(m.findroot(g,x[:6],tol=m.mpf('1e-125')))
    A=10**115
    nums=[int(a*A) for a in z]
    return nums+[A-sum(nums)]
def check(nums):
    A=sum(nums)
    x=[F(i,A)for i in nums]
    assert all(abs(a-b)<F(1,10**6) for a,b in zip(x,w))
    R=10**120
    mu=F(isqrt(12*R*R),R)-3
    assert (mu+3)**2<12<(mu+3+F(1,R))**2
    pp=density(x,mu)
    digits=85
    num=int(pp*10**digits)
    lo=F(num,10**digits);up=lo+F(1,10**digits)
    assert F(198836597027729,10**15)<lo<pp<up<F(198837,10**6)
    high=mu+F(1,R)
    H=hess(x,up,high)
    g=[sum(a*b for a,b in zip(row,x))/3 for row in H]
    val=sum(a*b for a,b in zip(g,x))/4
    assert val==(density(x,high)-up)*(1-x[0]**4)
    assert val+max(g)-min(g)<0
    print('PASS 7-block optimum in (0.'+str(num)+', 0.'+str(num+1)+')')
    print('Candidate weights')
    for i in nums:print('0.'+str(i).zfill(115)[:44])
if __name__=='__main__':
    out=Path(__file__).parent/'results'/'seven.json'
    if '--generate' in sys.argv:
        out.write_text(json.dumps(gen(),indent=1)+'\n')
    check_hessian();middle();check(json.loads(out.read_text()))
