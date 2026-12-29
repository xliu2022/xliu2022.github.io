from pathlib import Path
from math import isqrt
import sys
from fractions import Fraction as Q
J=Path(__file__).resolve().parents[2]/'global'/'joint'
sys.path.insert(0,str(J))
from verify_row import features,price
if not __debug__:raise RuntimeError('activate assertions')
# Bound checker in common integer units of S*K^5*H^2
def norm(z):
 a=20*sum(x*x for x in z)-sum(z)**2
 return 1+isqrt(a//20)
def fees(data,eta=40,ref=20):
    H=10**9
    den=500;S=6*20*den
    K=1000;L=K**5
    h=eta*K**4
    r4=(K+eta)**4*K-L-4*h
    r5=(K+eta)**5-L-5*h
    ret=[]
    for j,fac in enumerate((135,137)):
        D=price(str(ref)+'-1')
        low=100000*S*H*H*L
        univ=(1<<20)-1
        def weight(b,v):
            if not D[b] or b==univ:return 0
            if not D[v] or v==univ:return H
            return (H*D[v]+D[b]+D[v]-1)//(D[b]+D[v])
        def parts(A,B):
            p=(5*den)*sum(A);q=4*fac*sum(B)
            return p+q,(5*den)*max(A)*r4+4*fac*max(B)*r5,[den*x+fac*y for x,y in zip(A,B)]
        for b,q,others,F,G,A,B,T in data:
            assert (D[b]==0)==(q==0)
            for i,v in enumerate(others):
                if weight(b,v)+weight(v,b)<H:
                    assert not q and not T[v] and not sum(map(sum,A[i])) and not sum(map(sum,B[i]))
            if not q:continue
            if b==univ:
                assert sum(F)==0 and sum(G)==2520*5*6
                continue
            p,q,z=parts(F,G)
            c=((630*S-p+216*120*fac)*L-q-630*6*den*r4-216*6*fac*r5)*H**2
            g=[a*H*H for a in z]
            for i,v in enumerate(others):
                w=weight(b,v)**2
                p0,r0,z0=parts(A[i][0],B[i][0])
                p1,r1,z1=parts(A[i][1],B[i][1])
                alt=max(0,-abs(p0-p1)*L+20*h*norm([a-b1 for a,b1 in zip(z0,z1)])+r0+r1)
                if p1>p0:p0,r0,z0=p1,r1,z1
                c-=(p0*L+r0+alt)*w
                g=[a+w*v0 for a,v0 in zip(g,z0)]
            low=min(low,c-20*h*norm(g))
        gap=Q(low,S*H*H*L)
        ret.append(gap)
    return ret

def charges():
    data=list(features())
    out={}
    for eta in range(5,126,5):
        q=fees(data,eta)
        out[eta]=min(q)*100//1
        print(eta,out[eta],flush=True)
    return out
if __name__=='__main__':charges()
