"""Verify detector quadratic bounds by integer bordered minors on every support."""
from fractions import Fraction as F
from itertools import combinations
from math import lcm,comb,factorial
import json
from patterns import EDGES,HERE
from local_audit import witnesses,up,radial
def determinant(A):
    M=[r[:] for r in A];n=len(M);d=sign=1
    for k in range(n-1):
        if not M[k][k]:
            j=next((j for j in range(k+1,n) if M[j][k]),None)
            if j is None:return 0
            M[k],M[j]=M[j],M[k];sign=-sign
        p=M[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                w=M[i][j]*p-M[i][k]*M[k][j];assert w%d==0;M[i][j]=w//d
        d=p
    return sign*M[-1][-1]
def audit():
    q=json.loads((HERE/'star-detector.json').read_text());groups=witnesses()[:9];total=0
    for cap in q['endpoints']:
        t,b,f=map(F,(cap['mix'],cap['maximum'],cap['pair']));H=[]
        for j,ss in enumerate(groups,1):
            pick=F(1) if (0,j) in EDGES else t;ns={k:sum(len(s)==k for s in ss) for k in (3,4)}
            w=[(pick if len(s)==4 else 1-pick)/ns[len(s)] for s in ss]
            assert all(sum(v for s,v in zip(ss,w) if i in s and m in s)<=f for i,m in combinations(range(10),2))
            H.append([sum(v for s,v in zip(ss,w) if i in s) for i in range(1,10)])
        B=[[(2*b-H[i][j]-H[j][i])/2 for j in range(9)] for i in range(9)]
        scale=lcm(*(z.denominator for r in B for z in r))
        for k in range(1,10):
            for s in combinations(range(9),k):
                C=[[int(B[i][j]*scale) for j in s]+[-1] for i in s]+[[1]*k+[0]];det=determinant(C);total+=1
                if det==0:continue
                def coord(j):
                    A=[r[:] for r in C]
                    for i,r in enumerate(A):r[j]=int(i==k)
                    return determinant(A)*det
                if coord(k)<0:assert min(coord(j) for j in range(k))<=0
    return total
def check_ranges():
    data=json.loads((HERE/'star-detector.json').read_text());Q=F('0.000047331');mu=F(101,1000);cap=F(data['mass_bands']['.101']['max_total'])
    for low in range(0,647,5):
        shi=F(min(647,low+5),10**6);h=F(1,10)-up(9*shi/10)
        weights={}
        for k,z in ((3,F('.405')),(4,F('.273375'))):
            p=1-10*up(F(k*(10-k),10)*shi)-50*shi-sum(comb(k,j)*up(100*shi/k)**j for j in range(3,k+1))
            weights[k]=factorial(k+2)*max(h**k,p/10**k)/z
        e0=F(647-low,10**6);en=e0
        for c in data['endpoints']:
            t,b,pair=map(F,(c['mix'],c['maximum'],c['pair']));sig=12*weights[4]
            if t:sig=min(sig,4*weights[4]/t)
            if t<1:sig=min(sig,8*weights[3]/(1-t))
            def lower(e):return e*sig*(1-b*mu/h-pair*e/h**2)
            if lower(e0)<=Q:continue
            l,r=0,int(e0*10**9)
            while r-l>1:
                mid=(r+l)//2
                if lower(F(mid,10**9))>Q:r=mid
                else:l=mid
            assert lower(F(r,10**9))>Q;en=min(en,F(r,10**9))
        sn=min(shi,radial(shi,en,mu)[0]**2)
        if sn>=F(low,10**6):assert sn+en<=cap
    return cap
if __name__=='__main__':print('PASS',audit(),'integer principal-support tests; threshold',check_ranges())
