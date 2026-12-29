"""Signed polynomials on the 28-part simplex. Coefficients bounded by the
Frobenius norm of the centered symmetric tensor of each Taylor term."""
from itertools import combinations as C
from math import factorial,prod,comb,isqrt
import numpy as np
from collections import Counter
from fractions import Fraction as Q
def ceilroot(q,d=10**8):
    if q==0:return Q(0)
    r=isqrt(q.numerator*d**2//q.denominator)
    return Q(r+1,d)
def mult(t):
    return factorial(len(t))//prod(factorial(i)for i in Counter(t).values())
def bounds(rows,coef,den=1):
    # sorted tuple labels (duplicates OK), arbitrary integer scalar coefficients
    d=len(rows[0]);n=28
    norms=[]
    a=Q(sum(map(int,coef)),int(den)*n**d)
    ans=[a]
    rows=np.asarray(rows,dtype='i8')
    coef=np.asarray(coef,dtype='i8')
    assert np.all(rows[:,1:]>=rows[:,:-1]) and np.max(abs(coef))*len(rows)*2**d<1<<62
    for k in range(d+1):
        ar=rows[:,np.array(list(C(range(d),k)),dtype='i4').reshape(comb(d,k),k)]@(np.int64(28)**np.arange(k))
        unique,inv=np.unique(ar.ravel(),return_inverse=True)
        B=np.zeros(len(unique),dtype='i8')
        np.add.at(B,inv.ravel(),np.repeat(coef,comb(d,k)))
        r=np.column_stack([(unique//28**i)%28 for i in range(k)]) if k else np.empty((1,0))
        w=sum(int(c)**2*(factorial(k)//mult(t))for c,t in zip(B,r))
        norms.append(Q(w,int(den)**2*comb(d,k)**2*factorial(k)))
        q=sum(comb(k,j)*Q(-1,n)**(k-j)*norms[j] for j in range(k+1))
        if k:ans.append(ceilroot(q*Q(comb(d,k),n**(d-k))**2))
    return ans
def lower(row,b):return row[0]-sum(v*b**(i+1)for i,v in enumerate(row[1:]))
def upper(row,b):return row[0]+sum(v*b**(i+1)for i,v in enumerate(row[1:]))
if __name__=='__main__':
 import os,sys
 sys.path.insert(0,os.environ['O']+'/local')
 from tri import *
 # Coefficients of correct - false pair-rooted copies, elevated to degrees 4,4 in own neighbourhood proportions.
 from pair import bern
 def delta(y):
    specs=[(q,h)for q in range(5) for h in range(q+1)]
    A={s:np.array([int(12*bern(*s,i))for i in range(5)])for s in specs}
    assert all(12*bern(q,h,i)==A[q,h][i]for q,h in specs for i in range(5))
    rows=[];coef=[];bymask={}
    for t in MC(range(28),4):
        p=(0,y)+t
        g=sum(M[p[i]][p[j]]<<k for k,(i,j)in enumerate(edges))
        m=sum((p[i]==p[j])<<k for k,(i,j)in enumerate(edges))
        if m not in bymask:
            D={}
            for h in valid:D.setdefault(h&~m,[]).append(h&m)
            bymask[m]=D
        n=mult(t)
        alts=bymask[m].get(g^1,[])
        if not alts and g not in valid:continue
        u=np.zeros((5,5),dtype='i8')
        if g in valid:
            assert not m and not alts
            u[:]=144*n
        if alts:
            bits=[[edges.index((i,j))for j in range(2,6)if p[i]==p[j]]for i in [0,1]]
            words={tuple(tuple((h>>b)&1 for b in row)for row in bits)for h in alts}
            for x,z in words:u-=n*np.outer(A[len(x),sum(x)],A[len(z),sum(z)])
        rows.append(t);coef.append(u.ravel())
    return rows,np.stack(coef)
 def triples(x):
    # N_0, N_0+N_{e,a}, N_0+N_{e,a}+N_{e,a,b}/3.
    rows=[];coef=[]
    for s in MC(range(28),3):
        p=x+s
        g=sum(M[p[i]][p[j]]<<a for a,(i,j)in enumerate(edges))
        m=sum((p[i]==p[j])<<a for a,(i,j)in enumerate(edges))
        z,a,b,c=[mult(s)*int(not(d&m)and possible(m,g^d))for d in [0,5,6,7]]
        if z+a+b+c:
            rows.append(s)
            coef.append([3*z,3*(z+a),3*(z+b),3*(z+c),3*(z+a)+c,3*(z+b)+c])
    return rows,np.stack(coef)
 def show(mat,what,neg=False):
    for b in ['.001','.002','.005','.010','.015','.02','.03','.04','.05','.08']:
        print(what,b,round(float((min if neg else max)((lower if neg else upper)(r,Q(b))for r in mat)),8),flush=True)
    print(what,'envelope',min(float(r[0])for r in mat),np.max(np.array(mat,float),axis=0))
 import json
 out={}
 ns=[]
 for y in [1,13]:
    t,G=delta(y)
    for col in np.unique(G.T,axis=0):ns.append(bounds(t,col,144))
 show(ns,'pair',True);out['pair']=ns
 ns=[[],[],[]]
 for x in reps().values():
    if x[1]==x[2]:continue
    t,G=triples(x)
    for k,col in enumerate(G.T):ns[0 if k==0 else 1 if k<4 else 2].append(bounds(t,col,3))
 for i,mat in enumerate(ns):
    show(mat,'tri'+str(i));out['tri'+str(i)]=mat
 if len(sys.argv)>1:
    with open(sys.argv[1],'x')as f:json.dump(out,f,default=str)
