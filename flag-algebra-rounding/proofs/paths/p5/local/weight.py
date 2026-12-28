"""Integer Taylor bounds for the 20 Johnson weights, grouped by symmetries."""
import numpy as np
from itertools import combinations,permutations
from math import isqrt
from cube import A,T,R,D,V,paths_by_mask
if not __debug__:raise RuntimeError("Enable assertions")
def orbit():
    triples=sorted(tuple(sorted(t)) for t in T)
    assert all(set(t)==T[i] for i,t in enumerate(triples))
    I={a:i for i,a in enumerate(triples)}
    z=[]
    for v in permutations(range(6)):
        p=[I[tuple(sorted(v[i]for i in t))] for t in triples]
        z.extend((p,[19-i for i in p]))
    assert all(set(range(6))-T[i]==T[19-i] for i in V)
    maps=1<<np.asarray(z,dtype=np.int64)
    seen=np.zeros(D,bool)
    label=np.zeros(D,np.int64)-1
    reps=[]
    for k in range(D):
        if seen[k]:continue
        mask=[i for i in V if k>>i&1]
        ids=np.sum(maps[:,mask],axis=1)
        assert not seen[ids].any()
        seen[ids]=True
        label[ids]=k
        reps.append(k)
    assert seen.all()
    return np.array(reps,np.int64),label
def good_words(X):
    paths={frozenset(tuple(sorted(e))for e in zip(a,a[1:]))for a in permutations(range(5))}
    table={}
    for P in paths:
        t=sum(1<<i for i,j in P if j==4)
        table.setdefault(tuple(sorted((i,j) for i,j in P if j!=4)),set()).add(t)
    valid=[]
    patterns=[]
    for w in combinations(V,4):
        v=tuple((i,j)for i,j in combinations(range(4),2) if A[w[i]][w[j]])
        if v in table:
            valid.append(w)
            patterns.append(sum(1<<t for t in table[v]))
    m=np.array(valid)
    word=sum(((X[:,None]>>m[:,i])&1)<<i for i in range(4))
    return ((np.array(patterns)>>word)&1).astype(np.int64),m
def charge(X,label,weights):
    W=[]
    for x in X:
        a=weights[int(x)]
        row=[]
        for i in V:
            b=weights.get(int(label[int(x)^(1<<i)]),0)
            d=(a+b)**2
            row.append((10**5*a*a+d-1)//d)
        W.append(row)
    W=np.asarray(W,np.int64)
    terms=[];coeff=[]
    correction=[[] for _ in X]
    for i in V:
        # With the common factor w_i^2 removed, each candidate is a quadratic.
        mon=[]
        left=[];right=[]
        for k in V:
            if k==i or A[i][k]:continue
            a=(X>>k)&1
            mon.extend([(i,k),(k,k)])
            left.extend([a,0*a])
            right.extend([a,a])
            for j in V:
                if j in (k,i):continue
                b=2*a*(1-((X>>j)&1))
                if A[i][j] and not A[k][j]:
                    mon.append((j,k));left.append(b);right.append(0*a)
                if not A[i][j] and A[k][j]:
                    mon.append((j,k));left.append(0*a);right.append(b)
        p0=np.array(left,np.int64).T
        p1=np.array(right,np.int64).T
        choice=(p1-p0).sum(1)>=0
        terms.extend((i,i,j,k)for j,k in mon)
        coeff.extend((W[:,i,None]*np.where(choice[:,None],p1,p0)).T)
        d=p1-p0
        g,H=derivatives(d,mon)
        g=20*g-g.sum(1)[:,None]
        H=400*H-20*H.sum(1)[:,None,:]-20*H.sum(2)[:,:,None]+H.sum((1,2))[:,None,None]
        for u in range(len(X)):
            # Round up both Euclidean norms. All later arithmetic uses Python ints.
            a=norm(g[u])
            b=norm(H[u])
            d0=abs(int(d[u].sum()))
            correction[u].append((int(W[u,i]),d0,a,b))
    return np.asarray(coeff,dtype=np.int64).T,np.asarray(terms),correction
def derivatives(B,terms):
    # B contains <= 5000 columns of absolute value <= 200000.
    n=len(B)
    grad=np.zeros((n,20),np.int64)
    hess=np.zeros((n,20,20),np.int64)
    for j,t in enumerate(terms):
        for a,i in enumerate(t):
            grad[:,i]+=B[:,j]
            for b,k in enumerate(t):
                if a!=b:hess[:,i,k]+=B[:,j]
    return grad,hess
def norm(U):
    return isqrt(sum(int(i)**2 for i in U.ravel()))+1
def main():
    from pathlib import Path
    import json
    d=630-paths_by_mask()
    X,label=orbit()
    X=X[d[X]!=0]
    assert len(X)==1308
    words=np.r_[X,np.array(R)]
    M,P=good_words(words)
    assert np.all(M.sum(axis=1)==630-d[words])
    rows,r,Y,Q=json.loads(Path(__file__).with_name('coeff.json').read_text())
    assert rows==X.tolist() and len(r)==len(X)
    assert all(type(t) is int and t>0 for t in r)
    assert len(Y)==len(X)
    assert all(len(a)==20 and sum(a)==10000 and all(type(e) is int and e>=0 for e in a) for a in Y+Q)
    B,F,corr=charge(X,label,dict(zip(rows,r)))
    D0=200000
    gr,he=derivatives(M*D0,P)
    ag,ah=derivatives(B,F)
    # Within NumPy, at most 5000 terms per derivative, each multiplied by
    # at most 12*200000*10000. Centering is done after reducing the scale.
    basegr=gr[-20:]//D0
    basehe=he[-20:].reshape(20,400)//D0
    placed=0
    for i,x in enumerate(X):
        indices=[k for k in V if d[int(x)^(1<<k)]==0]
        assert len(indices)<=1
        tests=[(Y[i],-1)]
        if indices:
            tests.append((Q[placed],indices[0]))
            placed+=1
        cost=int(B[i].sum())
        const=int(d[x])*D0-cost
        for row,k in tests:
            T0=np.asarray(row,np.int64)*(D0//10000)
            z=T0@basegr-gr[i]-ag[i]
            if k>=0:z[k]-=28*D0
            g=norm(20*z-z.sum())
            H=(T0@basehe).reshape(20,20)-he[i]-ah[i]
            H=400*H-20*H.sum(0)[None,:]-20*H.sum(1)[:,None]+H.sum()
            hh=norm(H)
            # h(v)=27.96 - 27 v - 44 v^2 - 185 v^3 - 25 v^4 - adjustment(v).
            diff=[(const-D0*2796//100)*800, D0*800*27-40*g, D0*800*44-hh,
                  (65*D0-4*cost)*800, (17*D0-cost)*800]
            for radius,hundredths in [(20,0),(24,50),(27,100),(29,160)]:
                # Valid for any 0<=v<=radius/100 with this adjustment.
                slack=diff[0]*100**4+sum(min(0,diff[m])*radius**m*100**(4-m) for m in range(1,5))
                slack+=D0*800*hundredths*100**3
                for q,d0,aa,bb in corr[i]:
                    # Positive excess of the other quadratic, multiplied by (1+v)^2.
                    slack-=q*(100+radius)**2*max(0,-800*100**2*d0+40*aa*radius*100+bb*radius**2)
                assert slack>=0,(int(x),k,radius,slack/(800*D0*100**4))
    assert placed==len(Q)
    print("PASS. Weighted vertex bound for",len(X),"nonstandard orbits and",placed,"weighted changes at distance one.")
if __name__=='__main__':main()
