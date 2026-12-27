"""Integer verification of f6 < (178/25) f7 for regular, optimal J4-free kernels at 1/2.

Usage: python -I verify_frames.py
NumPy and Numba accelerate the exhaustive integer sums. No SDP solver, saved
intermediate arrays, or floating-point tests are used by the verifier.
"""
from pathlib import Path
from itertools import combinations as choose, permutations
from functools import lru_cache
from math import comb
from fractions import Fraction
from collections import defaultdict
import json
import sys

import numpy as np
from numba import njit


def check(ok):
    if not ok:
        raise ValueError("Verification failed")


def ordered(seq,k):
    return sorted(choose(seq,k),key=lambda v:v[::-1])


def arr(seq):
    return np.array(seq, dtype=np.int64)


def validate(obj):
    if type(obj) is dict:
        for v in obj.values():
            validate(v)
    elif type(obj) is list:
        for v in obj:
            validate(v)
    else:
        check(type(obj) in (int,str))


def gram(rows,m):
    # Exact integer Gram matrix, allowing zero rows and rank deficiency.
    out=[[0]*m for _ in range(m)]
    for row in rows:
        check(len(row)==m and all(type(t)==int for t in row))
        for i,x in enumerate(row):
            if x:
                for j,y in enumerate(row):
                    out[i][j]+=x*y
    return out


def ceiling(a,b):
    return -((-a)//b)


def positions(n):
    return ordered(range(n),3)


trip=positions(7)


@lru_cache(None)
def idx(*a):
    return trip.index(tuple(sorted(a)))


def val(m,i):
    return (m>>i)&1


# Tables are rounded UP in units of 10^(-12). All rounding uses integers.
ROUND=10**12
CAP=10**15


def cuts(C):
    S=defaultdict(lambda:[0]*4096)
    for r,key,w,x in C:
        check(0<=r<16 and x>=0)
        if key=='all':
            kind,i='all',0
            ids=list(range(64))
        else:
            kind,i=key
            check(kind in ('n','d') and 1<=i<=3)
            ids=[j for j in range(64) if val(j,idx(0,i,4)-4)]
        check(len(ids)==len(w) and all(a>=0 for a in w))
        W=S[r,kind,i]
        for j,u in zip(ids,w):
            for k,v in zip(ids,w):
                W[j+64*k]+=x*u*v
    # Denominator 6*100^2, since weights on the selector are w/100.
    T=[[0]*65536 for _ in range(16)]
    for (r,kind,i),W in S.items():
        for h in range(16):
            X=h&1
            if kind=='all':
                f=4-6*X
            elif kind=='n':
                f=3-6*X
            else:
                f=6*(1-X)*(1-val(h,i))-3*X
            for j,u in enumerate(W):
                if u:
                    T[h][r+16*j]+=f*u
    return T


def labelled6(c):
    a,b,D=c['num'],c['den'],c['scale']**2
    R=cuts(c['cuts'])
    check(c['pivot']==0 and c['edge']==c['gram_h']==[[],[]])
    S=gram(c['pair'],12)
    F=[gram(t,64) for t in c['four']]
    check(len(F)==5)
    L=c['cells']
    check(len(L)==8 and min(L)>=0)
    check(len(c['reg4'])==8)
    reg=dict(zip((0,1,3,7,8,9,11,15),c['reg4']))
    Q=np.empty(1<<20,dtype=np.int64)
    for t in range(65536):
        # t holds the root and both 4-root codes up through bit 15.
        r=t&15
        u=(t>>4)&63
        v=t>>10
        e=r&1
        h1,h2,h3=r>>1,u&7,v&7
        fixed=0
        if r in (0,1,3,7,15):
            fixed+=F[(r+1).bit_length()-1][u][v]
        mass=0
        if h1==h2==h3 and h1 in (0,1,3,7):
            mass+=L[4*e+(0,1,3,7).index(h1)]
        f0=e+val(r,1)+3*val(r,2)+6*val(r,3)
        for h in range(16):
            f1=(u&1)+(v&1)+3*val(h,0)+6*val(h,1)
            # Signed regularity terms vanish in expectation.
            coef=(b*e-a)*D+reg.get(r,0)*(b*val(h,0)-a)
            coef+=b*(fixed+S[f0][f1])+mass*(a-b*val(h,3))
            coef=60000*coef+b*R[h][t]
            w=ceiling(ROUND*coef,60000*b*D)
            check(-CAP<w<CAP)
            Q[t+(h<<16)]=w
    return Q


def permute_table(bits):
    x=[0]
    for i in bits:
        x=x+[v+(1<<i) for v in x]
    return x


@njit
def six_orbits(Q,low,high,forbidden):
    ids=np.full(1<<20,-1,np.int64)
    representatives=[]
    scores=[]
    for mask in range(1<<20):
        if ids[mask]>=0:
            continue
        ok=True
        for f in forbidden:
            if mask&f==f:
                ok=False
                break
        if not ok:
            continue
        z=0
        for j in range(720):
            other=low[j,mask&1023]+high[j,mask>>10]
            ids[other]=len(scores)
            z+=Q[other]
        scores.append(-((-z)//720))
        representatives.append(mask)
    return ids,representatives,scores


def six(c):
    low=[];high=[]
    for pm in permutations(range(6)):
        b=[idx(pm[i],pm[j],pm[k]) for i,j,k in trip[:20]]
        low.append(permute_table(b[:10]))
        high.append(permute_table(b[10:]))
    forbidden=[]
    for x in range(6):
        for L in choose([i for i in range(6) if i!=x],4):
            forbidden.append(sum(1<<idx(x,y,z) for y,z in choose(L,2)))
    a,b,s=six_orbits(labelled6(c),arr(low),arr(high),arr(forbidden))
    check(len(b)==1513)
    return a,arr(b),arr(s)


def joint(c):
    # A 3-root flag is (A,B,D). A,B are the two probe codes indexed by
    # the omitted root, and D records the three root/probe/probe edges.
    bits=[a+8*b+64*d for d in range(8) for b in range(8) for a in range(b+1)]
    check(len(c['seven'])==2 and len(bits)==288)
    Q=np.empty((2,512,512),dtype=np.int64)
    ids={t:i for i,t in enumerate(bits)}
    def act(t,p):
        u,v,r=t&7,(t>>3)&7,t>>6
        def move(x):
            return sum(val(x,p[i])<<i for i in range(3))
        u,v=move(u),move(v)
        return ids[min(u,v)+8*max(u,v)+64*move(r)]
    rel=[[act(t,p) for t in range(512)] for p in permutations(range(3))]
    for e in range(2):
        A=gram(c['seven'][e],288)
        for i in range(512):
            for j in range(512):
                tot=sum(A[p[i]][p[j]] for p in rel)
                q=ceiling(ROUND*tot,6*c['scale']**2)
                check(-CAP<q<CAP)
                Q[e,i,j]=q
    return Q


def reg5(c):
    # Verify invariance so increasing order of the root set can be used.
    raw=c['reg5']
    check(len(raw)==1024 and all(len(r)==5 for r in raw))
    for pm in permutations(range(5)):
        images=permute_table([idx(pm[i],pm[j],pm[k]) for i,j,k in trip[:10]])
        for i,t in enumerate(images):
            for j,k in enumerate(pm):
                check(raw[i][j]==raw[t][k])
    T=np.empty((1024,5,2),np.int64)
    for i,row in enumerate(raw):
        for j,r in enumerate(row):
            for e in range(2):
                q=ceiling(ROUND*r*(e*c['den']-c['num']),c['den']*c['scale']**2)
                check(-CAP<q<CAP)
                T[i,j,e]=q
    return T



def five_gram(c,ids):
    # The same canonical code is used at isomorphic ordered root graphs.
    # For each 5-root mask, relabel from its least orbit representative.
    # Equalities on repeated assignments enforce invariance of the codes.
    tables=[]
    lab=np.full((1024,1024),-1,np.int64)
    core=np.full((1024,2),-1,np.int64)
    pmdata=[]
    edge5=ordered(range(5),2)
    for pm in permutations(range(5)):
        a=permute_table([idx(pm[i],pm[j],pm[k]) for i,j,k in trip[:10]])
        b=permute_table([edge5.index(tuple(sorted((pm[i],pm[j])))) for i,j in edge5])
        pmdata.append((a,b))
    ln=0
    for m,keys,rows in c['five']:
        check(0<=m<1024 and core[m,0]<0)
        check(min(a[m] for a,b in pmdata)==m)
        n=len(keys)
        check(0<n<=1024 and keys==sorted(set(keys)))
        book={v:i for i,v in enumerate(keys)}
        can=[min(b[v] for a,b in pmdata if a[m]==m) for v in range(1024)]
        x=arr([book.get(t,-1) for t in can])
        for a,b in pmdata:
            r=a[m]
            if core[r,0]<0:
                core[r]=[ln,n]
                lab[r,b]=x
            else:
                check((lab[r,b]==x).all() and list(core[r])==[ln,n])
        # Exact matrix multiplication on signed integers. No product or
        # partial sum exceeds the maximum squared column norm by Cauchy.
        check(all(len(row)==n and all(type(t)==int for t in row) for row in rows))
        check(all(sum(x*x for x in col)<2**62 for col in zip(*rows)))
        V=arr(rows).reshape(len(rows),n)
        P=V.T@V
        coeff=[ceiling(ROUND*int(t),c['scale']**2) for t in P.ravel()]
        check(max(map(abs,coeff))<CAP)
        tables.append(arr(coeff))
        ln+=n*n
    for m in range(1024):
        good=ids[m::1024]>=0
        if good.any():
            check(core[m,0]>=0 and (lab[m,good]>=0).all())
    return np.concatenate(tables),core,lab

def five_joint(c,ids):
    # Additional two-probe term. Canonicalize the five roots just once
    # and average over the stabilizer, simultaneously for both probes.
    tables=[]
    lab=np.full((1024,1024),-1,np.int64)
    core=np.full((1024,2),-1,np.int64)
    pmdata=[]
    edge5=ordered(range(5),2)
    for pm in permutations(range(5)):
        a=permute_table([idx(pm[i],pm[j],pm[k]) for i,j,k in trip[:10]])
        b=permute_table([edge5.index(tuple(sorted((pm[i],pm[j])))) for i,j in edge5])
        pmdata.append((a,b))
    ln=0
    if not c['joint']:
        return np.zeros(1,dtype=np.int64),np.zeros_like(core),np.zeros_like(lab)
    for m,keys,rows in c['joint']:
        check(0<=m<1024 and core[m,0]<0 and min(a[m] for a,b in pmdata)==m)
        n=len(keys)
        check(0<n<=1024 and keys==sorted(set(keys)) and min(keys)>=0 and max(keys)<1024)
        book={v:i for i,v in enumerate(keys)}
        x=arr([book.get(v,-1) for v in range(1024)])
        grp=[]
        for a,b in pmdata:
            r=a[m]
            if core[r,0]<0:
                core[r]=[ln,n]
                lab[r,b]=x
            if r==m:
                perm=x[arr(b)[keys]]
                check(sorted(perm.tolist())==list(range(n)))
                grp.append(perm)
        check(len(grp)>0 and all(len(row)==n for row in rows))
        # All partial sums of an inner product fit, including the sum over grp.
        check(all(len(grp)*sum(x*x for x in col)<2**62 for col in zip(*rows)))
        V=arr(rows).reshape(len(rows),n)
        A=V.T@V
        P=np.zeros_like(A)
        for perm in grp:
            P+=A[np.ix_(perm,perm)]
        den=len(grp)*(c['scale']**2//ROUND)
        check(den*ROUND==len(grp)*c['scale']**2)
        rounded=-((-P)//den)
        check(np.max(np.abs(rounded))<CAP)
        tables.append(rounded.ravel());ln+=n*n
    for m in range(1024):
        good=ids[m::1024]>=0
        if good.any():
            check(core[m,0]>=0 and (lab[m,good]>=0).all())
    return np.concatenate(tables),core,lab


def four_cells(c):
    # Table for four roots and three probes. All 24 permutations
    # are averaged. First round each signed coefficient upward.
    perms4=list(permutations(range(4)))
    pairs=ordered(range(4),2)
    pmdata=[]
    for pm in perms4:
        a=permute_table([idx(pm[i],pm[j],pm[k]) for i,j,k in trip[:4]])
        b=permute_table([pairs.index(tuple(sorted((pm[i],pm[j])))) for i,j in pairs])
        pmdata.append((a,b))
    rtab=np.full(16,-1,dtype=np.int64)
    lu=np.full((16,64),-1,dtype=np.int64)
    for k in range(5):
        r=(1<<k)-1
        for a,b in pmdata:
            if rtab[a[r]]<0:
                rtab[a[r]]=k
                lu[a[r],b]=np.arange(64)
    check((rtab>=0).all() and (lu>=0).all())
    P=np.zeros((5,2,64,64,64),dtype=np.int64)
    p,q=c['num'],c['den']
    check(sum((v+w+2)*24 for k,t,v,w in c['filter'])<CAP)
    for k,t,v,w in c['filter']:
        check(k in range(5) and len(t)>0 and min(t)>=0 and max(t)<64 and v>=0 and w>=0)
        r=(1<<k)-1
        for a,b in pmdata:
            if a[r]!=r:continue
            # Average over stabilizer only. Each list repeated 24/|Aut|.
            fac=24//sum(1 for a1,b1 in pmdata if a1[r]==r)
            good=arr([b[z] for z in t])
            check(len(set(t))==len(t))
            for e in [0,1]:
                P[k,e][np.ix_(good,good,good)]+=fac*ceiling((p-q*e)*(v-w),q)
            if w:
                bad=arr([b[z] for z in range(64) if z not in t])
                for x in [(good,good,bad),(good,bad,good),(bad,good,good)]:
                    P[k,1][np.ix_(*x)]+=fac*w
    pos=[]
    for u in choose(range(7),4):
        v=sorted(set(range(7))-set(u))
        pos.append([idx(*t) for t in ordered(u,3)]+[idx(u[b],u[d],i) for i in v for b,d in pairs]+[idx(*v)])
    return -((-P)//24),rtab,lu,arr(pos)

def selectors():
    # For each three-set of roots, the remaining four probes can be
    # split into two pairs in precisely three ways.
    root=[];probe=[];between=[]
    for r in trip:
        rest=[a for a in range(7) if a not in r]
        root.append(idx(*r))
        probe.append([[idx(x,*[u for u in r if u!=i]) for i in r] for x in rest])
        between.append([[idx(i,x,y) for i in r] for x,y in ordered(rest,2)])
    five=[];pair=[];left=[];right=[]
    for x,y in choose(range(7),2):
        L=[i for i in range(7) if i not in (x,y)]
        five.append([idx(L[i],L[j],L[k]) for i,j,k in trip[:10]])
        pair.append([idx(i,x,y) for i in L])
        left.append([idx(x,i,j) for i,j in ordered(L,2)])
        right.append([idx(y,i,j) for i,j in ordered(L,2)])
    return [arr(x) for x in (root,probe,between,five,pair,left,right)]


def extension_tables(reps):
    # Extend a six-vertex hypergraph by the link of a seventh vertex.
    links=ordered(range(6),2)
    def edge(i,j):
        return 1<<links.index(tuple(sorted((i,j))))
    forbidden=[sum(edge(i,j) for i,j in choose(L,2)) for L in choose(range(6),4)]
    candidates=arr([t for t in range(1<<15) if not any(t&m==m for m in forbidden)])
    forbid=[]
    base=np.zeros((len(reps),6),dtype=np.int64)
    ext=np.zeros((1<<15,6),dtype=np.int64)
    for r in range(6):
        L=[i for i in range(6) if i!=r]
        for t,U in enumerate(ordered(L,3)):
            base[:,r]|=((reps>>idx(*U))&1)<<t
            forbid.append([sum(1<<idx(r,i,j) for i,j in choose(U,2)),
                           sum(edge(r,i) for i in U)])
        for t,(i,j) in enumerate(ordered(L,2)):
            ext[:,r]|=((np.arange(1<<15,dtype=np.int64)&edge(i,j))!=0).astype(np.int64)<<(10+t)
    return candidates,arr(forbid),base,ext


@njit(inline="always")
def code(m,x):
    return ((m>>x[0])&1)+2*((m>>x[1])&1)+4*((m>>x[2])&1)


@njit
def all_scores(ids,reps,s,Q,R,is16,offset6,offset7,candidates,forbid,base,ext,root,probe,between,five,pair,left,right,G,core,lab,J,coreJ,labJ,cell,rtab,lu,pos4):
    # All atomic entries have modulus < 10^15. Each total has weight
    # at most 630, and each labelled six-orbit sum weight at most 720.
    worst=-10**18
    witness=0
    number=0
    palette=np.empty(60,np.int64)
    for i in range(len(reps)):
        u=reps[i]
        length=0
        for h in range(60):
            if (u&forbid[h,0])==forbid[h,0]:
                palette[length]=forbid[h,1]
                length+=1
        for v in candidates:
            keep=True
            for j in range(length):
                if v&palette[j]==palette[j]:
                    keep=False
                    break
            if not keep:
                continue
            count16=is16[i]
            value=s[i]
            for r in range(6):
                j=ids[base[i,r]|ext[v,r]]
                if j<0:
                    raise ValueError("invalid six-shadow")
                if j<i:
                    keep=False
                    break
                value+=s[j]
                count16+=is16[j]
            if not keep:
                continue
            number+=1
            m=u+(v<<20)
            value*=15
            for h in range(35):
                e=(m>>root[h])&1
                a=code(m,probe[h,0])
                b=code(m,probe[h,1])
                c=code(m,probe[h,2])
                d=code(m,probe[h,3])
                value+=Q[e,a+8*b+64*code(m,between[h,0]),c+8*d+64*code(m,between[h,5])]
                value+=Q[e,a+8*c+64*code(m,between[h,1]),b+8*d+64*code(m,between[h,4])]
                value+=Q[e,b+8*c+64*code(m,between[h,2]),a+8*d+64*code(m,between[h,3])]
            for h in range(21):
                a=0
                for b in range(10):
                    a+=((m>>five[h,b])&1)<<b
                for b in range(5):
                    value+=R[a,b,(m>>pair[h,b])&1]
                x=0
                y=0
                for b in range(10):
                    x+=((m>>left[h,b])&1)<<b
                    y+=((m>>right[h,b])&1)<<b
                value+=5*G[core[a,0]+lab[a,x]*core[a,1]+lab[a,y]]
                value+=5*J[coreJ[a,0]+labJ[a,x]*coreJ[a,1]+labJ[a,y]]
            for h in range(35):
                a=0
                for j in range(23):
                    a+=((m>>pos4[h,j])&1)<<j
                b=a&15
                value+=3*cell[rtab[b],a>>22,lu[b,(a>>4)&63],lu[b,(a>>10)&63],lu[b,(a>>16)&63]]
            # Each edge of a seven-vertex system survives four deletions.
            # Every deletion has at most 16 edges, so 28 edges iff all seven have 16.
            value+=15*offset6*count16
            if count16==7:
                value-=105*offset7
            if value>worst:
                worst=value
                witness=m
    return number,worst,witness


def verify(path):
    c=json.loads(Path(path).read_text(encoding="utf-8"))
    validate(c)
    c.setdefault('filter', [])
    c.setdefault('joint', [])
    check(0<c['num']<c['den'] and c['scale']==10**8)
    p=Fraction(c['num'],c['den'])
    print('Target',p,flush=True)
    ids,reps,s=six(c)
    print("Admissible six-orbits",len(reps),flush=True)
    Q=joint(c)
    tab=five_gram(c,ids)+five_joint(c,ids)+four_cells(c)
    R=reg5(c)
    print("Gram factors, link terms, regularity, simultaneous labels and subset tables checked",flush=True)
    offset6,offset7=c.get('bonus',[0,0])
    check(0<=offset6<=ROUND and 0<=offset7<=ROUND)
    if offset6 or offset7:
        check(p==Fraction(1,2) and 0<offset6<offset7)
        print('Terms added for six and seven points',Fraction(offset6,ROUND),-Fraction(offset7,ROUND))
    check(max(int(x).bit_count() for x in reps)==16)
    is16=arr([int(x).bit_count()==16 for x in reps])
    N,w,t=all_scores(ids,reps,s,Q,R,is16,offset6,offset7,*extension_tables(reps),*selectors(),*tab)
    print('Seven-point tests, including ties',N)
    print('Maximum integer score',w,'at mask',t)
    print('Common denominator',105*ROUND)
    check(N==4761764 and w<0)
    if offset7:
        print('PASS. At regular density 1/2, f6 < f7 times',Fraction(offset7,offset6))
    else:
        print('PASS. Upper bound for pi(J4):',p)


if __name__=="__main__":
    verify(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name("frames.json"))



