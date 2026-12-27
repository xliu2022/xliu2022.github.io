"""An independent integer check of the order-seven normalized graph inequality.
It uses principal minors and classifies completions of the nonedge graph.
Run with Python 3.9+ beside q7_certificate.json. No external packages.
"""
from itertools import permutations,combinations,product
from functools import lru_cache
from collections import Counter
from pathlib import Path
from math import factorial, gcd
import json

def require(cond):
    if not cond:
        raise ValueError("Invalid proof data")

def determinant(A):
    # Fraction-free elimination with row exchanges.
    m=len(A)
    sign,div=1,1
    for j in range(m-1):
        if not A[j][j]:
            p=next((i for i in range(j+1,m) if A[i][j]),None)
            if p is None:
                return 0
            A[p],A[j]=A[j],A[p]
            sign=-sign
        v=A[j][j]
        for i in range(j+1,m):
            for k in range(j+1,m):
                num=v*A[i][k]-A[i][j]*A[j][k]
                val,rem=divmod(num,div)
                require(rem==0)
                A[i][k]=val
        div=v
    return sign*A[-1][-1]

def all_minors(A):
    cnt=0
    for k in range(1,len(A)+1):
        for S in combinations(range(len(A)),k):
            require(determinant([[A[i][j] for j in S] for i in S])>=0)
            cnt+=1
    return cnt

def read_bits(index,num):
    edges=[(i,j) for j in index for i in index if i<j]
    require(0<=num<2**len(edges))
    return {e:int(v) for e,v in zip(edges,bin(num+2**len(edges))[:1:-1])}

@lru_cache(None)
def classify(n,pattern):
    # Here edges of the pattern are NONEDGES of the graph of the lemma.
    D=[[0]*n for _ in range(n)]
    for i,j in pattern:
        D[i][j]=D[j][i]=1
    active=[i for i,row in enumerate(D) if sum(row)]
    alpha=0
    for a in range(1,n+1):
        if any(not any(D[i][j] for i,j in combinations(S,2))
               for S in combinations(range(n),a)):
            alpha=a
    # Canonical word in row order, independent of the certificate encoding.
    word=max(tuple(D[i][j] for i in p for j in p) for p in permutations(active))
    # A graph consisting of disjoint cliques has adjacent vertices with
    # identical closed neighbourhoods, and conversely.
    closed=[{i}|{j for j in range(n) if D[i][j]} for i in range(n)]
    clustered=all(closed[i]==closed[j] for i,j in pattern)
    return word,alpha,clustered

def run():
    cert=json.loads(Path(__file__).with_name('q7_certificate.json').read_text('utf8'))
    scale=cert['scale']
    numerator=cert['numerator']
    require(scale>0 and type(scale)==int and type(numerator)==int)
    den=scale*1000000*64*49
    coef=Counter()
    good={}
    def collect(r,n,edges,value):
        word,alpha,clustered=classify(n,tuple(sorted(edges)))
        if r+alpha>8:
            return
        key=(n+r,word)
        coef[key]+=value
        val=factorial(8)//factorial(8-r-alpha) if clustered else 0
        require(val==good.setdefault(key,val))

    # Record the target polynomial, separating probability of two
    # simultaneous nonedges into the two labelled possibilities.
    v=den//49*9
    c=numerator*(den//scale)
    collect(0,0,(),v//64-c//8)
    collect(0,2,[(0,1)],c-v//4)
    collect(0,3,[(0,1),(0,2)],v-den//7*6)
    collect(0,3,[(0,1),(0,2),(1,2)],v)
    minors=0
    for r,a,root,op,flags,data in cert['blocks']:
        require(0<=r<=8 and 0<=a<=5)
        k=len(flags)
        A=[[0]*k for _ in range(k)]
        entries=iter(data)
        for j in range(k):
            for i in range(j+1):
                x=next(entries)
                require(type(x)==int)
                A[i][j]=A[j][i]=x
        require(next(entries,None) is None)
        if op=='zero':
            require(r==0)
        else:
            minors+=all_minors(A)
        roots=read_bits(range(a),root)
        for i,j in product(range(k),repeat=2):
            if not A[i][j]:
                continue
            q=A[i][j]*(den//scale)
            n=a
            marks=roots.copy()
            for h in (i,j):
                b,z=flags[h]
                require(0<=b<=5-n and 0<=z<2**(b*a+b*(b-1)//2))
                seq=list(range(a))+list(range(n,n+b))
                # Put the fixed roots back before the new bits.
                marks.update(read_bits(seq,(z<<(a*(a-1)//2))+root))
                n+=b
            if op=='one':
                rules=[(n,-q,{})]
            elif op in ('room','zero'):
                rules=[(n,-q,{}),(n+1,q,{})]
            elif op=='gap':
                require(r==0)
                rules=[(n,-(q//1000000)*155173,{}),(n+2,q,{(n,n+1):1})]
            else:
                require(type(op)==int and 0<=op<a)
                rules=[(n,-(q//25)*7,{}),(n+1,q,{(op,n):1})]
            for cnt,value,extension in rules:
                require(cnt<=5)
                fixed={**marks,**extension}
                ones=[key for key,bit in fixed.items() if bit]
                free=[p for p in combinations(range(cnt),2) if p not in fixed]
                for width in range(len(free)+1):
                    for selection in combinations(free,width):
                        collect(r,cnt,ones+list(selection),value)

    require(sum(coef[t]*good[t]*8**(13-t[0]) for t in coef)==0)
    err=sum(abs(z)*11*s*(s-1)//2 for (s,_),z in coef.items())
    g=gcd(err,den)
    print('Principal minors checked:',minors)
    print('Balanced cancellation: exact')
    print('Error coefficient:',err//g,'/',den//g)
    require(err*100000<den)
    require((c+err)*1000<319*den)
    print('PASS: independent integer check of the order-seven normalized graph inequality.')

if __name__=='__main__':
    run()


