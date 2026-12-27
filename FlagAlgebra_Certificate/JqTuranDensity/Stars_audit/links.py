"""Third check of the normalized q=7 graph inequality, using characteristic
polynomials and direct projections of labelled patterns. Standard library.
"""
import json
from collections import defaultdict,Counter
from fractions import Fraction as Q
from functools import cache
from itertools import permutations,combinations,product
from math import comb,perm
from pathlib import Path

def test(b):
    if not b: raise ArithmeticError('Check failed')
def psd(A):
    # Real symmetric A has no negative eigenvalues precisely when
    # det(sI + A) has nonnegative coefficients. Compute via Newton sums.
    n=len(A)
    power=A
    elementary=[1]
    sums=[0]
    for j in range(1,n+1):
        sums.append(sum(power[i][i] for i in range(n)))
        num=sum((-1)**(k-1)*sums[k]*elementary[j-k] for k in range(1,j+1))
        test(num>=0 and num%j==0)
        elementary.append(num//j)
        power=[[sum(x*y for x,y in zip(row,col)) for col in A] for row in power]
    return max(j for j,d in enumerate(elementary) if d)
def bit(g,x,y):
    return (g>>(comb(max(x,y),2)+min(x,y)))&1
def encode(g,V):
    return sum(bit(g,V[i],V[j])<<(comb(j,2)+i) for i,j in combinations(range(len(V)),2))

@cache
def canonical(n,g):
    # Classify the graph of nonedges. All its isolated vertices are interchangeable
    # with the initial clique, and a 9-clique in the original graph is impossible.
    V=range(n)
    active=[i for i in V if any(i!=j and bit(g,i,j) for j in V)]
    m=len(active)
    key=max(encode(g,p) for p in permutations(active))
    classes=[frozenset(j for j in active if i==j or bit(g,i,j)) for i in active]
    clustered=all(not (a&b) or a==b for a,b in combinations(classes,2))
    alpha=max(k for k in range(m+1) if any(not encode(g,W) for W in combinations(active,k)))
    return m,key,alpha,clustered

def main():
    data=json.loads((Path(__file__).resolve().parent.parent/'Stars/Flag/q7/q7_certificate.json').read_text('utf8'))
    scale=data['scale']
    lam=Q(data['numerator'],scale)
    B=Q(9,49)
    C=Q(6,7)
    test(lam==Q(632837697721,2000000000000))
    # Express lambda*d + BV - CT in units of the residual.
    residual=defaultdict(Q)
    residual[0,0,0]+=B/64-lam/8
    residual[0,2,1]+=lam-B/4
    residual[0,3,3]+=B-C
    residual[0,3,7]+=B
    blocks=Counter()
    ranks=Counter()
    for r,a,root,op,flags,vec in data['blocks']:
        def at(i,j): return vec[comb(max(i,j)+1,2)+min(i,j)]
        N=len(flags)
        test(len(vec)==comb(N+1,2) and all(type(t) is int for t in vec))
        test(0<=root<2**comb(a,2) and 0<=r<=8)
        for b,d in flags: test(b>=0 and 0<=d<2**(comb(a+b,2)-comb(a,2)))
        test(len(set(map(tuple,flags)))==N)
        A=[[at(i,j) for j in range(N)] for i in range(N)]
        if op!='zero': ranks[psd(A)]+=1
        blocks[op if isinstance(op,str) else 'cap']+=1
        if op=='one': m,extra=1,0
        elif op in ['zero','room']:
            if op=='zero': test(r==0)
            m,extra=1,1
        elif op=='gap':
            test(r==0)
            m,extra=Q(155173,10**6),2
        else:
            test(isinstance(op,int) and 0<=op<a)
            m,extra=Q(7,25),1
        index={(b,v):j for j,(b,v) in enumerate(flags)}
        sizes={b for b,d in flags}
        for b,c in product(sizes,repeat=2):
            left=list(range(a+b))
            right=list(range(a))+list(range(a+b,a+b+c))
            n=a+b+c
            test(n+extra<=5)
            shift=comb(a,2)
            # For each complete pattern read both flag labels by restriction.
            for g in range(root,1<<comb(n,2),1<<shift):
                i=index.get((b,encode(g,left)>>shift))
                j=index.get((c,encode(g,right)>>shift))
                if i is None or j is None or A[i][j]==0: continue
                val=Q(A[i][j],scale)
                residual[r,n,g]-=m*val
                if extra:
                    for z in range(g,1<<comb(n+extra,2),1<<comb(n,2)):
                        if extra==2 and not bit(z,n,n+1): continue
                        if type(op)==int and not bit(z,op,n): continue
                        residual[r,n+extra,z]+=val
    reduced=defaultdict(Q)
    base=Q(0)
    for (r,n,g),v in residual.items():
        a,mask,alpha,clustered=canonical(n,g)
        total=r+n
        j=total-a+alpha
        if j>8:continue
        reduced[total,a,mask]+=v
        if clustered: base+=v*Q(perm(8,j),8**total)
    err=sum(11*comb(key[0],2)*abs(coef) for key,coef in reduced.items())
    test(base==0 and err==Q(33464389987318917,31360000000000000000000))
    test(lam+err<Q(319,1000))
    print('Blocks',dict(blocks),'PSD block ranks',dict(sorted(ranks.items())))
    print('Residual at equal masses',base,'error',err,'slack to 0.319',Q(319,1000)-lam-err)

def scalars():
    q=Q(7)
    u=1/(q+1)
    c=1-u
    rho=1/(q*q+q+1)
    p=c*(1-rho)/(1+rho)
    eta=2/(1+rho)
    eps=c-p+Q(1,10**7)
    A=4*c/49+(1-2*u)/7
    B=Q(9,49)
    C=Q(6,7)
    R,Z,h,l,L,w,k,a,rate=map(Q,['.0278','.043','.5','.32','.5086','.104','.33','.32','.24'])
    test(eps==Q(7,232)+Q(1,10**7)<Q('.030173') and A==Q(5,28))
    for t,b,d in [(l,R,Q('.24')),(h,Z,Q('.32'))]:
        test((1-c+eps)/(1-t)<d)
        for x in (b,d):test(c*(1-x)**2+2*t*x<c-eps)
    test(2*(c-l)-c*R>2*eps)
    K=(2+c-eta*(h-3*R))/(h-4*R)
    test(h-4*R>0 and 4*K*l>2)
    D=1-eta*L
    xi=eta*w-(eta+K)*R
    H=eta*(c*(2-2*R-l)-Q(4,49)-2*R)-2-(4*K-1/l)*R
    test(D>Q('.00033') and xi>Q('.0027') and H>Q('.022'))
    # Check the sampling bounds with the actual sum of the conditioning factors.
    m=7**2+7+1
    gap=rho**4/10**7
    test(p-gap>c-eps and p-gap-3*R>Q(3,4))
    test(eta*c*(1-R)==Q(1939539,1160000) and D==Q(49,145000))
    test(1/D<12000 and 1-2*R>Q(1,2))
    test(32*m**4*gap<Q(1,10000))
    test(3*gap*sum(Q(2*m,j) for j in range(1,m+1))**3/D<Q(1,8))
    test(a+k*eps<L-A and a>Q('.319') and a>k*eps)
    test(1-Z-eps/rate>(1-h)/Q('.61'))
    test(2*(Q('.28')-u-eps)>rate)
    def deriv(b,d):
        tp=b*b-2*u*b*b+u+d-(1-b)**2/7
        vp=tp+3*u*b*b+u*u-4*u*b-2*u*d
        return C*tp-B*vp-2*(a+2*k*d)*(b-u)
    test((C-B)*(1-2*u-Q(1,7))-3*u*B>0)
    for d in (Q(0),eps):
        first=[10**6*(-deriv(b,d)-w*min(h-l,b+h+Z-1))//1 for b in [1-Z-h,1-Z-l,1-l]]
        last=[10**6*(-deriv(b,d)+a*d-k*d*d)//1 for b in (Q('.28'),Q('.61'))]
        test(first==([26459,4817,858] if d==0 else [17976,3503,1257]))
        test(last==([7847,25380] if d==0 else [1669,32345]))
        print('q7 endpoint floors',first,last)
    print('Coefficients D,H,xi',D,H,xi)

if __name__=='__main__':
    scalars()
    main()
    print('PASS. All nonzero-multiplier PSD tests, reduced moments and scalar checks.')
