"""Check the main counting identities directly on weighted finite families.
A block is an increasing interval, represented by its distinct vertical rank.
Scores are multiplied by 6 and all widths are unnormalised integers.
No stationarity or guessed optimal weights are used here.
"""
from itertools import combinations, combinations_with_replacement, permutations
from functools import lru_cache
from fractions import Fraction as Q

@lru_cache(None)
def samples(n):
    return [(i,j,k,1 if i==k else (3 if i==j or j==k else 6))
            for i,j,k in combinations_with_replacement(range(n),3)]

def score(seq,w,at,y):
    # Insert a root after 'at' blocks. Equal background ranks are increasing.
    sums=0
    for i,j,k,coef in samples(len(seq)):
        a,b,c=seq[i],seq[j],seq[k]
        if i>=at: yes=y<c<a<=b
        elif j>=at: yes=a<c<y<b
        elif k>=at: yes=a<c<b<y
        else: yes=a<y<b<=c
        if yes: sums+=coef*w[a]*w[b]*w[c]
    return sums

def tot(w,seq):return sum(w[x] for x in seq)
def low(w,seq,p):return sum(w[x] for x in seq if x<p)
def inc(w,seq,p):
    return sum(w[a]*w[b] for a,b in combinations(seq,2) if a<p<b)
def mass231x2(w,seq):
    return sum((1 if a==b else 2)*w[a]*w[b]*w[c]
               for i,c in enumerate(seq) for a,b in combinations_with_replacement(seq[:i],2)
               if c<a<=b)

def test_first(L,Z,F,w):
    # M rank 8, N rank 7. All lower points may be interleaved.
    G=Z+(7,); R=G+F; seq=L+(8,)+R
    u=lambda p:low(w,L,p)
    l=tot(w,L);d=w[8];g=tot(w,G); f=tot(w,F)
    Y=sum(w[p]*u(p) for p in F)
    D2=d*(2*l-d)
    KM=score(seq,w,len(L)+1,8.5)
    assert KM==6*sum(w[p]*(d*u(p)+inc(w,L,p)) for p in R)
    KW=score(seq,w,len(seq)-len(F),7.5)
    assert KW==3*l*d*d+6*sum(w[p]*inc(w,L+G,p) for p in F)
    H=sum(w[p]*(low(w,G,p)*u(p)-inc(w,G,p)) for p in F)
    assert KW==3*l*d*d+6*(g*Y-H+sum(w[p]*inc(w,L,p) for p in F))
    assert score(seq,w,len(L),6.5)==KM+3*w[7]*(2*Y-D2)
    top=max(L)
    high=tuple(p for p in R if p>top)
    m=tot(w,high)
    W=sum(w[p]*u(p)*tot(w,tuple(z for z in R[:i] if z>top))
          for i,p in enumerate(R) if p<top)
    moved=score(seq,w,len(L),top+.5)
    assert moved==KM-3*m*D2+6*W+3*mass231x2(w,high)
    mark=L.index(top)+1
    prior=score(seq,w,mark,top+.5)
    x=tot(w,L[:mark]); k=l-x; c=sum(w[p] for p in F if p>top)
    L1x4=x*x-max(0,4*(Y-l*c)-(f-c)*(4*max(0,l-d)+k))
    assert 4*(prior-moved)<=6*k*L1x4
    if d>=l:
        bonus=Q(d-l,l)*max(0,3*(Y-l*c)-(f-c)*(2*l+k))/3
        L2=Q(x*x,4)-Y+l*c+(f-c)*k-min(Q(x*x,36),bonus)
        assert prior-moved<=6*k*L2

def test_second(L0,Z,T,w):
    L=L0+(8,);G=Z+(9,);F=(7,)+T
    seq=L+(10,)+G+F
    h,b,j,d,H=tot(w,Z),w[9],w[7],w[10],w[8]
    Y=sum(w[p]*low(w,L,p) for p in F)
    P=sum(w[p]*low(w,Z,p) for p in T)
    v=tot(w,L0); l=v+H
    KW=score(seq,w,len(seq)-len(F),9.5)
    KV=score(seq,w,len(seq)-len(T),7.5)
    D2=d*(2*l-d)
    dual=(2*d-v)*H*H-2*v*b*H-(v+h)*b*b+b*D2+j*(2*b*h-D2)+2*j*j*v+2*(b-j)*P
    assert KW-KV==3*(dual+(H+b-j)*(2*Y-D2))

def test_move(L,Z,F,w):
    # Root at the right end of Z. N and M are above all remaining points.
    if not Z or max(F)<Z[-1]:return 0
    seq=L+(8,)+Z+(7,)+F
    z=Z[-1]+.5
    l=tot(w,L);d=w[8];h=tot(w,Z);b=w[7];f=tot(w,F)
    u=low(w,L,z); delta=l-u
    X=sum(w[a]*w[t] for a,t in combinations(L,2) if a>z>t)
    k=h-low(w,Z,z)
    Y=sum(w[p]*low(w,L,p) for p in F)
    P=sum(w[p]*low(w,Z,p) for p in F)
    c=sum(w[p] for p in F if p>z)
    W=sum(w[p]*low(w,L,p) for p in F if p>z)
    at=len(L)+len(Z)+1
    z0=score(seq,w,at,z)
    z1=score(seq,w,at+1,z)
    peak=score(seq,w,at+1,7.5)
    D2=d*(2*l-d)
    adj2=2*(u*delta-X+u*k+W-Y-P)+b*(u+h-k-c)
    assert z1-z0>=3*b*adj2
    # Before imposing Y=D the leading linear term is (Y-D)*delta.
    rhs=3*(2*d-u)*delta**2+3*(2*Y-D2)*delta+6*(b+c-l)*W
    rhs+=3*(2*u*l-b*b-2*Y-2*P)*c-c**3+3*k*(2*Y-2*W-2*u*delta-(u+h)*k)
    rhs+=6*b*c*(h-k)+6*(d-f)*X
    assert peak-z0>=rhs,(seq,w,peak-z0,rhs)
    return 1

def main():
    n1=n2=n3=0
    for p in permutations(range(1,7)):
        w={i:1+(i*i+p[i%6])%6 for i in range(1,11)}
        for i,j in [(2,0),(3,1),(3,2),(4,0),(4,1)]:
            L,Z,F=p[:i],p[i:i+j],p[i+j:]
            w[8]=1+p[0] if i%2 else tot(w,L)+p[1]
            test_first(L,Z,F,w);n1+=1
            n3+=test_move(L,Z,F,w)
            test_second(L,Z,F,w);n2+=1
    print('PASS weighted models, first layer, second layer, root move:',n1,n2,n3)
if __name__=='__main__':main()
