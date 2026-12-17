"""Exact sanity checks. No random tests are used to certify an interval."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, combinations, permutations, product
from functools import lru_cache

def constants():
    assert (2*F(366026,10**6)+1)**2>3
    assert F(366026,10**6)<F(367,1000)
    assert (4*F(433013,10**6))**2>3
    assert F(433013,10**6)<F(434,1000)
    assert (F(464101615137755,10**15)+3)**2>12
    assert F(464101615137755,10**15)<F(4641016151378,10**13)
    assert F(331394328379,10**13)*6<F(198836597027729,10**15)
    assert F(331394934000,10**13)*6>F(198836959771,10**12)
    assert F(1,6)/F(469,1000)>F(35,100) and F(246,377)<F(66,100)
    print('PASS endpoint inequalities')

@lru_cache(None)
def groups(n):
    rows=[]
    for p in combinations_with_replacement(range(n),4):
        if p[0]==p[1] or p[2]==p[3]:continue
        rows.append((*p,12 if p[1]==p[2] else 24))
    return rows

def count(seq,wt,last):
    total=0
    for i,j,k,l,c in groups(len(seq)):
        a,b,u,v=seq[i],seq[j],seq[k],seq[l]
        if v==last and a<v<b<=u:
            total+=c*wt[a]*wt[b]*wt[u]*wt[v]
    return total

def layer(L,T,w):
    A=(8,10,9,7)
    H,d,b,j=[w[t] for t in A]
    v=sum(w[t] for t in L)
    Q=sum(w[t] for t in A)
    p0=H+d
    C=F(p0*p0+b*b+j*j,2)+H*b
    earlier=[]
    lin=quad=0
    cuts=[]
    for t in T:
        y=sum(w[i] for i in L if i<t)
        cuts.append(y)
        val=y*(C+Q*(v-y)+F((v-y)**2,2))
        val+=y*sum(F(w[p]**2,2) for p in earlier)
        val+=y*sum(w[p]*(u-y) for p,u in zip(earlier,cuts))
        new=count(tuple(sorted(L))+A+T,w,t)
        assert new==24*w[t]*val
        X=sum(w[i]*w[h] for i,h in combinations(L,2) if i>t>h)
        V=sum(w[i]*w[h] for i,h in combinations(L,2) if i>h>t)
        assert new-count(L+A+T,w,t)>=24*w[t]*(Q*X+y*V)
        earlier.append(t)
    r=sum(w[t] for t in T)
    m=F(sum(w[t]*y for t,y in zip(T,cuts)),r)
    h=0
    for t,y in zip(T,cuts):
        lin+=w[t]*(r-w[t]-2*h)*(y-m)
        quad-=w[t]*(F(w[t],2)+h)*(y-m)**2
        h+=w[t]
    assert m*lin+quad==sum(w[T[i]]*w[T[k]]*cuts[k]*(cuts[i]-cuts[k])
                           for i,k in combinations(range(len(T)),2))

def assignments():
    n=0
    for T in combinations(range(7),3):
        T=T[::-1]
        for L in permutations(sorted(set(range(7))-set(T))):
            for i in range(3):
                w=[1+(a*a+(i+1)*a+3*i)%7 for a in range(11)]
                layer(L,T,w)
                n+=1
    print('PASS',n,'weighted tests of sorting, layer count and quadratic remainder')

def template():
    ranks=(1,3,5,7,6,4,2)
    rows=[]
    for a,b,c,d in combinations_with_replacement(range(7),4):
        if ranks[a]<ranks[d]<ranks[b]<=ranks[c]:
            rows.append((a,b,c,d,12 if b==c else 24))
    # Each variable has degree <=4. The whole Cartesian grid suffices.
    for w in product(range(5),repeat=7):
        m,x,h,d,b,j,r=w
        v=m+x
        S2=(v+h)*d*d*b+j*v*((h+d)**2+2*h*b+b*b)
        S2+=r*m*((d+h)**2+2*h*b+b*b+j*j+2*(h+d+b+j)*x+x*x)
        assert 12*S2==sum(c*w[i]*w[k]*w[l]*w[t] for i,k,l,t,c in rows)
    print('PASS template count polynomial, 78125 tensor grid points')

if __name__=='__main__':
    constants()
    template()
    assignments()
