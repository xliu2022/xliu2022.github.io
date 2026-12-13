"""Evaluation of the induced probabilities of the candidate graphons."""
from functools import lru_cache
from math import prod
from sage.all import AA, QQ, PolynomialRing, NumberField


def symmetric_monomial(i,j,u):
    # The average of x^i(1-x)^j under x <-> 1-x, with u=x(1-x).
    n=abs(i-j)
    a,b=2+0*u,1+0*u
    for _ in range(n):
        a,b=b,b-u*a
    return u**min(i,j)*a/2


def algebraic_model(case):
    ring=PolynomialRing(QQ,'t')
    coefficients={67:[-20,98,-157,94,-26,6],39:[-10,0,1],
                  22:[1,-6,0,0,0,0,4],34:[1,-9,0,0,0,0,6],62:[1,-9,0,0,0,0,6]}
    brackets={67:(.467,.469),39:(3.16,3.17),22:(.166,.167),34:(.111,.112),62:(.111,.112)}
    p=ring(coefficients[case]); lo,hi=brackets[case]
    root,=[v for v,k in p.roots(AA) if lo<v<hi]
    A=NumberField(p,'a'); a=A.gen()
    if case==67:
        beta=(42*a**4-158*a**3+566*a*a-775*a+270)/72
        target=(-29080*a**4+124565*a**3-154295*a**2+52660*a-400)/46656
        mass=(beta,QQ(1)/2-beta);prob=(a,1-a,1,1);rec=0
    elif case==39:
        target=(25*a-70)/144; mass=();prob=(1,1,1,1);rec=0
    else:
        rec=2 if case==22 else 3
        mass=(a,QQ(1)/rec-a);prob=(1,1,1,1)
        target=(60 if case==22 else 480)*mass[0]**2*mass[1]**3
    @lru_cache(None)
    def monomial(ss,ex):
        if case==39:
            x,y,c,d,e,f=ss
            return (symmetric_monomial(x,y,(4-a)/6)*symmetric_monomial(c,d,QQ(1)/6)
                    *symmetric_monomial(e,f,QQ(1)/6)/2**(x+y))
        return prod(v**j for v,j in zip(mass,ss))*prod(v**j for v,j in zip(prob,ex))
    return A,root,target,monomial,lambda n:1-rec*a**n


def evaluate(terms,monomial,denominator):
    all_w={1:{0:1}}
    for n,rows in sorted(terms.items()):
        acc={}
        for (sizes,ex,sub),freq in rows.items():
            coefficient=monomial(sizes,ex)*prod(all_w[s][h] for s,h in sub)
            for h,ways in freq.items():
                acc[h]=acc.get(h,0)+ways*coefficient
        den=denominator(n)
        all_w[n]={h:x/den for h,x in acc.items()}
    return all_w
