"""Combine exact signed star losses, mass deficit, and the root sensitivity bootstrap."""
from fractions import Fraction as Q
from math import comb,ceil
from pathlib import Path
import json
C=Path(__file__).resolve().parents[1]/'certificates'
read=lambda name:json.loads((C/name).read_text())
pair,mixed,free,defic,disj=(read(s+'.json') for s in ['single-pair','mixed','free','deficit','disjoint'])
STAR=read('star.json')
def take(tab,m):
    return tab[str(min(int(x) for x in tab if int(x)>=m))]
def gain(ep,m,delta,lo=0):
    eps=Q(ep,10**6);t=Q(delta,10**6)
    bt={k:Q(v)/30 for k,v in take(pair,m).items()}
    q1=t+2*eps/t
    md=max(Q(v) for v in take(disj,m).values())
    free_cost=min(12*eps,eps*(6*md+24*q1+8*eps))
    main=bt['missing']-free_cost
    for k in (2,3,4):
        cap=max(Q(take(mixed[str(k)+'-'+ty],m)) for ty in bt)
        moment=t**k+(2**(k+1)-2)*eps*t**(k-2)
        main-=Q(comb(4,k),k+1)*cap*moment
    star=take(STAR,m);ac,ce=map(Q,(star['a'],star['c']))
    rhos=(Q(0),min(Q(1),2*eps/t**2),Q(1))
    gstar=min(main-2*ac*q1+r*(bt['extra']-bt['missing'])-2*(ce-ac)*min(2*t*r,t*r+2*eps/t) for r in rhos)
    gu=30*gstar
    curvature=Q(take(defic['lower_D_over_s'],m))
    return gu+(curvature*Q(lo,ep) if ep else 0)
def root_margins(ep,m,delta=None):
    from math import isqrt
    e=Q(ep,10**6)
    # Averaging the ten candidate costs in a minimum-cost partition.
    rad=Q(isqrt(900000*m)+1,10**6)
    d=Q(3,5)+2*rad if delta is None else Q(delta,10**6)
    u,j=map(Q,take(free,m))
    cu,cj=map(Q,take(read('conditional-free.json'),m));u=min(u,cu);j=min(j,cj)
    multiple=30*e*(d+2*e/d)+60*e**2
    hu,hj=map(Q,take(read('fork.json'),m));sq=e*(d+2*e/d)
    other=60*e*e+20*d*sq
    return (min(20*ep,ceil(10**6*(20*u*e+min(multiple,30*hu*sq+other)))),
            min(40*ep,ceil(10**6*(20*j*e+min(2*multiple,30*hj*sq+2*other)))))
def max_delta(e,m,lo=0):
    ok=[d for d in range(8000,162001,500) if gain(e,m,d,lo)>0]
    return max(ok,default=0)
if __name__=='__main__':
    for tau in (60,80,100,150,200,300,647):
        levels=[i for i in (0,10,30,50,75,100,200,300,647) if i<tau]+[tau]
        print('total',tau,[(a,b,tau-a,max_delta(tau-a,b,a)) for a,b in zip(levels,levels[1:])])
