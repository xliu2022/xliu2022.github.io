"""Global F46 proof. All bounds are integer comparisons or fractions.
No LP or SDP solver and no estimates of numerical error are used here."""
from pathlib import Path
from fractions import Fraction as Q
from math import lcm
import numpy as np
import flag,limbs,reassemble
L=Q(38400,637421)
a=Q('.3908')
b=Q('.4735')
gamma=Q('.018')
delta=Q('.00012')
floor=Q('.0018')
def side(A,sgn,end,filename,rows):
    ev,T,M,extra=A
    with np.load(flag.D/(filename+'.npz'),allow_pickle=False) as Z:
        n=int(Z['den'])
        assert n==2**34 and int(Z['sign'])==sgn and Q(str(Z['a']))==end
        V=Z['multipliers']
        assert V.shape==(156,) and V.dtype=='i8' and V.min()>=0
        G=[Z['A%d'%i] for i in range(170)]
    score=ev.eval(G)
    lit=limbs.Exact(ev.tmp).evaluate(G)
    assert np.array_equal(score,lit)
    # E[sgn*(T-end*M)] >= 0 on the side under consideration, counts / 28.
    common=40320*n*n*end.denominator
    p=M[:,58]*(common//28)+score*end.denominator
    p+=((T*end.denominator-M*end.numerator)@V.astype(object))*(sgn*1440*n)
    assert all(type(r) is int for r in p)
    cost=Q(max(p),common)
    assert cost==reassemble.tail(rows,sgn,end,V,lit)
    print('Excluded side',sgn,'at',end,'max',cost,float(cost),flush=True)
    assert cost<(Q('.060029') if sgn==-1 else Q('.057191'))<L
    return cost
def check(A):
    ev,T,M,(cy,invalid,deck,nerr)=A
    rows=reassemble.byhost(A)
    side(A,-1,a,'edgeL',rows)
    side(A,+1,b,'edgeR',rows)
    assert cy.shape==(12346,) and int(max(cy))==2 and min(cy)>=0
    assert deck.shape==(50,9) and nerr.min()>0 and nerr.max()<=36
    with np.load(flag.D/'cycle28.npz',allow_pickle=False)as Z:
        n=int(Z['den'])
        assert n==2**50 and Q(str(Z['a']))==a and Q(str(Z['b']))==b
        assert Z['m'].shape==(3,6) and Z['h'].shape==(2,156)
        assert Z['m'].dtype=='i8' and Z['h'].dtype=='i8'
        m,h=Z['m'].astype(object),Z['h'].astype(object)
        assert np.array_equal(m[0],m[1]) and np.array_equal(m[0],m[2])
        # The average root multiplier, grouped by the number of edges in a triple.
        v=m[0].tolist()
        low=Q(min(3*v[0],v[1]+2*v[2],3*v[5]),3*n)
        mid=Q(2*v[3]+v[4],3*n)
        bound=low+min(mid-low,0)*3*b/2
        assert bound>floor and L+gamma*delta/(4*floor)<Q('.061')
        print('Admissible root multiplier, lower bound',bound,float(bound))
        G=flag.polygram(ev,Z)
        points=limbs.check(ev,Z,G)
    # Every component below shares a positive common denominator.
    common=lcm(2*40320*n*n,168*L.denominator*n,56*a.denominator*n,
               56*b.denominator*n,8*14*gamma.denominator,8*gamma.denominator*delta.denominator,4*gamma.denominator)
    def lift(q):
        y=q*common
        assert y.denominator==1
        return y.numerator
    def prod(end,h):
        return ((T*end.denominator-M*end.numerator)@h)*lift(Q(1,56*n*end.denominator))
    dep=[2*prod(a,h[0]),prod(b,h[0])+prod(a,h[1]),2*prod(b,h[1])]
    R=ev.raw.astype(object)
    root=(L.denominator*R[:,:6]-L.numerator*R[:,6:12])@m[0]*lift(Q(1,168*L.denominator*n))
    fixed=root+invalid*lift(gamma*Q(15,112))-cy*lift(gamma*delta/8)
    full8=[];full9=[]
    for k in range(3):
        p8=G[k]*lift(Q(1,2*40320*n*n))+fixed+dep[k]
        p9=p8[deck].sum(1)+nerr*lift(gamma/4)
        assert all(type(t) is int for t in p8) and all(type(t) is int for t in p9)
        e=Q(max(p8),common);r=Q(max(p9),9*common)
        full8.append([Q(x,common)for x in p8])
        full9.append([Q(x,9*common)for x in p9])
        print('Coefficient',k,'8-host',e,float(e),'9-deck',r,float(r),flush=True)
        assert e<Q(-201,10**12) and r<Q([-74,-202,-1093][k],10**9)
    reassemble.main(rows,A,m,h,points,full8,full9)
    print('PASS for the full global argument: a seven-cycle of cost below 3/25000.')
