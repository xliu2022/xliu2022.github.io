"""Exact rational checks for the F52 degree and symmetrisation proof. Python >= 3.9."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial
from pathlib import Path
import argparse
import json

B = Q(525, 1024)
B4 = Q(72, 125)
C = Q(68, 100)
k = Q(19, 100)
z = Q(46, 100)
s = Q(88, 100)
rho = Q(15, 100)
eps = Q(1, 100000)
p0 = Q(20635, 100000)
a_lower = Q(83223426979, 10**11)
a_upper = Q(83223426980, 10**11)


def check_algebraic():
    # a > 1/2 and sqrt(10)=4-6a(1-a).  The right side increases with a.
    assert Q(1, 2) < a_lower < a_upper < 1
    assert (4-6*a_lower*(1-a_lower))**2 < 10 < (4-6*a_upper*(1-a_upper))**2
    left, right = Q(20637562021, 10**11), Q(20637562022, 10**11)
    assert (9*left/B+28)**2 < 1000 < (9*right/B+28)**2
    assert left-eps > p0 and left-7*eps/6 > p0
    return left, right


def bernstein(fn, lo, hi, degree):
    """Recover a polynomial of degree at most degree by interpolation at equally spaced points."""
    values = [fn(lo + (hi-lo)*Q(i, degree)) for i in range(degree+1)]
    # Newton expansion in y=(x-lo)/(hi-lo) with nodes 0,...,1.
    power = [Q(0)]*(degree+1)
    basis = [Q(1)]
    for order in range(degree+1):
        for i, b in enumerate(basis):
            power[i] += values[0]*b/factorial(order)
        values = [b-a for a,b in zip(values,values[1:])]
        basis = [degree*a-order*b for a,b in zip([Q(0)]+basis,basis+[Q(0)])]
    out = [sum(power[j]*Q(comb(i,j),comb(degree,j)) for j in range(i+1))
           for i in range(degree+1)]
    for i in range(2*degree+2):
        x = Q(i,2*degree+1)
        v = sum(u*comb(degree,j)*x**j*(1-x)**(degree-j) for j,u in enumerate(out))
        assert v == fn(lo+(hi-lo)*x)
    return out


def gap(d, theta):
    return B*(1-d)**5 + 10*d**3*((Q(1,2)-theta)*(1-d)**2+theta*(2-d)**2/8)


def scarce(u):
    mixed = 4*((k-u)*3*k**2+u*k**3)
    return B*z**5 + 5*C*z**4*(z-u) + 5*u*(rho+mixed)


def min_degree(d, coeff):
    h = d**3*(4*(1-d)+coeff*(3*d-2))
    return (B+5*C)*s**5*(1-d)**5 + Q(256,625)*h + B*k**5


def divided_loss(b):
    return (5*(1-k)**2 * sum(k**(2-j)*(k-b)**j for j in range(3))
            +5*(1-k) * sum(k**(3-j)*(k-b)**j for j in range(4)))


def check_numerics():
    root_cap = (3/(4-B4))**3
    assert root_cap < C
    polynomials = {
        'degree_gap_0': (lambda d: gap(d,0), k,1-z,5),
        'degree_gap_1': (lambda d: gap(d,B4/2), k,1-z,5),
        'scarce_H': (scarce, Q(0),k,2),
        'degree_in_A_0': (lambda d: min_degree(d,0), Q(3,5),Q(2,3),5),
        'degree_in_A_1': (lambda d: min_degree(d,B4), Q(2,3),Q(3,4),5),
    }
    coef = {key: bernstein(*args) for key,args in polynomials.items()}
    for row in coef.values():
        assert max(row)<p0
    assert 1-z > Q(3,5)*s
    assert (2-k)**2/8 < (1-k)**2
    assert k < Q(1,2)
    assert (1-s)*(p0+7*eps/6) + s*B*z**5 < p0/6
    assert k*(p0-7*eps/6-5*k**3*(1-k)**2)>p0/6
    cut = Q(3,50)
    gaps = [5*rho-10*s**3*b-divided_loss(b) for b in (Q(0),cut)]
    gaps.extend(5*rho/2-5*s**2*b**2-divided_loss(b) for b in (cut,k))
    assert min(gaps)>Q(17,1000)
    assert 6*min(gaps)>42*eps
    # Second derivative of h+cf+eta*j for a nonadjacent pair in the large block.
    q = Q(1,4)
    cmax = s/(6*(1-s))
    jmax = eps*s**2/(6*(1-s))
    slope = 20*(1-2*q)*(1-3*q)-60*cmax*Q(256,243)*q**3-420*jmax
    assert slope>Q(128,100)
    assert k/(6*(1-k))+7*eps*k*k/(6*(1-k))<Q(1,12)
    return dict(bernstein=coef,cut_margins=gaps,rooted_H_cap=root_cap,
                second_derivative_per_difference=slope)


def root_H(i):
    return Q((6+4*(8-i))*i*(i-1)*(i-2),8**4)


def root_isolate(i):
    return Q(10*(8-i)*(7-i)*(6-i)*(5-i),8**5)


def root_upper(i,j):
    a,t = a_upper, 1-a_lower
    return (a**5*root_isolate(i)+t**5*root_isolate(j)
            +5*a**4*t*(1-Q(j,8))*root_H(i)+5*t**4*a*(1-Q(i,8))*root_H(j))


def check_perfect(left):
    assert root_H(7)==root_isolate(0)==B and root_isolate(7)==root_H(0)==0
    standard = {(7,0),(0,7)}
    bounds = [(left-root_upper(i,j),i,j) for i in range(9) for j in range(9)
              if (i,j) not in standard]
    gap,i,j = min(bounds)
    assert (i,j)==(0,8) and gap>Q(1,16000)
    a,t = a_lower, 1-a_upper
    margins = [4*x**3*y*Q(num,8**3) for x,y in ((a,t),(t,a)) for num in (84,150)]
    margins.append(B*(a**4+t**4))
    assert min(margins)>Q(1,400)
    assert 15*Q(1,500)-180*Q(1,100000)>0
    return dict(nonstandard_profiles=len(bounds),closest_profile=[i,j],
                insertion_gap_lower=gap, pair_gap_lower=min(margins))


def check_rounding():
    # On each residue class N(m) has degree at most five. Two fourth
    # differences determine the affine fourth difference of its remainder.
    for r in range(8):
        values=[]
        for m in range(r,r+48,8):
            parts=[(m+i)//8 for i in range(8)]
            count=sum(comb(x,2)*sum(a*b*c for a,b,c in combinations(parts[:i]+parts[i+1:],3))
                      for i,x in enumerate(parts))
            values.append(count-B*(m**5-8*m**4)/120)
        for _ in range(4):
            values=[y-x for x,y in zip(values,values[1:])]
        assert values==[0,0]
    # 8*g'(a)/f''(a) = 8*(1-6v)/((8-12v)*(2a-1)) at the optimum.
    v_min=a_upper*(1-a_upper)
    v_max=a_lower*(1-a_lower)
    lo=8*(1-6*v_max)/((8-12*v_min)*(2*a_upper-1))
    hi=8*(1-6*v_min)/((8-12*v_max)*(2*a_lower-1))
    assert Q(3089187,10**7)<lo<hi<Q(3089188,10**7)
    return dict(residue_polynomials=8,outer_shift_interval=[lo,hi])


def stringify(v):
    if isinstance(v,Q):
        return str(v)
    if isinstance(v,dict):
        return {k:stringify(t) for k,t in v.items()}
    if isinstance(v,(list,tuple)):
        return [stringify(t) for t in v]
    return v


def verify():
    left,right = check_algebraic()
    result = dict(density_interval=[left,right],large_component_interval=[a_lower,a_upper],
                  **check_numerics(), **check_perfect(left), **check_rounding())
    for name,row in result['bernstein'].items():
        print(name, 'maximum coefficient', max(row), float(max(row)))
    for key in ('cut_margins','second_derivative_per_difference','insertion_gap_lower','pair_gap_lower'):
        value=result[key]
        print(key,[float(x) for x in value] if isinstance(value,list) else float(value))
    return stringify(result)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Please enable Python assertions.')
    ap=argparse.ArgumentParser()
    ap.add_argument('--save',type=Path)
    opt=ap.parse_args()
    result=verify()
    if opt.save:
        opt.save.write_text(json.dumps(result,indent=2)+'\n')
