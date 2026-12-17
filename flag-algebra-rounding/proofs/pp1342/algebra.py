"""Exact rational univariate certificate. Run with Python 3 and python-flint.
No need for a Groebner-basis computation or numerical root finder.
"""
from collections import Counter
from itertools import product
import multiprocessing as mp
import os
from flint import fmpz_poly as U
import isolate as I

if not __debug__:
    raise RuntimeError("Enable Python assertions.")

X = U([0, 1])
c = I.coordinates
f = U(c['g'])
P = U(I.poly)
u,v = map(U,c['y'])
s,t = map(U,c['z'])
H = (8*X-3*X*X-3)*v-2*X*u
N = 4*(2*v+u)*s+H*t
A = N*t
D = 4*v*s*t
ell = s*t*(2*v+4*X*u+H)
W = [4*v*s*s, X*D-4*v*s*s, ell-X*D, D, D-ell, 4*u*s*t, H*t*t]
assert sum(W)==A
L = 4*X**2*(2-X)*v**2*t + H*(u*t-s*v)
B,C = 96*L*v*s**3,t*N**3
g = B.gcd(C)
B,C = B//g,C//g
assert max(B.degree(),C.degree())==883

def vanishes(h):
    # Primitive integer divisor. Check the full identity, no modular test.
    if h:
        assert (h//f)*f==h

def limits(h):
    return I.at_x(list(map(int,h.coeffs())))

def enclose(num,den,lo,hi,scale):
    a,b = limits(num)
    c,d = limits(den)
    if d<0:
        a,b,c,d=-b,-a,-d,-c
    assert c>0 and a*scale>lo*d and b*scale<hi*c

def critical():
    names=[1,3,5,7,6,4,2]
    # The derivative / 4 sums over the other three ordered draws.
    partials=[]
    for i in range(7):
        terms=Counter()
        for trip in product(range(7),repeat=3):
            a,b,c,d=sorted((i,)+trip)
            if names[a]<names[d]<names[b]<=names[c]:
                terms[tuple(sorted(trip))]+=1
        partials.append(sum(n*W[j]*W[k]*W[l] for (j,k,l),n in terms.items()))
    # eta from the derivative at the last block.
    e=partials[3]-partials[6]
    h=3*W[0]*W[6]**2
    enclose(e,h,464,465,1000)
    vanishes(e**2+6*e*h-3*h**2)
    for i,partial in enumerate(partials):
        out=partial*h
        if i==0: out+=e*W[6]**3
        if i==6: out+=e*h
        vanishes(C*out-h*B*(A**3-(W[0]**3 if i==0 else 0)))
    print('PASS stationarity in all 7 coordinates and positive eta',flush=True)

def resultant_at(i):
    q=i*C-B
    assert q.degree()==883
    return int(f.resultant(q))

def check_resultant():
    # f has degree 144. Values at 145 integers identify the resultant
    # up to a nonzero constant. All evaluation degrees checked here.
    jobs=int(os.environ.get('RES_JOBS','4'))
    with mp.get_context('fork').Pool(jobs) as pool:
        values=pool.map(resultant_at,range(145),chunksize=1)
    assert P(0) and values[0]
    for i,r in enumerate(values):
        assert r*P(0)==values[0]*P(i)
    print('PASS resultant at 145 distinct integers',flush=True)

def main():
    I.main()
    for i,b in enumerate([217413,17060,51610,434072,147990,76446,55409]):
        enclose(W[i],A,b-1,b+1,10**6)
    # Widths to ten decimal places, truncated (not rounded).
    for title,w,k in [('v',W[0]+W[1],2344725781),('r',W[6],554097124),('m',W[0],2174127723)]:
        enclose(w,A,k,k+1,10**10)
        print('PASS',title,'in',k,k+1,'units of 1e-10')
    enclose(B,C,int(I.p85),int(I.p85)+1,10**85)
    print('PASS coordinates and value intervals',flush=True)
    critical()
    unit, factors = P.factor()
    assert unit == 1 and factors == [(P, 1)]
    print('PASS irreducible over Q, degree',P.degree(),flush=True)
    check_resultant()

if __name__=='__main__':
    main()
