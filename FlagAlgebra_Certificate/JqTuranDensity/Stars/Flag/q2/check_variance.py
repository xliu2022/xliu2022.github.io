"""Exact two-variable inequality for the J4 degree variance lemma.

Run with Python 3.9 or later, standard library only. No graph search.
"""
from fractions import Fraction as Q


def certify(b):
    pmax = Q(50072, 100000)
    xmax, ymax = Q(133, 100), Q(64, 100)
    if not (b > Q(1, 6) and 1/(6*b-1) < xmax and pmax/(pmax+b) < ymax):
        raise ArithmeticError("domain")
    if not (2*pmax-Q(4,7) < Q(431,1000) < 4*b/(1+xmax)):
        raise ArithmeticError("derivative")
    todo = [(Q(0), xmax, Q(0), ymax, 0)]
    splits = row = hs = depth = 0
    while todo:
        l, h, q, r, k = todo.pop()
        depth = max(depth, k)
        if k > 48:
            raise ArithmeticError(("unresolved", l, h, q, r))
        # Box [l,h] x [q,r]. Positivity of all denominators is automatic.
        s = 2+h-q
        d = Q(1,2)+b*l/(1+l)
        if d > Q(2,3) or b*b*l*((3+l)/2-r)**2 > d*(Q(2,3)-d)*r*s*s*(1+h)**2:
            row += 1
            continue
        v, V = l*q, h*r
        u, U = (1+l)*(1-r), (1+h)*(1-q)
        upper = (Q(1,28) + Q(431,1000)*b*V/u
                 - b*b*(v*v+2*v)/(U*U)
                 - b*b*(Q(1,2)+(1+v)/U)**2/(s*s))
        if upper < 0:
            hs += 1
            continue
        splits += 1
        if h-l > r-q:
            z = (l+h)/2
            todo.extend([(l,z,q,r,k+1), (z,h,q,r,k+1)])
        else:
            z = (q+r)/2
            todo.extend([(l,h,q,z,k+1), (l,h,z,r,k+1)])
    if row + hs != splits+1:
        raise ArithmeticError("coverage")
    print("PASS", b, "row", row, "HS", hs, "splits", splits, "depth", depth)


if __name__ == "__main__":
    if not (Q(100142,100000)**12 > Q(178,175)):
        raise ArithmeticError("frame bound")
    certify(Q(3,10))
    certify(Q(147,500))
    certify(Q(293,1000))
