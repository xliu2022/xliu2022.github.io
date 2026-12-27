"""Exact arithmetic for Projective planes and the Turan density of 3-uniform stars.

Run with Python 3.9 or later. No packages are required.
The first table is a Newton expansion, valid for all integer q >= 9
by the degree bound proved in Section S1 of the supplement. The remaining tables are
exact rational checks at q = 8. The graph arguments are in the paper.
"""
from fractions import Fraction as F
from math import floor


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def margins(q):
    """Groups I to IV of Section S1 of the supplement. The last item is Table 2 data."""
    q = F(q)
    t = q + 1
    u, c, rho = 1/t, q/t, 1/(q*t+1)
    eps = 2*c*rho/(1+rho) + rho/10000
    ell = F(".32")
    A, B, C = (1+2*u)/q, (q+2)/q**2, 1-1/q
    eta = 2/(1+rho)
    if q == 8:
        R, h, L, omega, K = map(F, (".0216", ".49", ".5068", ".016", "1.84"))
    else:
        R, h, L, omega, K = F("1.6")*rho, ell, (1+rho)/2-F(".0002"), 0, F("1.85")
    D0 = L-A
    Lambda = c*(2-2*R-ell)-4/q**2
    p_star = eta*Lambda-2-(3-eta*(h-3*R))*4*R/(h-4*R)-2*eta*R
    x_star = eta*omega-(3-eta*R)*(h-ell)*R/(h-4*R)

    def cap(level, lo, hi):
        def G(z):
            return z*(2*(c-level)-c*z)-eps
        return [hi-(u+eps)/(1-level), G(lo), G(hi)]

    def f(b, d):
        return (1-2*u)*b**2+u+d-(1-b)**2/q

    def Phi(b, d):
        return (C-B)*f(b, d)-B*(3*u*b**2+u**2-4*u*b-2*u*d)-2*D0*(b-u)

    groups = {
        "I": cap(ell, R, F(".2")),
        "II": [h-4*R, 3-eta*(h-3*R), 1-eta*L-F(".00009"), p_star,
               C-B, D0, 1-ell-K*u, (C-B)*(1-2*u-1/q)-3*u*B],
    }
    if q >= 9:
        H = f(K*u, eps)
        lam = F(".415")
        groups["III"] = [-Phi(K*u, eps), -Phi(1-ell, eps), H,
                         lam-(3-2*u)*u-(3-2*u)**2*H/(12*lam), D0-C*lam]
        return groups, []

    z0, gamma, limit = F(".032"), F(".136"), F(".88")
    beta = B/C
    alpha = 3-2*beta-(2-beta)*u
    groups["I"] += cap(h, z0, F(".27"))
    groups["IV"] = [
        x_star, 2*(c-ell)-c*R-2*eps, 1-z0-h-K*u,
        -Phi(1-z0-h, eps)-omega, -Phi(1-ell, eps)-omega,
        2*(K*u-u-eps)-gamma, 1-z0-eps/gamma-(1-ell)/limit,
        C-B+2*u*B-D0, D0*eps-Phi(K*u, eps), D0*eps-Phi(limit, eps),
        (2-beta)*u-beta, alpha,
    ]
    rows = []
    intervals = [
        ("0", ".017", "1", "3.64", "1.67"),
        (".017", ".021", ".95", "3.562", "1.668"),
        (".021", ".023", ".95", "3.573", "1.682"),
        (".023", eps, ".95", "3.578", "1.6892"),
    ]
    prev = F(0)
    for values in intervals:
        lo, hi, s, l, x = map(F, values)
        require(lo == prev and hi > lo and 0 <= x <= K, "scale intervals")
        prev = hi
        H = f(K*u, hi)/u**2
        P = l-2*beta*s-alpha*x+3*(l+beta*x)*(x-s)**2/H
        deriv = -alpha+3*(2*(l+beta*x)*(x-s)+beta*(x-s)**2)/H
        shift = (1-s)*u
        slope = D0/C-u*(l+2*beta*(1-s))
        gap = D0/C*lo-l*u*(lo+t*shift**2)-beta*(2*shift*lo+shift**2)
        rows.append([H, l-2*beta*s, P-x*deriv, P+(K-x)*deriv, slope, gap])
    require(prev == eps, "end of scale intervals")
    return groups, rows


def multiplier(q):
    t = q+1
    m = q*t+1
    return q**3*t**5*m**2*(m+1)*(m-20)


def newton(values):
    """Successive first entries of the rows of forward differences."""
    while values:
        yield values[0]
        values = [y-x for x, y in zip(values, values[1:])]


def verify_large_orders():
    print("q >= 9. Group / margins / positive / zero / floor(min positive)")
    tables = [margins(q)[0] for q in range(9, 26)]
    for name in ("I", "II", "III"):
        coeff = []
        n = len(tables[0][name])
        for j in range(n):
            col = [multiplier(q)*tab[name][j] for q, tab in enumerate(tables, 9)]
            a = list(newton(col))
            require(a[0] > 0 and min(a) >= 0, (name, j+1, a))
            coeff.extend(a)
        positive = [v for v in coeff if v > 0]
        print(name, n, len(positive), coeff.count(0), floor(min(positive)))


def verify_boundary():
    groups, rows = margins(8)
    print("q = 8. Group / margins / floor(10^6 * min)")
    for name, group in groups.items():
        require(min(group) > 0, (name, group))
        print(name, len(group), floor(10**6*min(group)))
    print("Scale row / H/u^2 / curvature / left / right / slope / gap")
    print("Floor after multiplication by 10^k, k = 2, 2, 4, 4, 6, 8")
    for i, row in enumerate(rows, 1):
        require(min(row[:-1]) > 0, (i, row))
        require(row[-1] == 0 if i == 1 else row[-1] > 0, (i, row[-1]))
        print(i, *(floor(a*10**k) for a, k in zip(row, [2, 2, 4, 4, 6, 8])))


if __name__ == "__main__":
    verify_large_orders()
    verify_boundary()
    print("All arithmetic checks passed.")
