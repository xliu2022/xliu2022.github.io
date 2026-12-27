"""Exact scalar checks for Theorem 1.3 at orders two through six.

Run the main and additional verifiers to check the underlying flag identities
and their stated residuals. This script checks the allowed perturbations,
the sampling loss at order three and the common rounding argument.
"""
import json
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent / "Stars" / "Flag"


def data(name):
    return json.loads((ROOT / name).read_text(encoding="utf8"))


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def gap(q):
    return Q(1, 10**7 * (q*q + q + 1)**4)


def fano():
    c = data("q2/frames.json")
    # The coefficient of e-p is one. R_5 is an average, not a sum.
    D = c["scale"]**2
    a = max(map(abs, c["reg4"]))
    b = max(abs(x) for row in c["reg5"] for x in row)
    check(D == 10**16 and 1 + Q(a+b, D) < 8, "S5.1 degree terms")
    check(8*gap(2) < Q(39069450, 105*10**12), "S5.1 strict score")
    print("PASS q=2: degree error below the seven-point score gap")


def thirteen():
    c = data("q3/frame.json")
    # Each expectation before multiplication has absolute value <= Delta.
    weight = abs(c["objective"])
    for field in ("reg", "link_reg"):
        weight += sum(abs(row[-1]) for row in c[field])
    check(Q(weight, c["scale"]) < 475, "S4.2 degree terms")
    residual = Q(1889983459174067169190516843, 2303437500000000000000000000000000)
    check(475*gap(3) < Q(2, 10**9) < Q(8, 10**7) < residual, "S4.2 residual")
    target, loss = Q("0.000052"), Q("0.0021")
    lower = Q("0.0748")
    check(target < Q("0.0248")*loss and target < 14*Q("0.00193")**2, "(6.5)")
    check((1-loss)/13-Q("0.00193") > lower, "class sizes")
    check(lower-loss == Q("0.0727"), "active weight")
    check(target/(6*(lower-loss)**3) < Q("0.023"), "missing template triples")
    # Write Section 6.2 in terms of the inactive weight itself.
    w, p = 1-loss, Q(9, 14)
    check(2/w**2 < Q("2.01") and 169*Q("2.01") < 340, "inactive weight")
    check(p-Q("2.01")*loss-Q(2, 10**8) > Q("0.637"), "link density")
    check(340 < 10830*Q("0.0315"), "coloring loss")
    check(2*lower**2*(9-Q("1.58"))-2*target/Q("0.0315") > Q("0.078"), "recoloring")
    c = data("q3/cert3.json")
    check(Q(c["variance"], c["scale"]) == Q("0.00000005788232"), "balance term")
    print("PASS q=3: frame error, active representatives and balance coefficient")


def rounding(q):
    folder = "q6" if q == 6 else "q45"
    cert = data(f"{folder}/cert{q}.json")
    check(cert["q"] == q, "certificate order")
    delta = Q(cert["gap"], cert["scale"])
    gamma = Q(cert["variance"], cert["scale"])
    m = q*q + q + 1
    rho, p, c = Q(1, m), Q(q*q, m+1), Q(q, q+1)
    R = Q({4: 79, 5: 52, 6: 37}[q], 1000)
    k = 12 if q == 4 else 0
    eta = 2*p*rho**2 + (Q(8, 5)-p)*R**2
    beta = 2*R/((1-R)*(c+p))
    epsilon, tau = Q(1, 10**6), Q(61, 200)
    check(max(c*(1-R)**2 + 2*tau*R, 2*tau) < p-epsilon, "center bound")
    check(0 < delta < 1-k*eta and 0 <= gamma and beta < 1, "defect coefficients")
    factor = (1+2*k+gamma*beta/2)/delta
    if q == 6:
        check(gap(6) < epsilon and gamma < Q(".052") and beta/2 < Q(".023"), "order six")
        check(factor <= 43, "defect factor at order six")
        numerator = 87*epsilon
    else:
        check(delta > Q(1, 2000) and gamma < Q(".01"), "marked coefficients")
        check(factor <= 52000 and 52000*gap(q) < Q(4, 10**8), "defect factor")
        check((2*52000+1)*gap(q) < epsilon, "class imbalance")
        numerator = epsilon
    check(numerator/((c+p)*(1-R)) < 54*epsilon, "weighted deviation")
    check(108*epsilon/rho < Q(".0047") < rho, "number of surviving classes")
    radius = Q(".0026")
    check(54*epsilon/(rho-Q(".00235")) < radius, "rounded distance")
    check(43*epsilon+p*radius**2 < 49*epsilon, "two-class error")
    check((2*rho/(2*rho-radius))**3 < Q("1.19"), "change of weights")
    loss = epsilon+(3*radius**2+radius**3)/2+Q("1.19")*49*epsilon
    check(loss < 70*epsilon < 6*rho**3, "rounding loss")
    check(p*(1-rho**2) == 6*rho**3*(m*(m-1)*q*q//6), "target edge count")
    print(f"PASS q={q}: rounding loss smaller than one edge on {m} representatives")


if __name__ == "__main__":
    fano()
    thirteen()
    for order in (4, 5, 6):
        rounding(order)
    print("All small-order checks for Theorem 1.3 passed.")
