"""Generate candidate breakpoints. All use of rounded Newton iterates ends in this file."""
from decimal import Decimal, getcontext
import json


def main():
    getcontext().prec = 100
    n = 44
    rho = (Decimal(3).sqrt()-1)/2
    reward = rho*(1-rho)**2
    c, b = reward/(1-rho**3), reward/(1-rho**4)
    x = [Decimal(".305")*rho**i for i in range(n)]
    for _ in range(30):
        grad, diag, cross = [Decimal(0)]*n, [Decimal(0)]*n, []
        z = x[0]
        grad[0] = z*(1-2*z)*(1-4*z)
        diag[0] = 1-12*z+24*z*z
        z = x[-1]
        grad[-1] = 3*c*z*z-4*b*z**3
        diag[-1] = 6*c*z-12*b*z*z
        for i, (v,u) in enumerate(zip(x, x[1:])):
            # q(u,v) = u(1-v)(v-u)^2
            grad[i] += u*(v-u)*(2-3*v+u)
            grad[i+1] += (1-v)*(v-u)*(v-3*u)
            diag[i] += u*(2-6*v+4*u)
            diag[i+1] += (1-v)*(6*u-4*v)
            cross.append((1-v)*(2*v-4*u)-(v-u)*(v-3*u))
        # Symmetric tridiagonal Newton system.
        for i in range(1, n):
            m = cross[i-1]/diag[i-1]
            diag[i] -= m*cross[i-1]
            grad[i] -= m*grad[i-1]
        delta = [Decimal(0)]*n
        delta[-1] = grad[-1]/diag[-1]
        for i in reversed(range(n-1)):
            delta[i] = (grad[i]-cross[i]*delta[i+1])/diag[i]
        x = [a-d for a,d in zip(x, delta)]
        if max(abs(d) for d in delta) < Decimal("1e-85"):
            break
    else:
        raise RuntimeError("Newton iteration did not converge")
    print(json.dumps([format(a, ".72f") for a in x], indent=2))


if __name__ == "__main__":
    main()
