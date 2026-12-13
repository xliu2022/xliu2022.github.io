"""Verify the k=2 global and local uniqueness inequalities with integer endpoints."""
import json
from fractions import Fraction
from intervals import B, C, M, SCALE, Interval, box, cells, dphi, rho, value_bounds


def require(condition, message):
    if not condition:
        raise ValueError(message)


def grid_localization(m=4000):
    # No optimization or pruning in either exhaustive maximization.
    half = m//2
    dp = [0]*(half+1)
    for j in range(1, half+1):
        dp[j] = max(dp[i]+i*(m-j)*(j-i)**2 for i in range(j))
    outside = (0, 0, 0)
    winner = (0, 0, 0)
    for i in range(half+1):
        for j in range(i, half+1):
            score = dp[i]+dp[j]+i*j*(m-i-j)**2
            if score > winner[0]:
                winner = (score, i, j)
            if (100*i <= 30*m or 100*j >= 31*m) and score > outside[0]:
                outside = (score, i, j)
    gap = Fraction(winner[0]-outside[0], m**4)-Fraction(2*m+1, 2*m**3)
    require(gap > 0, "grid does not exclude maximizers outside the square")
    return dict(grid=m, best=winner, best_outside=outside, guaranteed_gap_in_score=str(gap))


def derivatives(y, t):
    val, slope = value_bounds(y*t)
    curvature = Interval(0, M.hi)
    qt = 3*t**2*val + y*t**3*slope + (1-y)*dphi(t)
    qtt = 6*t*val + 6*y*t**2*slope + y**2*t**3*curvature + (1-y)*(6*t-4)
    qyt = 4*t**3*slope + y*t**4*curvature - dphi(t)
    return qt, qtt, qyt


def tail_checks():
    ys = list(cells("0", ".34", 34))
    curvature_max = -SCALE
    mixed_max = 0
    next_curvature_max = 0
    endpoint_margin = SCALE
    for y in ys:
        endpoint_margin = min(endpoint_margin, derivatives(y, box(".35"))[0].lo,
                              -derivatives(y, box(".395"))[0].hi)
        for t in cells(".32", ".43", 22):
            curvature_max = max(curvature_max, derivatives(y, t)[1].hi)
        for t in cells(".35", ".395", 18):
            _, qtt, qyt = derivatives(y, t)
            mixed_max = max(mixed_max, qyt.abs_upper().hi)
            next_curvature_max = max(next_curvature_max, (t**5*M + qyt**2/(-qtt)).hi)
    require(curvature_max < box("-.5").lo, "not strictly concave across the ratio window")
    require(endpoint_margin > 0, "missing interior maximum")
    require(mixed_max < box(".2").lo and next_curvature_max < M.lo, "curvature not preserved")
    require(box(".35").hi < rho.lo and rho.hi < box(".395").lo, "tail limit ratio")
    # The residual divided by (1-t) is bounded below by a polynomial affine in y.
    exterior_min = SCALE
    for left, right in (("0", ".32"), (".43", "1")):
        for t in cells(left, right, 2048):
            for y in (box(0), box(".34")):
                residual = C*(1+t+t**2) - y*B*(1+t+t**2+t**3) - (1-y)*t*(1-t)
                exterior_min = min(exterior_min, residual.lo)
    require(exterior_min > 0, "another ratio might attain the maximum")
    require((3*C-4*B*box(".34")).lo > 0, "positive prefix derivative")
    return {"Qtt_upper": str(Fraction(curvature_max, SCALE)),
            "Qt_endpoint_margin": str(Fraction(endpoint_margin, SCALE)),
            "absolute_Qyt_upper": str(Fraction(mixed_max, SCALE)),
            "updated_second_derivative_upper": str(Fraction(next_curvature_max, SCALE)),
            "exterior_residual_lower": str(Fraction(exterior_min, SCALE))}


def centre_curvature():
    upper = -SCALE
    bins = list(cells(".30", ".31", 32))
    for x in bins:
        val, slope = value_bounds(x)
        fxx = 6*x*val + 6*x**2*slope + x**3*Interval(0, M.hi)
        for v in bins:
            h = 1-x-v
            gxx = fxx - 4*v*h + 2*x*v
            gxv = h**2 - 2*(x+v)*h + 2*x*v
            upper = max(upper, gxx.hi+gxv.abs_upper().hi)
    require(upper < box("-.01").lo, "Hessian row bound failed")
    return str(Fraction(upper, SCALE))


if __name__ == "__main__":
    print(json.dumps({"global": grid_localization(), "tail": tail_checks(),
                      "centre_hessian_row_upper": centre_curvature()}, indent=2))
