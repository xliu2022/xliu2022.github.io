"""Certify the true infinite sequence using a posteriori Bellman derivative bounds."""
import json
from pathlib import Path
from intervals import Interval, box, dphi, phi, rho, value_bounds


def certified_layers(trials):
    z = [box(t) for t in trials]
    if not (box(".30").lo < z[0].lo <= z[0].hi < box(".31").hi and z[-1].lo > 0):
        raise ValueError("trial centre or last endpoint outside its domain")
    v, dv = value_bounds(z[-1])
    deviations = []
    for y, s in reversed(list(zip(z, z[1:]))):
        t = s/y
        if t.lo < box(".35").hi or t.hi > box(".395").lo:
            raise ValueError("trial ratio outside the derivative window")
        q = t**3*v + (1-y)*phi(t)
        qt = 3*t**2*v + y*t**3*dv + (1-y)*dphi(t)
        qy = t**4*dv - phi(t)
        # Q_tt <= -1/2 bounds the maximizing ratio and its improvement in value.
        miss = 2*qt.abs_upper()
        deviations.append(miss)
        v = Interval(q.lo, (q+qt**2).hi)
        err = (box(".2")*miss).hi
        dv = qy + Interval(-err, err)
    y = z[0]
    h = 3*y**2*v + y**3*dv + y*(1-2*y)*(1-4*y)
    centre_error = 100*h.abs_upper()
    g = 2*y**3*v + y**2*(1-2*y)**2
    # For g(x)=G(x,x), g'=2h and g'' <= -2/100 everywhere on J.
    density = 12*Interval(g.lo, (g+100*h**2).hi)
    if centre_error.hi >= box("1e-35").lo:
        raise ValueError("centre not enclosed to requested precision")
    errors = [centre_error]
    for y, miss in zip(z, reversed(deviations)):
        # y -> y*r(y) is Lipschitz with constant at most .395 + .34*(.2/.5).
        errors.append(box(".531")*errors[-1]+y*miss)
    ends = [y+Interval(-e.hi, e.hi) for y,e in zip(z, errors)]
    widths = [1-2*ends[0]] + [a-b for a,b in zip(ends,ends[1:])]
    digits = 32
    shown = 10
    for interval in [density, *widths[:shown], *ends[:shown]]:
        if interval.hi-interval.lo >= box("1e-33").lo:
            raise ValueError("one of the reported intervals is too wide")
    return {"density": density.decimal_bounds(digits),
            "tail_ratio_limit": rho.decimal_bounds(digits),
            "left_endpoints": [v.decimal_bounds(digits) for v in ends[:shown]],
            "central_then_individual_layers_on_each_side": [v.decimal_bounds(digits) for v in widths[:shown]]}


if __name__ == "__main__":
    trials = json.loads(Path(__file__).with_name("candidates.json").read_text())
    print(json.dumps(certified_layers(trials), indent=2))
