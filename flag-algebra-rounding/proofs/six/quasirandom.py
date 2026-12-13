"""Compute and check the two-part model parameters in their real number fields."""
from itertools import product
from sage.all import QQ, PolynomialRing

from structure import floor_decimal
from models import parameters


def check_split(case):
    field, real_root, _, _, b = parameters(case)
    a = field.gen()
    ring = PolynomialRing(QQ, 'x')
    real = lambda v: ring(v.list())(real_root)
    masses = [b, 1-b]
    edge = [[1, a], [a, 0]]
    degrees = [sum(m*w for m,w in zip(masses, row)) for row in edge]
    d_c, d_i = degrees
    assert 0 < real(d_i) < real(d_c) < 1
    selector = [(d-d_i)/(d_c-d_i) for d in degrees]
    assert selector == [1, 0]
    assert sum(m*t**2*(1-t)**2 for m,t in zip(masses, selector)) == 0

    # Average the four-vertex centered cycle over all sixteen assignments.
    cycle = field.zero()
    for i,j,k,l in product(range(2), repeat=4):
        weight = masses[i]*masses[j]*masses[k]*masses[l]
        weight *= selector[i]*selector[j]*(1-selector[k])*(1-selector[l])
        cycle += weight*(edge[i][k]-a)*(edge[i][l]-a)*(edge[j][k]-a)*(edge[j][l]-a)
    assert cycle == 0
    print('Split', case, 'clique fraction', float(real(b)), 'cross density', float(real(a)), flush=True)
    return dict(clique_fraction_floor=floor_decimal(real(b)), cross_density_floor=floor_decimal(real(a)),
                clique_degree_floor=floor_decimal(real(d_c)), independent_degree_floor=floor_decimal(real(d_i)),
                exact_selector_moment_zero=True, exact_centered_cross_cycle_zero=True)
