"""Independent checks of lattice evaluations and polarized Bernstein coefficients."""
from fractions import Fraction
from itertools import combinations
from math import ceil, prod
from pathlib import Path
import random
import struct
from root_polynomials import upper_sqrt


def check(case, eta_ppm, powers_file, prefix):
    rng = random.Random(260047)
    here = Path(__file__).parent
    eta = Fraction(eta_ppm, 10**6)
    radius = upper_sqrt(eta)
    cap = (1 + 10 * radius)**5 - 1
    profiles = []
    for line in (here / f'F{case}-root.tsv').read_text().splitlines():
        row = list(map(int, line.split()))
        n, k = row[:10], row[10:20]
        err = min(cap, 10 * upper_sqrt(eta * (sum(x*x for x in n) - Fraction(5, 2))) + cap - 50 * radius)
        e = ceil(10**6 * err)
        a, b = row[20:22]
        factors = [j for j in range(10) for _ in range(k[j])]
        nonedges = [j for j in range(10) for _ in range(n[j]-k[j])]
        profiles.append((factors, nonedges, a*(10**6+e), b*(10**6-e if b>0 else 10**6+e)))
    powers = []
    for line in Path(powers_file).read_text().splitlines():
        row = list(map(int,line.split()))
        powers.append(([j for j,n in enumerate(row[:10]) for _ in range(n)], row[-2:]))
    streams = {d: open(str(prefix)+str(d),'rb') for d in range(1,6)}
    def entry(d, point):
        index = 0
        for p in point:
            index = index*(d+1) + p
        streams[d].seek(16*index)
        return struct.unpack('=qq', streams[d].read(16))
    for d in streams:
        for _ in range(12):
            xy = [rng.randrange(d+1) for j in range(10)]
            direct = [0,0]
            for ones, zeros, a, b in profiles:
                w = prod(xy[j] for j in ones) * prod(d-xy[j] for j in zeros)
                direct[0] += a*w
                direct[1] += b*w
            assert tuple(direct) == entry(d,xy)
    for _ in range(36):
        order = rng.sample(range(10),10)
        widths = sorted(rng.randrange(11) for _ in range(5))
        pts = [[int(order.index(j)<w) for j in range(10)] for w in widths]
        evaluated = [0,0]
        for d in range(1,6):
            for subset in combinations(pts,d):
                v = entry(d,list(map(sum,zip(*subset))))
                for c in range(2):
                    evaluated[c] += (-1)**(5-d)*v[c]
        allowed = list(map(sum,zip(*pts)))
        counted = [0,0]
        for slots, coef in powers:
            choices = sorted([allowed[j] for j in slots]+[5]*(5-len(slots)))
            count = prod(max(0,size-used) for used,size in enumerate(choices))
            for c in range(2):
                counted[c] += count*coef[c]
        assert evaluated == counted
    for stream in streams.values():
        stream.close()
