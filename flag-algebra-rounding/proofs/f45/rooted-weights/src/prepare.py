"""Build the line-intersection graph and export the checked upstream orbit data."""
from itertools import combinations
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]


def template():
    vertices = [('a', i) for i in range(6)] + [('b', i) for i in range(6)]
    vertices += [('c', i, j) for i, j in combinations(range(6), 2)]

    def adjacent(x, y):
        if x[0] > y[0]:
            return adjacent(y, x)
        if x[0] == y[0]:
            return x[0] == 'c' and set(x[1:]).isdisjoint(y[1:])
        if y[0] == 'c':
            return x[1] in y[1:]
        return x[1] != y[1]

    return [[int(adjacent(x, y)) for y in vertices] for x in vertices]


def prepare(dest):
    data = json.loads((ROOT/'vendor/certs/D_full_WE6_exact_cert.json').read_text())
    with Path(dest).open('w') as f:
        print(27, file=f)
        for row in template():
            print(''.join(map(str, row)), file=f)
        print(len(data['generators']), len(data['orbits']), file=f)
        for generator in data['generators']:
            print(*generator, file=f)
        for mask, weight, size in data['orbits']:
            print(mask, weight, size, file=f)


if __name__ == '__main__':
    prepare(sys.argv[1])
