"""Second arithmetic check. Specialize the unreduced polynomial identity at
sufficiently many integers, interpolate in the specified number field and test certified intervals.
The host records are read directly in their original triangular coordinate order.
"""
from fractions import Fraction
from math import lcm, prod

import numpy as np
from sage.all import QQ, ZZ, RealIntervalField, matrix


def eval_coefficients(coefficients, x):
    result = 0
    for c in reversed(coefficients):
        result = result*x + c
    return result


def integer_coefficients(strings, denominator):
    values = [Fraction(s)*denominator for s in strings]
    assert all(v.denominator == 1 for v in values)
    return [int(v) for v in values]


def array(m):
    return np.array([int(c) for c in m.list()], dtype=object).reshape(m.nrows(), m.ncols())


class Block:
    def __init__(self, basis, factor, reserve, updates, basis_den):
        self.n = basis['n']
        self.indices = basis['free']+basis['absent']
        self.pivot = basis['pivot']
        self.triangle = np.tril_indices(self.n)
        self.reserve, self.updates, self.den = reserve, updates, basis_den
        self.rows = [[integer_coefficients(v, basis_den) for v in row]
                     for row in basis['solve']]
        m = matrix(ZZ, factor)
        self.gram = m*m.transpose()+reserve*matrix.identity(ZZ, len(self.indices))

    def evaluate(self, x, update_den):
        n = len(self.indices)
        gram = self.gram*update_den
        for i, j, coefficients in self.updates:
            value = self.reserve*eval_coefficients(coefficients, x)
            gram[i, j] += value
            if i != j:
                gram[j, i] += value
        entries = np.zeros((self.n, self.n), dtype=object)
        entries[np.ix_(self.indices, self.indices)] = self.den**2*array(gram)
        if self.pivot:
            rows = matrix(ZZ, len(self.pivot), n)
            for i, row in enumerate(self.rows):
                for j, coefficients in enumerate(row):
                    rows[i, j] = eval_coefficients(coefficients, x)
            cross = rows*gram
            values = self.den*array(cross)
            entries[np.ix_(self.pivot, self.indices)] = values
            entries[np.ix_(self.indices, self.pivot)] = values.T
            entries[np.ix_(self.pivot, self.pivot)] = array(cross*rows.transpose())
        return entries[self.triangle]


def read_batches(file, host_count, case):
    # Use direct integer coordinate lookups, without the sparse-matrix reader.
    raw = np.memmap(file, dtype=np.uint32, mode='r')
    batches, targets = [], []
    pos = 0
    target_index = (62,63,66,72,73,74,75,77).index(case)
    for first in range(0, host_count, 256):
        start, data = [], []
        size = 0
        for _ in range(min(256, host_count-first)):
            n = int(raw[pos])
            assert n > 0
            targets.append(int(raw[pos+1+target_index]))
            data.append(raw[pos+9:pos+9+2*n].reshape(n, 2))
            start.append(size)
            size += n
            pos += 9 + 2*n
        batch = np.concatenate(data)
        batches.append((batch[:, 0], batch[:, 1], start))
    assert pos == len(raw)
    return batches, np.array(targets, dtype=object)


def check_interpolation(path, counts_file, bases, info, field, theta, host_count,
                        excluded=(), limit=QQ(1)/2):
    den = lcm(*(Fraction(v).denominator for b in bases for row in b['solve']
                for entry in row for v in entry))
    update_den = lcm(*(Fraction(v).denominator for row in info['corrections'] for v in row))
    target_den = lcm(*(Fraction(v).denominator for v in info['target']))
    target = integer_coefficients(info['target'], target_den)
    updates = [[] for b in bases]
    intervals = RealIntervalField(384)
    root_interval = intervals(theta)
    norm_bound = intervals(0)
    for (b, i, j), coeff in zip(info['coordinates'], info['corrections']):
        updates[b].append((i, j, integer_coefficients(coeff, update_den)))
        norm_bound += abs(eval_coefficients([intervals(QQ(v)) for v in coeff], root_interval))
    assert norm_bound.upper() < limit < 1
    scale = 1 << (2*info['bits'])
    U = 40320*scale*den**2*update_den
    assert U % 8 == 0
    constant, variable = {}, {}
    with np.load(path/'factors.npz', allow_pickle=False) as factors:
        for i, basis in enumerate(bases):
            if i in excluded:
                assert not updates[i]
                n = basis['n']
                constant[i] = np.zeros(n*(n+1)//2, dtype=object)
                continue
            reserve = 1 << (2*info['bits']+info['reserve_exponents'][i])
            block = Block(basis, factors[f'L{i}'], reserve, updates[i], den)
            if block.pivot or block.updates:
                variable[i] = block
            else:
                constant[i] = block.evaluate(0, update_den)

    # The two basis entries and a correction each have degree at most d-1.
    degree = field.degree()
    samples = 3*(degree-1)+1
    points = range(-(samples//2), samples-samples//2)
    z = field.gen()
    weights = [prod((z-y)/(x-y) for y in points if y != x) for x in points]
    wden = lcm(*(int(w.denominator()) for w in weights))
    numer = np.zeros((host_count, degree), dtype=object)
    batches, count = read_batches(counts_file, host_count, info['case'])
    for x, w in zip(points, weights):
        by_block = dict(constant)
        for i, b in variable.items():
            by_block[i] = b.evaluate(x, update_den)
        entry = np.concatenate([by_block[i] for i in range(len(bases))])
        traces = np.concatenate([np.add.reduceat(entry[col]*frequency, start)
                                 for col, frequency, start in batches])
        values = U*eval_coefficients(target, x) - target_den*((U//8)*count+traces)
        numer += values[:, None]*np.array([int(k*wden) for k in w.list()], dtype=object)
    denominator = U*target_den*wden
    zero = []
    for h, row in enumerate(numer):
        if all(c == 0 for c in row):
            zero.append(h)
        else:
            value = eval_coefficients(row, root_interval)/denominator
            assert value.lower() > 0
    assert zero == info['eq']
    return numer, denominator
