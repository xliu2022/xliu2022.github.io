"""Find all labelled minimizing part-size vectors in the large-order theorem."""
import argparse
from itertools import product
from math import comb


def weight_floor(n, high):
    """Return floor(n*a) or floor(n*b) by an integer comparison with cuberoot(2)."""
    lo, hi = 0, n // 4 + 1
    while hi - lo > 1:
        k = (lo + hi) // 2
        left, right = (n - 4*k)**3, (4*k)**3
        fits = left >= 2*right if high else 2*left >= right
        if fits:
            lo = k
        else:
            hi = k
    return lo


def candidate_range(n, high):
    center = weight_floor(n, high)
    return range(max(0, center - 9), min(n, center + 9) + 1)


def path_table(high, low, choose4):
    """Minimize the two low-part contributions given their sum and high endpoints."""
    tables = {}
    for left, right in product(high, repeat=2):
        by_sum = {}
        for x, y in product(low, repeat=2):
            cost = (choose4[left+x] + choose4[x+y] + choose4[y+right]
                    - choose4[x] - choose4[y])
            total = x+y
            if total not in by_sum or cost < by_sum[total][0]:
                by_sum[total] = (cost, [(x, y)])
            elif cost == by_sum[total][0]:
                by_sum[total][1].append((x,y))
        tables[left, right] = by_sum
    return tables


def optimal_sizes(n):
    if n < 1:
        raise ValueError("n must be positive")
    high = candidate_range(n, True)
    low = candidate_range(n, False)
    sizes = set(high) | set(low)
    sums = {i+j for i, j in product(sizes, repeat=2)}
    choose4 = {k: comb(k, 4) for k in sizes | sums}
    paths = path_table(high, low, choose4)
    best = None
    vectors = []
    for h1, h2, h5, h6 in product(high, repeat=4):
        low_total = n - h1 - h2 - h5 - h6
        if not 4*low.start <= low_total <= 4*(low.stop-1):
            continue
        fixed = (choose4[h1+h2] + choose4[h2+h6] + choose4[h6+h5] + choose4[h5+h1]
                 - 2*(choose4[h1] + choose4[h2] + choose4[h5] + choose4[h6]))
        first, second = paths[h2,h5], paths[h6,h1]
        for total, (left_cost, left_pairs) in first.items():
            pair = second.get(low_total-total)
            if pair is None:
                continue
            right_cost, right_pairs = pair
            score = fixed + left_cost + right_cost
            if best is not None and score > best:
                continue
            if score != best:
                best, vectors = score, []
            for (m3,m4), (m7,m8) in product(left_pairs, right_pairs):
                vectors.append((h1,h2,m3,m4,h5,h6,m7,m8))
    return best, sorted(vectors)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n', type=int, help='number of vertices')
    args = parser.parse_args()
    count, solutions = optimal_sizes(args.n)
    print(f'Minimum over the candidate box: {count}')
    print(f'Labelled optimal part-size vectors: {len(solutions)}')
    for v in solutions:
        print(*v)
