"""Exact verification of the H9 density and stability certificate (Python 3.10+, C++17)."""
import argparse
from array import array
import gzip
from itertools import combinations, permutations, product
import json
from math import comb
import os
from pathlib import Path
import shlex
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
H = [tuple(int(a) - 1 for a in edge)
     for edge in "123 124 134 125 135 245 236 346 356 456".split()]
J = {tuple(sorted(0 if i == 5 else i for i in edge)) for edge in H}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def triples(n):
    return [(a, b, c) for c in range(n) for b in range(c) for a in range(b)]


def bit(edge):
    a, b, c = sorted(edge)
    return 1 << (comb(c, 3) + comb(b, 2) + a)


def gram(block, n):
    E, B = block["E"], block["B"]
    d = len(B)
    require(len(E) == n and 0 < d <= n and all(len(r) == d for r in B + E), "bad dimensions")
    require(all(type(x) is int for r in B + E for x in r), "nonintegral factor")
    require(all(B[i][j] == B[j][i] for i in range(d) for j in range(i)), "asymmetric B")
    A = [r[:] for r in B]
    prev = 1
    for k in range(d):
        pivot = A[k][k]
        require(pivot > 0, "nonpositive leading principal minor")
        for i in range(k+1, d):
            for j in range(i, d):
                q, rem = divmod(A[i][j]*pivot - A[i][k]*A[k][j], prev)
                require(rem == 0, "inexact Bareiss division")
                A[i][j] = A[j][i] = q
        prev = pivot
    terms = [[(j, x) for j, x in enumerate(row) if x] for row in E]
    left = [[sum(x*B[i][j] for i,x in row) for j in range(d)] for row in terms]
    return [[sum(row[i]*x for i,x in col) for col in terms] for row in left]


def type_map(edges, orders):
    """Index the least mask in each orbit, using ascending order of those masks."""
    maps = [[edges.index(tuple(sorted(p[i] for i in e))) for e in edges] for p in orders]
    least = [min(sum(((h >> source) & 1) << i for i, source in enumerate(mapping))
                 for mapping in maps) for h in range(1 << len(edges))]
    ranking = {m: i for i, m in enumerate(sorted(set(least)))}
    return [ranking[m] for m in least]


def five_tables():
    edges = triples(5)
    three = [(0,1,3),(0,2,3),(1,2,3),(0,1,4),(0,2,4),(1,2,4),(0,3,4),(1,3,4),(2,3,4)]
    f3 = type_map(three, [p+q for p in permutations(range(3)) for q in permutations((3,4))])
    f5 = type_map(edges, permutations(range(5)))
    rooted = type_map(edges, [(0,)+p for p in permutations(range(1,5))])
    marked = []
    for h in range(1024):
        for mark in range(5):
            p = [mark]+[i for i in range(5) if i != mark]
            new = sum(int(bool(h & bit(p[i] for i in e))) << j for j,e in enumerate(edges))
            marked.append(rooted[new])
    require((max(f3)+1,max(f5)+1,max(marked)+1) == (74,34,90), "incorrect rooted type counts")
    return f3, f5, marked


def orbit_tables():
    orders = list(permutations(range(6)))
    rows = [[bit(p[i] for i in e) for p in orders] for e in triples(6)]
    pieces = []
    for k in range(0,20,5):
        table = [[0]*720]
        for x in range(1,32):
            b = x & -x
            table.append([u | v for u,v in zip(table[x-b],rows[k+b.bit_length()-1])])
        pieces.append(table)
    return pieces


def six_catalogue(matrices, w, D):
    tables = orbit_tables()
    hmask, jmask = (sum(bit(e) for e in pat) for pat in (H,J))
    require(len(J) == 7, "unexpected quotient")
    seen = bytearray(1<<20)
    # A nonnegative entry encodes both the representative and a permutation from it.
    transport = array('i', [-1]) * (1<<20)
    require(transport.itemsize == 4, "32-bit native ints required")
    first, second = matrices[0,0], matrices[2,0]
    four = [matrices.get((4,i)) for i in range(16)]
    rows = []
    free = classes = 0
    for h in range(1<<20):
        if seen[h]:
            continue
        coords = [p[(h>>(5*i))&31] for i,p in enumerate(tables)]
        orbit = [a|b|c|d for a,b,c,d in zip(*coords)]
        for x in orbit:
            seen[x] = 1
        classes += 1
        if any(x & hmask == hmask for x in orbit):
            continue
        free += 1
        if any(x & jmask == jmask for x in orbit):
            continue
        square = degree = 0
        for pi,x in enumerate(orbit):
            transport[x] = len(rows)*720+pi
            root = x & 15
            square += first[x & 1][x >> 19]
            l = (root & 3).bit_count() + 3*((root>>2)&1) + 6*(root>>3)
            r = ((x>>4)&1)+((x>>10)&1)+3*((x>>16)&1)+6*((x>>17)&1)
            square += second[l][r]
            if four[root] is not None:
                square += four[root][(x>>4)&63][(x>>10)&63]
            degree += w[(root&7).bit_count()+4*(root>>3)]*(9*((x>>16)&1)-5)
        slack = (7200-648*h.bit_count())*D-18*square-2*degree
        rows.append((h,slack))
    require((classes,free,len(rows)) == (2136,1930,1527) and all(seen), "incomplete six-host catalogue")
    return rows,transport


def lower_bound():
    def edge(p, triple):
        a,b,c = sorted(p[i] for i in triple)
        return (len({a,b,c}) == 3 or (a == b and c == (a+1)%3)
                or (b == c and a == (b+1)%3))
    copies = sum(all(edge(p,tr) for tr in H) for p in product(range(3),repeat=6))
    cnt = sum(edge(p,(0,1,2)) for p in product(range(3),repeat=3))
    require(copies == 0 and cnt == 15, "three-part construction failed")


def prepare(tmp, certificate):
    c = json.loads(gzip.decompress(certificate.read_bytes()))
    D = c['denominator']
    w6,w7 = c['degree_weights_6'],c['degree_weights_7']
    require(c['version'] == 1 and type(D) is int and D > 0, "bad denominator")
    require(len(w6)==8 and len(w7)==90 and all(type(x) is int and x>=0 for x in w6+w7),
            "bad degree weights")
    G6 = {(b['t'],b['root']):gram(b,{0:2,2:12,4:64}[b['t']]) for b in c['six']}
    G7 = {(b['t'],b['root']):gram(b,{1:8,3:74,5:11}[b['t']]) for b in c['seven']}
    require(len(c['six']) == 7 and set(G6) == {(0,0),(2,0),*((4,i) for i in (0,1,3,7,15))}, "six blocks")
    keys = [(1,0),(3,0),(3,1)]+[(5,i) for i in range(34)]
    require(len(c['seven'])==37 and set(G7)==set(keys), "seven blocks")
    rows,transport = six_catalogue(G6,w6,D)
    with (tmp/'permutations.bin').open('wb') as dst:
        transport.tofile(dst)
    # Bound the sum of absolute values of all terms before using signed 128-bit arithmetic.
    maxima = [max(abs(x) for (size,_),g in G7.items() if size==t for row in g for x in row)
              for t in (1,3,5)]
    bound = 7*max(abs(v) for _,v in rows)+90720*sum(maxima)+105*96*5*max(w7)
    require(bound < (1<<126), "128-bit accumulation bound exceeded")
    with (tmp/'input.txt').open('w') as dst:
        print(len(rows),file=dst)
        for h,s in rows:
            print(h,s,file=dst)
        for table in five_tables():
            print(*table,file=dst)
        for key in keys:
            for row in G7[key]:
                print(*row,file=dst)
        print(*w7,file=dst)
    return D,bound


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=min(32,os.cpu_count() or 1))
    p.add_argument('--certificate',type=Path,default=HERE/'certificate.json.gz',
                   help='verify another compressed certificate in the same format')
    p.add_argument('--all-anchors',action='store_true',help='also visit repeated rootings and labellings')
    args = p.parse_args()
    require(args.workers > 0, "positive worker count required")
    lower_bound()
    with TemporaryDirectory(prefix='h9-cert-') as name:
        tmp = Path(name)
        D,bound = prepare(tmp,args.certificate)
        exe = tmp/'seven'
        subprocess.run([*shlex.split(os.environ.get('CXX','g++')),'-O3','-march=native','-std=c++17',
                        '-fopenmp',str(HERE/'verify_seven.cpp'),'-o',str(exe)],check=True)
        cmd = [str(exe),str(tmp/'input.txt'),str(tmp/'permutations.bin')]
        if args.all_anchors:
            cmd.append('--all-anchors')
        result = subprocess.run(cmd,env={**os.environ,'OMP_NUM_THREADS':str(args.workers)},
                                text=True,capture_output=True)
        if result.returncode:
            raise RuntimeError(result.stderr or result.stdout or "seven-host check failed")
        report = json.loads(result.stdout)
    if not args.all_anchors:
        require((report['hosts'],report['tight'],report['with_K4']) == (2851342,25,1630215),
                "unexpected seven-host totals")
    require(report['negative'] == report['tight_with_K4'] == 0 and report['minimum_positive'] > 0,
            "density or stability inequality failed")
    require(200*report['minimum_with_K4'] > 90720*D, "tetrahedron slack does not exceed 1/200")
    report.update(problem='HT-BT-H9',lower='5/9',upper='5/9',slack_denominator=90720*D,
                  absolute_accumulator_bound=bound,six_hosts=1527,psd_blocks=44)
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    main()
