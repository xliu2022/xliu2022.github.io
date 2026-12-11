"""Verify the six-point rational certificate using only the Python standard library.

Positions in each bit mask are the lexicographic pairs, followed by the
lexicographic triples. In a rooted flag its first r vertices are the roots,
in order. Gram entries run through the upper triangle, row by row.
"""

import argparse
import csv
import gzip
import itertools
import json
import math
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path


def check(test, message):
    if not test:
        raise ValueError(message)


@lru_cache(None)
def positions(n):
    edges = [e for size in (2,3) for e in itertools.combinations(range(n),size)]
    return {e:i for i,e in enumerate(edges)}


def pack_toolbox_flag(data):
    n, roots, rel = data
    order = list(roots) + [v for v in range(n) if v not in roots]
    bits = positions(n)
    return sum(1 << bits[tuple(sorted(order.index(v) for v in edge))]
               for _, edges in rel for edge in edges)


def export_certificate(source, destination):
    """Export just the mathematical data from a local Toolbox result."""
    factors = source["factor flags"]
    check(len(factors) == 3 and [len(x) for x in factors] == [16,16,5], "Unexpected assumptions")
    weights = source["e vector"]
    check(len(weights) >= 37 and all(w >= 0 for w in weights[:37]), "Invalid multipliers")
    shadow = Counter()
    index = 0
    for sign, group in zip((1,-1),factors[:2]):
        for flag in group:
            shadow[pack_toolbox_flag(flag)] += sign * weights[index]
            index += 1
    blocks=[]
    for ((k,t), flags), gram in zip(source["typed flags"].items(),source["X matrices"]):
        blocks.append({"roots": t[0], "size": k, "flags":list(map(pack_toolbox_flag,flags)),
                       "gram":[str(q) for q in gram]})
    cert={"version":1, "order":6, "x":"21/25", "y":"3/25",
          "hosts":list(map(pack_toolbox_flag,source["base flags"])),
          "shadow":[[f,str(q)] for f,q in sorted(shadow.items())],
          "edge":[[pack_toolbox_flag(f),str(q)] for f,q in zip(factors[2],weights[32:37])],
          "blocks":blocks}
    encoded=json.dumps(cert,separators=(",",":")).encode()
    Path(destination).write_bytes(gzip.compress(encoded, mtime=0))


class Projection:
    """Byte lookup for relabelling the induced structure on the given tuple."""

    def __init__(self, n, labels):
        pos=positions(n)
        mapping={pos[tuple(sorted(labels[i] for i in e))]:1<<j
                 for e,j in positions(len(labels)).items()}
        self.tables=[]
        for start in range(0,len(pos),8):
            table=[0]*256
            for i in range(1,256):
                bit=i & -i
                table[i]=table[i^bit] | mapping.get(start+bit.bit_length()-1,0)
            self.tables.append(table)

    def __call__(self, code):
        value=0
        for t in self.tables:
            value |= t[code & 255]
            code >>= 8
        return value


@lru_cache(None)
def relabellings(n, r=0):
    roots=tuple(range(r))
    return [Projection(n,roots+free) for free in itertools.permutations(range(r,n))]


def check_psd(m):
    """Exact fraction-free symmetric elimination, including singular matrices."""
    a=[row[:] for row in m]
    previous=1
    rank=0
    for k,row in enumerate(a):
        pivot=row[k]
        check(pivot >= 0,"A Gram matrix has a negative pivot")
        if pivot==0:
            check(not any(row[k+1:]),"A zero Gram pivot has a nonzero off-diagonal")
            continue
        rank+=1
        for i in range(k+1,len(a)):
            for j in range(i,len(a)):
                q,remainder=divmod(pivot*a[i][j]-row[i]*row[j],previous)
                check(remainder==0,"Fraction-free elimination failed")
                a[i][j]=q
        previous=pivot
    return rank


def fill(mapping, key, value):
    check(mapping.setdefault(key,value)==value,"Two different flags have the same labelled representative")


def check_all_labelled(owners):
    """Directly enumerate all shadows and all legal sets of their triangles."""
    pairs=list(itertools.combinations(range(6),2))
    triples=list(itertools.combinations(range(6),3))
    pair_bit={p:1<<i for i,p in enumerate(pairs)}
    req=[sum(pair_bit[p] for p in itertools.combinations(t,2)) for t in triples]
    conflicts=[[] for t in triples]
    for i,t in enumerate(triples):
        for j,u in enumerate(triples[:i]):
            diff=tuple(sorted(set(u)^set(t)))
            if len(diff)==2:
                conflicts[i].append((j,pair_bit[diff]))
    total=0
    for graph in range(1<<15):
        legal=[i for i,edges in enumerate(req) if graph & edges == edges]
        choices=[0]
        for i in legal:
            forbidden=sum(1<<j for j,pair in conflicts[i] if graph & pair)
            choices += [h | (1<<i) for h in choices if not (h & forbidden)]
        for h in choices:
            check((graph | (h<<15)) in owners,"Missing admissible labelled host")
        total+=len(choices)
    check(total==len(owners),"A listed host violates the shadow or cancellation rule")
    return total


def check_fano(owners, tight):
    lines={(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)}
    check(len({p for t in lines for p in itertools.combinations(t,2)})==21,"Invalid Fano plane")
    total=shadow=edges=0
    masses=Counter()
    for parts in itertools.combinations_with_replacement(range(7),6):
        counts=Counter(parts)
        weight=720//math.prod(math.factorial(v) for v in counts.values()) * 2**sum(counts[i] for i in (0,1,2))
        mask=0
        for e,bit in positions(6).items():
            image=tuple(parts[i] for i in e)
            if (len(e)==2 and image[0]!=image[1]) or (len(e)==3 and image in lines):
                mask |= 1<<bit
        total+=weight
        shadow+=weight*(mask & 32767).bit_count()
        edges+=weight*(mask >> 15).bit_count()
        masses[owners[mask]] += weight
    check(total==10**6 and Fraction(shadow,15*total)==Fraction(21,25)
          and Fraction(edges,20*total)==Fraction(3,25),"Incorrect Fano densities")
    check(masses.keys() <= tight,"A positive-weight Fano host has strict slack")
    return {host: Fraction(weight, total) for host, weight in masses.items()}


def write_tight_types(path, hosts, tight, masses):
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow(["host_index", "shadow_pairs", "hyperedges", "fano_probability"])
        for i in sorted(tight):
            edges = [e for e, bit in positions(6).items() if hosts[i] & (1 << bit)]
            labels = ["".join(str(v + 1) for v in e) for e in edges]
            writer.writerow([i, " ".join(e for e in labels if len(e) == 2),
                             " ".join(e for e in labels if len(e) == 3), str(masses.get(i, 0))])


def verify(cert, tight_csv=None):
    check((cert["version"],cert["order"],cert["x"],cert["y"])==(1,6,"21/25","3/25"),
          "Unexpected problem")
    shadow=[(g,Fraction(q)) for g,q in cert["shadow"]]
    edge=[(g,Fraction(q)) for g,q in cert["edge"]]
    check(all(q>=0 for g,q in edge),"Negative coefficient of (e-3/25)F")
    grams=[[Fraction(q) for q in b["gram"]] for b in cert["blocks"]]
    denom=math.lcm(*(q.denominator for row in grams for q in row),
                   *(q.denominator for _,q in shadow+edge))
    def integer(q):
        return q.numerator*(denom//q.denominator)
    def multiplier_map(n, pairs):
        mp={}
        for code,q in pairs:
            for perm in relabellings(n):
                fill(mp,perm(code),integer(q))
        return mp
    shadow=multiplier_map(4,shadow)
    edge=multiplier_map(3,edge)
    lookup={}
    matrices=[]
    ranks=[]
    for b,coeffs in zip(cert["blocks"],grams):
        k,r=b["size"],b["roots"]
        check(0<=r<k and 2*k-r==6,"Invalid flag size")
        mp=lookup.setdefault(r,{})
        d=len(b["flags"])
        check(len(coeffs)==d*(d+1)//2,"Invalid Gram matrix dimension")
        m=[[0]*d for _ in range(d)]
        it=iter(coeffs)
        for i,code in enumerate(b["flags"]):
            for remap in relabellings(k,r):
                fill(mp,remap(code),(len(matrices),i))
            for j in range(i,d):
                m[j][i]=m[i][j]=integer(next(it))
        ranks.append(check_psd(m))
        matrices.append(m)
    hosts=cert["hosts"]
    check(len(hosts)==804,"Expected 804 unlabelled hosts")
    owners={}
    orbits=[]
    for i,g in enumerate(hosts):
        orbit={p(g) for p in relabellings(6)}
        for labelled in orbit:
            check(labelled not in owners,"Isomorphic host listed twice")
            owners[labelled]=i
        orbits.append(orbit)
    labelled_count=check_all_labelled(owners)
    print(f"Exhaustive labelled enumeration: {labelled_count} structures, {len(hosts)} isomorphism classes.",flush=True)
    print(f"Verified {len(matrices)} rational positive semidefinite blocks; ranks {ranks}.",flush=True)
    # Average over all six-vertex permutations. Averaging over each distinct
    # orbit element gives the same weights, by the orbit-stabilizer theorem.
    projections=[]
    for r,flag_index in lookup.items():
        k=(6+r)//2
        left=Projection(6,tuple(range(k)))
        right=Projection(6,tuple(range(r))+tuple(range(k,6)))
        projections.append((flag_index,left,right))
    rest4=Projection(6,(2,3,4,5))
    rest3=Projection(6,(3,4,5))
    triple_bit=1<<positions(6)[0,1,2]
    tight=set()
    max_excess=None
    for i,orbit in enumerate(orbits):
        excess=0
        for g in orbit:
            d_edge=25*bool(g & triple_bit)-3
            value=d_edge*(denom+edge[rest3(g)]) + (25*(g&1)-21)*shadow[rest4(g)]
            for flag_index,left,right in projections:
                l=flag_index.get(left(g))
                h=flag_index.get(right(g))
                if l is not None and h is not None and l[0]==h[0]:
                    value += 25*matrices[l[0]][l[1]][h[1]]
            excess+=value
        bound=Fraction(excess,25*denom*len(orbit))
        check(bound<=0,f"Positive excess at host {i}: {bound}")
        if bound==0:
            tight.add(i)
        if max_excess is None or bound>max_excess:
            max_excess=bound
    masses=check_fano(owners,tight)
    check(max_excess==0,"The rational maximum must be attained")
    print(f"Maximum host coefficient above 3/25: {max_excess}. Tight hosts: {len(tight)}; Fano support: {len(masses)}.")
    print("Fano shadow density 21/25, edge density 3/25. Verified exact upper and lower bounds 3/25.")
    if tight_csv is not None:
        write_tight_types(tight_csv, hosts, tight, masses)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate",type=Path)
    parser.add_argument("--tight-csv", type=Path, help="write zero-slack hosts with their exact Fano probabilities")
    args=parser.parse_args()
    with gzip.open(args.certificate,"rt") as f:
        verify(json.load(f), args.tight_csv)
