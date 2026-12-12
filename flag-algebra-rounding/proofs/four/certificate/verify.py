"""Verify the order-eight c_{4,4} certificate. Run with Sage's Python, without -O."""
import argparse
import gzip
import json
import math
import os
import shutil
import subprocess
import tempfile
from collections import defaultdict
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from pathlib import Path

import numpy as np
from sage.all import GF, QQ, ZZ, NumberField, PolynomialRing, identity_matrix, matrix
from sage.env import SAGE_LOCAL

HERE = Path(__file__).resolve().parent
DEN = math.factorial(8)
PREC = 88
SCALE = 1 << PREC
INVERSE_DEN = 1 << 40
ROOT_BITS = 240
ROOT_DEN = 1 << ROOT_BITS
ROOT1 = int(ZZ(2 * ROOT_DEN**3).nth_root(3, truncate_mode=True)[0])
ROOT2 = int(ZZ(4 * ROOT_DEN**3).nth_root(3, truncate_mode=True)[0])


def imatrix(a):
    return matrix(ZZ, a.tolist())


def as_array(a):
    return np.array([int(x) for x in a.list()], dtype=object).reshape(a.nrows(), a.ncols())


def decimal_bound(value, rounding):
    """Print an outward-rounded, twelve-significant-digit rational bound."""
    with localcontext() as context:
        context.prec = 12
        context.rounding = rounding
        endpoint = Decimal(value.numerator) / Decimal(value.denominator)
        return format(endpoint, '.11e')


def interval(a, den, scale=SCALE):
    """Integer lower and upper enclosures of scale*(a0+a1*r+a2*r^2)/den."""
    x, y, z = (a[..., k] for k in range(3))
    low = x*ROOT_DEN + y*ROOT1 + z*ROOT2 + np.minimum(y, 0) + np.minimum(z, 0)
    high = low + abs(y) + abs(z)
    return (low*scale)//(den*ROOT_DEN), -((-high*scale)//(den*ROOT_DEN))


def product(a, b):
    """Product in Z[r], for matrices or scalar arrays with compatible multiplication."""
    return [a[0]*b[0] + 2*(a[1]*b[2] + a[2]*b[1]),
            a[0]*b[1] + a[1]*b[0] + 2*a[2]*b[2],
            a[0]*b[2] + a[1]*b[1] + a[2]*b[0]]


def nauty(name):
    local = Path(SAGE_LOCAL)/'bin'/name if SAGE_LOCAL else None
    for path in (local, shutil.which(name), shutil.which('nauty-'+name)):
        if path and Path(path).is_file():
            return str(path)
    raise RuntimeError('nauty executable required: ' + name)


def verify_construction():
    edges = {tuple(sorted((i,(i+1)%8))) for i in range(8)} | {(0,4),(1,5)}
    assert all(any(e in edges for e in combinations(s,2)) for s in combinations(range(8),4))
    assert all(any(e not in edges for e in combinations(s,2)) for s in combinations(range(8),3))
    z = PolynomialRing(QQ,'z').gen()
    r = NumberField(z**3-2,'r').gen()
    a = 1/(4*(1+r))
    weights = [a,a,r*a,r*a]*2
    assert sum(weights)==1
    value = 0
    for parts in combinations_with_replacement(range(8),4):
        if all(i==j or (i,j) in edges for i,j in combinations(parts,2)):
            count = math.factorial(4)//math.prod(math.factorial(parts.count(i)) for i in set(parts))
            value += count*math.prod(weights[i] for i in parts)
    assert value == (14*r-11)/192
    print('Verified the construction in the cubic field.',flush=True)


def perturbation_rows(graphs, sharp):
    """Classify hosts obtainable with zero, one or two of the exceptional edges."""
    def names(lines):
        data = b'\n'.join(lines)+b'\n'
        return subprocess.check_output([nauty('labelg'), '-q'], input=data).splitlines()

    def graph6(mask):
        chars = [71]
        for i in range(0,28,6):
            chunk = sum(((mask >> (i+j)) & 1) << (5-j) for j in range(6))
            chars.append(63+chunk)
        return bytes(chars)

    edges = {tuple(sorted((i,(i+1)%8))) for i in range(8)} | {(0,4),(1,5)}
    layers = [set(),set(),set()]
    for parts in combinations_with_replacement(range(8),8):
        mask, exceptional = 0,[]
        for j,v in enumerate(parts):
            for i,u in enumerate(parts[:j]):
                bit=1 << (j*(j-1)//2+i)
                if u!=v and (u,v) not in edges:
                    mask |= bit
                if u in (2,3) and v in (6,7):
                    exceptional.append(bit)
        layers[0].add(mask)
        layers[1].update(mask^b for b in exceptional)
        layers[2].update(mask^a^b for a,b in combinations(exceptional,2))
    graph_names = names([g.encode() for g in graphs])
    seen = set()
    for raw,expected in zip(layers,(249,215,371)):
        new = set(names(map(graph6,raw)))-seen
        assert len(new)==expected
        seen.update(new)
    assert seen=={graph_names[i] for i in sharp}


def host_table(graphs, recount):
    raw = ('\n'.join(graphs)+'\n').encode()
    all_graphs = subprocess.check_output([nauty('geng'), '-qk', '8'])

    def canonical(data):
        return set(subprocess.check_output([nauty('labelg'), '-q'], input=data).splitlines())

    assert len(graphs) == len(canonical(raw)) == 6431 and canonical(raw) == canonical(all_graphs)
    objective = []
    for line in raw.splitlines():
        assert len(line) == 6 and line[0] == ord('G')
        adj = np.zeros((8, 8), dtype=np.int8)
        for j in range(8):
            for i in range(j):
                pos = j*(j-1)//2+i
                adj[i,j] = adj[j,i] = (line[1+pos//6]-63) >> (5-pos%6) & 1
        objective.append(sum(all(not adj[i,j] for i,j in combinations(s,2)) for s in combinations(range(8),4)))
    with tempfile.TemporaryDirectory(prefix='c44-') as tmp:
        exe = Path(tmp)/'flag_products'
        subprocess.run(['c++', '-std=c++17', '-O3', str(HERE/'flag_products.cpp'), '-o', str(exe)], check=True)
        packed = subprocess.check_output([exe], input=raw)
        if recount:
            path = Path(tmp)/'products.bin'
            path.write_bytes(packed)
            audit = Path(tmp)/'recount'
            cmd = ['c++','-std=c++17','-O3','-march=native',str(HERE/'recount.cpp'),'-o',str(audit)]
            compile_result = subprocess.run(cmd+['-fopenmp'],capture_output=True)
            if compile_result.returncode:
                subprocess.run(cmd,check=True)
            env=dict(os.environ)
            env.setdefault('OMP_NUM_THREADS','8')
            subprocess.run([audit,path],input=raw,env=env,check=True)
        buf = np.frombuffer(packed, dtype=np.int32)
    tables, hosts = [], []
    pos = 0
    for h in range(len(graphs)):
        count = int(buf[pos])
        block = buf[pos+1:pos+1+4*count].reshape(count,4)
        assert count > 0 and (block[:,3] > 0).all()
        for t in (0,2,4,6):
            assert int(block[block[:,0] >> 16 == t,3].sum()) == DEN
        tables.append(block)
        hosts.append(np.full(count,h,dtype=np.int32))
        pos += 4*count+1
    assert pos == len(buf)
    table = np.concatenate(tables)
    hosts = np.concatenate(hosts)
    by = np.argsort(table[:,0], kind='stable')
    table, hosts = table[by], hosts[by]
    tags, starts = np.unique(table[:,0], return_index=True)
    return np.array(objective, dtype=object), {
        int(t):(rows, pairs[:,1:]) for t, rows, pairs in
        zip(tags, np.split(hosts,starts[1:]), np.split(table,starts[1:]))}


def read_basis(block):
    codes = np.asarray(block['codes'])
    a = len(codes)
    n = len(block['factor'])
    assert n > 0 and a == len(block['E']) and np.all(np.diff(codes)>0)
    E = np.zeros((a,n,3), dtype=object)
    for i, entries in enumerate(block['E']):
        for j,u,v,w in entries:
            assert 0 <= j < n
            E[i,j] = [u,v,w]
    L = matrix(ZZ,n,n)
    for i, vals in enumerate(block['factor']):
        assert len(vals)==i+1
        for j,val in enumerate(vals):
            L[i,j]=val
    return codes, E, L


def baseline(E, L, exponent):
    """Return the three integer matrices in the numerator of E X E^T."""
    assert 0 <= exponent <= 96
    X = L*L.transpose() + (1 << (96-exponent))*identity_matrix(ZZ,L.nrows())
    M = [imatrix(E[:,:,k]) for k in range(3)]
    left = [m*X for m in M]
    return [as_array(a) for a in product(left,[m.transpose() for m in M])]


def exact_tables(cert, objective, table):
    blocks = cert['blocks']
    dirs = cert['directions']
    sharp = np.array(cert['sharp'],dtype=int)
    assert len(set(sharp))==len(sharp) and 0 <= min(sharp) <= max(sharp) < len(objective)
    slot = np.full(len(objective),-1,dtype=int)
    slot[sharp]=np.arange(len(sharp))
    by_block = defaultdict(list)
    for j,(tag,u,v) in enumerate(dirs):
        by_block[tag].append((j,u,v))
    assert set(by_block) <= {b['tag'] for b in blocks}
    common = math.lcm(70,192,*[DEN*(1 << 96)*b['den']**2 for b in blocks])
    residual = np.zeros((len(objective),3),dtype=object)
    residual[:,0] = objective*(common//70)+11*(common//192)
    residual[:,1] = -14*(common//192)
    B = np.zeros((len(sharp),len(dirs),3),dtype=object)
    denoms = [0]*len(dirs)
    bounds = 0
    worst_degree = Fraction(0)
    assert len({b['tag'] for b in blocks})==len(blocks)
    for block in blocks:
        tag,den,exp = block['tag'],block['den'],block['margin_exponent']
        assert den>0
        hosts,pairs = table[tag]
        codes,E,L = read_basis(block)
        left,right = np.searchsorted(codes,pairs[:,0]),np.searchsorted(codes,pairs[:,1])
        assert np.array_equal(codes[left],pairs[:,0]) and np.array_equal(codes[right],pairs[:,1])
        coeff = pairs[:,2].astype(object)
        rows,cut = np.unique(hosts,return_index=True)
        fac = common//(DEN*(1<<96)*den**2)
        for k,M in enumerate(baseline(E,L,exp)):
            residual[rows,k] -= np.add.reduceat(coeff*M[left,right],cut)*fac
        chosen = by_block[tag]
        if not chosen:
            continue
        low,high = interval(E,den,1)
        magnitudes = np.maximum(abs(low),abs(high)).max(axis=0)
        ok = slot[hosts]>=0
        srows,scut = np.unique(hosts[ok],return_index=True)
        sid = slot[srows]
        unique,inv = np.unique(left[ok]*len(codes)+right[ok],return_inverse=True)
        l,r = unique//len(codes),unique%len(codes)
        sc = coeff[ok]
        degrees = [0]*E.shape[1]
        for j,u,v in chosen:
            assert 0 <= u <= v < E.shape[1]
            def elementary(i,k):
                return product(E[l,i].T,E[r,k].T)
            poly=elementary(u,v)
            if u!=v:
                sym=elementary(v,u)
                poly=[a+b for a,b in zip(poly,sym)]
                degrees[v]+=1
            degrees[u]+=1
            for k,values in enumerate(poly):
                B[sid,j,k]=np.add.reduceat(sc*values[inv],scut)
            denoms[j]=DEN*den**2
            bounds+=int(magnitudes[u]*magnitudes[v])*(1+(u!=v))
        worst_degree=max(worst_degree,Fraction(max(degrees)*(1<<exp)))
    assert all(d>0 for d in denoms)
    return residual,common,B,denoms,bounds,worst_degree


def prove_linear_system(cert, residual, common, B, denoms, bounds, worst_degree, *, paper_values):
    sharp=np.array(cert['sharp'],dtype=int)
    n=len(cert['directions'])
    rel=np.asarray(cert['relations'],dtype=object)
    k=len(sharp)-n
    assert k>0 and rel.shape==(len(sharp),k,3)
    N=[imatrix(rel[:,:,j]).transpose() for j in range(3)]
    # The cancelling relations use the same integer denominator throughout a column.
    for matrices in ([imatrix(B[:,:,j]) for j in range(3)],
                     [imatrix(residual[sharp,j:j+1]) for j in range(3)]):
        assert all(a.is_zero() for a in product(N,matrices))
    prime=1000000007
    root=pow(2,pow(3,-1,prime-1),prime)
    assert pow(root,3,prime)==2
    tail=rel[n:,:,0]+root*rel[n:,:,1]+root**2*rel[n:,:,2]
    determinant=matrix(GF(prime),(tail%prime).tolist()).determinant()
    assert determinant!=0

    J=matrix(ZZ,cert['inverse'])
    assert J.dimensions()==(n,n)
    Jnorm=max(sum(map(abs,row)) for row in J.rows())
    Mlo,Mhi=interval(B[:n],np.array(denoms,dtype=object)[None,:])
    width=int(np.max(Mhi-Mlo))
    error=(INVERSE_DEN*SCALE)*identity_matrix(ZZ,n)-J*imatrix(Mlo)
    norm=max(sum(map(abs,row)) for row in error.rows())
    eta=Fraction(int(norm+Jnorm*n*width),INVERSE_DEN*SCALE)
    assert eta<1
    rlo,rhi=interval(residual,common)
    jres=J*imatrix(rlo[sharp[:n],None])
    rwidth=int(np.max((rhi-rlo)[sharp[:n]]))
    rho=Fraction(int(max(abs(x) for x in jres.list())+Jnorm*rwidth),INVERSE_DEN*SCALE)
    correction=rho/(1-eta)
    assert correction*worst_degree<1
    remaining=np.ones(len(residual),dtype=bool);remaining[sharp]=False
    raw=Fraction(int(min(rlo[remaining])),SCALE)
    margin=raw-bounds*correction
    assert margin>0
    if paper_values:
        assert (len(residual),len(sharp),n,k)==(6431,835,824,11)
        assert root==673338835 and int(determinant)==986297285
        assert worst_degree==2**21
        assert eta < Fraction('5.3e-11')
        assert correction < Fraction('1.55e-13')
        assert correction*worst_degree < Fraction('3.24e-7')
        assert margin > Fraction('4.01e-5')
        for t,used,total_flags,total_columns,selected in [
            (0,1,10,8,35), (2,2,217,157,26), (4,10,2352,1605,55), (6,113,6196,5020,708)
        ]:
            blocks=[block for block in cert['blocks'] if block['tag'] >> 16 == t]
            assert len(blocks)==used and sum(len(b['codes']) for b in blocks)==total_flags
            assert sum(len(b['factor']) for b in blocks)==total_columns
            assert sum(tag >> 16 == t for tag,_,_ in cert['directions'])==selected
    print(f'hosts {len(residual)}, equality rows {len(sharp)}, correction directions {n}, relations {k}')
    print(f'inverse residual norm <= {decimal_bound(eta,ROUND_CEILING)}; '
          f'absolute correction <= {decimal_bound(correction,ROUND_CEILING)}')
    print(f'fraction of Gram margin used <= {decimal_bound(correction*worst_degree,ROUND_CEILING)}')
    print(f'remaining host slack >= {decimal_bound(margin,ROUND_FLOOR)}')
    print('Verified the asymptotic lower bound (14*cuberoot(2)-11)/192.')


def main():
    if not __debug__:
        raise RuntimeError('Run without the -O option so certificate checks are active.')
    assert ROOT1**3<2*ROOT_DEN**3<(ROOT1+1)**3
    assert ROOT2**3<4*ROOT_DEN**3<(ROOT2+1)**3
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--recount',action='store_true',help='also check all 8! labellings per graph independently')
    parser.add_argument('--data',type=Path,help='check a separately generated certificate')
    args=parser.parse_args()
    with gzip.open(args.data or HERE/'certificate.json.gz','rt',encoding='ascii') as f:
        cert=json.load(f)
    verify_construction()
    perturbation_rows(cert['graphs'],cert['sharp'])
    objective,table=host_table(cert['graphs'],args.recount)
    print('Enumerated all allowed hosts and their flag products.',flush=True)
    data=exact_tables(cert,objective,table)
    print('Expanded the Gram factors and correction directions over Q(cuberoot(2)).',flush=True)
    prove_linear_system(cert,*data,paper_values=args.data is None)
    if args.data is None:
        from structure import verify_structure
        verify_structure(cert,nauty('labelg'))


if __name__=='__main__':
    main()
