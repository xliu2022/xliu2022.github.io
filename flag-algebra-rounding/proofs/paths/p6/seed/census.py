"""Exact census on eight vertices, evaluated twice."""
from pathlib import Path
import gzip, json, os, sys, subprocess, tempfile, argparse
from itertools import permutations
from fractions import Fraction as Q
from collections import Counter
import numpy as np


from counts import ROOT,bit,edges,census,columns
if not __debug__:raise RuntimeError("Enable Python assertions")
D=ROOT/'data'
BLOCKS=json.loads(gzip.decompress((D/'flags.json.gz').read_bytes()))
def audit_types():
    # Check every rooted type and every orbit of unlabelled tails.
    seen={t:set()for t in (0,2,4,6)}
    for desc in BLOCKS:
        t=desc['t'];m=(8+t)//2
        root=desc['root'];flags=desc['flag']
        codes={sum(bit(p[i],p[j]) for i,j in edges(t) if root&bit(i,j)) for p in permutations(range(t))}
        assert codes.isdisjoint(seen[t]);seen[t].update(codes)
        fixed=[(i,j) for i,j in edges(m) if j>=t]
        assert len(flags)==1<<len(fixed)
        tags=set();unused=set(range(len(flags)))
        while unused:
            x=min(unused)
            images=set()
            for q in permutations(range(t,m)):
                perm=tuple(range(t))+q
                images.add(sum(bit(perm[i],perm[j]) for k,(i,j) in enumerate(fixed) if x>>k&1) >> (t*(t-1)//2))
            assert images<=unused and len({flags[y] for y in images})==1 and flags[x] not in tags
            tags.add(flags[x]);unused-=images
        assert tags==set(range(desc['n']))
    for t in seen:assert len(seen[t])==1<<(t*(t-1)//2)
    assert len(BLOCKS)==170
    print('All root and tail orbits checked.',Counter(m['t'] for m in BLOCKS),flush=True)
def compile_code(t,name):
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fsanitize=undefined','-fno-sanitize-recover=all','-fopenmp',ROOT/(name+'.cpp'),'-o',t/name],check=True)
    return t/name
def regenerate(t):
    audit_types()
    names=(D/'hosts.g6').read_text().splitlines()
    with (t/'flags').open('w') as f:
        print(len(BLOCKS),file=f)
        for b in BLOCKS:print(b['t'],b['root'],b['n'],len(b['flag']),*b['flag'],file=f)
    (t/'flags.targets').write_text(str(sum(bit(i,i+1) for i in range(5)))+'\n')
    for name,out in [('enumerate','all'),('products_rooted','second')]:
        subprocess.run([compile_code(t,name),t/'flags',D/'hosts.g6',t/out],check=True)
    c=columns(census())
    raw=subprocess.check_output([compile_code(t,'observe'),D/'hosts.g6'])
    assert np.array_equal(np.fromstring(raw,sep=' ',dtype='i8').reshape(-1,7),c[:,:7])
    assert (D/'observables.tsv').read_text()==''.join('\t'.join([k,*map(str,z)])+'\n'for k,z in zip(names,c))
    raw=subprocess.check_output([compile_code(t,'optimal'),'30',D/'hosts.g6'])
    data=[z.split() for z in raw.decode().splitlines()]
    assert [v[0] for v in data]==names
    opt=np.array([v[1:] for v in data],dtype='i8')
    assert opt.shape==(12346,40) and np.all(opt[:,:6].sum(axis=1)==c[:,0]*6)
    from audit import audit8
    audit8(names,opt)
    u=np.fromfile(t/'all','u4');v=np.fromfile(t/'second','u4');i=j=0;rows=[]
    for p in c[:,0]:
        n,m=map(int,u[i:i+2]);assert p==m and v[j]==n
        a=u[i+2:i+2+2*n].reshape(n,2);b=v[j+1:j+1+2*n].reshape(n,2)
        assert np.array_equal(a[np.argsort(a[:,0])],b)
        assert len(b)==len(np.unique(b[:,0])) and b[:,1].max()<=40320
        rows.append(b);i+=2+2*n;j+=1+2*n
    assert len(u)==i and len(v)==j
    print('Independent product and objective counts agree on all 12346 hosts.',flush=True)
    return c,opt,rows

def gram(F):
    assert F.dtype.kind=='i' and min(F.shape)>0 and F.shape[1]<=272 and np.max(abs(F.astype(object)))<2**54
    c=2**26
    parts=[F%c,(F//c)%c,F//(c*c)]
    assert all(max(abs(v.min()),abs(v.max()))<c for v in parts)
    ids=np.tril_indices(len(F))
    G=np.zeros(len(ids[0]),dtype=object)
    for i,a in enumerate(parts):
        for j,b in enumerate(parts):
            if a.any() and b.any():
                G+=(a@b.T)[ids].astype(object)*int(c**(i+j))
    return G
