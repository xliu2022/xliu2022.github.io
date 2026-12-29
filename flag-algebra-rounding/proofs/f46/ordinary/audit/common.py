"""Shared input metadata. All floating point proposals are independently tested."""
import sys,os,json,gzip,subprocess
from pathlib import Path
from fractions import Fraction
from itertools import permutations,combinations
from math import comb
import numpy as np
here=Path(__file__).resolve().parent
flag=here.parent/'flag'
sys.path.insert(0,str(flag))
if not __debug__: raise ValueError('Assertions required')
HOSTS=(flag/'hosts.g6').read_text().split()
BLOCKS=json.load(gzip.open(flag/'flags.json.gz'))
assert len(HOSTS)==12346 and len(BLOCKS)==170
rate=Fraction(281,3125)
def build(tmp):
    def cc(name,src):
        subprocess.run(['g++','-O3','-std=c++17','-march=native','-fopenmp',src,'-o',tmp/name],check=True)
    cc('role',flag/'role.cpp')
    raw=subprocess.check_output([tmp/'role','46',flag/'hosts.g6'])
    data=[s.split() for s in raw.decode().splitlines()]
    assert [r[0]for r in data]==HOSTS
    opt=np.array([r[1:]for r in data],dtype='i8')
    assert opt.shape==(12346,40)
    np.save(tmp/'role.npy',opt)
    with (tmp/'flags').open('w')as out:
        print(len(BLOCKS),file=out)
        for b in BLOCKS:print(b['t'],b['root'],b['n'],len(b['flag']),*b['flag'],file=out)
    cc('products',here/'products_rooted.cpp')
    subprocess.run([tmp/'products',tmp/'flags',flag/'hosts.g6',tmp/'counts'],check=True)
def literal(tmp):
    subprocess.run(['g++','-O3','-std=c++17','-march=native','-fopenmp',here/'enumerate.cpp','-o',tmp/'literal'],check=True)
    F=[(0,1),(0,2),(0,3),(1,5),(1,3),(4,5)]
    (tmp/'flags.targets').write_text(str(sum(1<<(j*(j-1)//2+i)for i,j in F))+'\n')
    subprocess.run([tmp/'literal',tmp/'flags',flag/'hosts.g6',tmp/'full'],check=True)
if __name__=='__main__': build(Path(sys.argv[1]));literal(Path(sys.argv[1]))
