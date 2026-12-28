"""A second score calculator. Direct 4+4 sampling and polynomial expansion.
Imports the prior order-eight census but none of the new score routines."""
from pathlib import Path
import sys,os,math,subprocess,json,tempfile,multiprocessing as mp
import numpy as np
from fractions import Fraction as Q
from itertools import combinations,permutations
import ctypes
root=Path(__file__).resolve().parent
files=root/"data"
from census import regenerate,BLOCKS
from counts import bit,sub,read
from product35 import product
B=1<<40
if not __debug__:raise RuntimeError('Assertions required')
def data():
    global op,C,H,A,t5,u5,reps,lo,hi,roles,dots
    with tempfile.TemporaryDirectory() as t:
        p=Path(t)
        subprocess.run(['g++','-std=c++17','-shared','-fPIC','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',root/'dot.cpp','-o',p/'dot.so'],check=True)
        dots=ctypes.CDLL(str(p/'dot.so')).gram_direct
        dots.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p]
        dots.restype=None
        C,op,H=regenerate(p)
        subprocess.run(['g++','-O3','-std=c++17','-fsanitize=undefined','-fno-sanitize-recover=all',root/'five.cpp','-o',p/'m'],check=True)
        raw=subprocess.check_output([p/'m'],input=(files/'hosts.g6').read_bytes())
        A=np.fromstring(raw,sep=' ',dtype='i8').reshape(-1,4,10)
    
    T=product();u5=T.sum(axis=1);t5=T[:,3]
    v=np.asarray([read(x) for x in (files/'hosts.g6').read_bytes().splitlines()])
    order=np.array([min(sub(g,q) for q in permutations(range(4))) for g in range(64)])
    reps,Z=np.unique(order,return_inverse=True)
    assert reps.tolist()==[0,1,3,7,11,12,13,15,30,31,63]
    roles=op[:,:12].astype(object)
    # Exactly one orientation of each unordered bipartition contains point 0.
    I=[(0,)+x for x in combinations(range(1,8),3)]
    lo=np.stack([Z[sub(v,x)] for x in I])
    hi=np.stack([Z[sub(v,sorted(set(range(8))-set(x)))] for x in I])
    assert lo.shape==hi.shape==(35,12346)
def calc(item):
    tag,n=item
    source=root/tag;name=source/(n+'.npz')
    z=np.load(name,allow_pickle=False)
    spec=json.loads((source/(n+'.json')).read_text())
    theta=spec["th"];side=spec['side'];alpha=1 if side=='L' else -1
    base=Q(480,11111)

    right=base
    cc=[int(x) for x in z['cuts']];assert min(cc)>=0
    # Use one common denominator and weights for the individual roles.

    den=math.lcm(40320*B*B,28*B,1792*B,168*B*base.denominator,
                  168*B*right.denominator,560000000*B,
                  70*B*6000000**2,28*B*1000000)
    score=C[:,0].astype(object)*(den//28)
    score+=alpha*((u5-32*t5).astype(object)@np.array(cc[:34],dtype=object))*(den//(1792*B))
    for k in range(6):
        score+=roles[:,k]*((cc[34+k]-cc[40+k])*(den//(168*B)))
        score+=roles[:,k+6]*int((right*cc[40+k]-base*cc[34+k])*(den//(168*B)))
    for k in range(4):
        w=cc[46+k]*(den//(560000000*B))
        a,b,e,h,two,*pieces=A[:,k].T.astype(object)
        rate=spec['rate']
        assert np.array_equal(sum(pieces),e)
        score+=w*(sum(20000*fee*part for fee,part in zip(spec['price'],pieces))+10*(rate+theta)*b+2*spec['weight']*h-20*rate*two-20*theta*a)
    # A signed coordinate here has denominator 6,000,000.
    J=6000000
    vectors=[[60*a for a in x] for x in spec['base']]
    for f in spec['aux']:
        assert len(f)==11
        vectors.append([6*x for x in f])
    vv=np.array(vectors,dtype=object)
    h=len(vv);o=50+11*h;w=o
    linear=np.array(cc[50:o],dtype=object).reshape(h,11)
    # Evaluate the bilinear polynomial on each ordered pair directly.
    M=np.zeros((11,11),dtype=object)
    for j in range(h):
        for k in range(j):
            M+=cc[w]*vv[j,:,None]*vv[k,None,:]
            w+=1
    for a in range(11):
        for b in range(11):
            M[a,b]+=J*sum(x*y for x,y in zip(vv[:,a],linear[:,b]))
    term44=(M+M.T)[lo,hi].sum(axis=0)*(den//(70*B*J*J))
    score+=term44

    assert len(cc)==w
    # Rebuild Gram polynomials directly over the integers, without digit slicing.
    G=[]
    for j,block in enumerate(BLOCKS):
        F=z['b'+str(j)]
        assert F.shape[0]==block['n']
        assert F.dtype==np.int64 and F.ndim==2
        f=np.ascontiguousarray(F)
        sz=len(F)*(len(F)+1)//2
        a=np.empty(sz,'i8');d=np.empty(sz,'u8')
        dots(f.ctypes.data,*f.shape,a.ctypes.data,d.ctypes.data)
        G.extend((a.astype(object)*(1<<64)+d.astype(object)).tolist())
    G=np.array(G,dtype=object)
    factor=den//(40320*B*B)
    total=[int(v)+factor*int(r[:,1].astype(object)@G[r[:,0]]) for v,r in zip(score,H)]
    gap=base-Q(max(total),den);idx=total.index(max(total))
    assert gap>0
    if os.getenv("P6_LOGS"):
        d,*y=map(int,(Path(os.environ["P6_LOGS"])/(n+".rows")).read_text().split())
        assert len(y)==len(total)
        assert all(u*den==v*d for u,v in zip(y,total))
    print(tag,n,'margin',gap,'host',idx,flush=True)
    return tag,n,gap,idx
def main():
    data()
    items=[(tag,p.stem) for tag in ['../exact/final'] for p in sorted((root/tag).glob('*.json'))]
    assert items
    with mp.get_context('fork').Pool(int(os.environ.get('P6_WORKERS','5'))) as pool:
        ans=pool.map(calc,items)
    for tag,n,gap,idx in ans:
        log='standalone'
        lines=(Path(os.environ.get('P6_LOGS',root.parent/'logs'))/log).read_text().splitlines()
        row=[s.split()for s in lines if s.startswith(n+' ')]
        assert len(row)==1
        a=row[0]
        assert Q(a[a.index('margin')+1])==gap and int(a[a.index('host')+1])==idx
    print('PASS',len(items),'complete recalculations, matching all margins and maximizing indices.')
    if os.getenv("P6_LOGS"):print('PASS direct comparison of all',len(items)*12346,'host scores.')
if __name__=='__main__':main()
