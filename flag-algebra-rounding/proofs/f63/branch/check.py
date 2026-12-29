"""Verify the dual row inequalities without an SDP solver. Do not use -O."""
from fractions import Fraction as F
from pathlib import Path
from itertools import permutations,combinations,product
import tempfile,os,sys
import numpy as np
if not __debug__: raise RuntimeError('assertions required')
here=Path(__file__).resolve().parent
old=here.parent/'six'
sys.path.insert(0,str(here/'audit'))
import gram8
sys.path.insert(0,str(old/'strong'))
from project_long import edge_data
from degrees import coeff,sub
sys.path.insert(0,str(old/'factor'))
from counts import census
D=10**18
n=2**54
c0=['.4578722676004274','.3463144035686845','.1006344838271372']
cases={'fz90195p0': ('.090195', '0', 0), 'ee90009p0': ('.090009', '0', 1), 'ex89835p0': ('.089835', '0', 1)}
def num(x):
 h=F(x)*D
 assert h.denominator==1
 return int(h)
def total(m,d,u,v):
 b=3*d-2*u-3*v
 return sum(a*f for a,f in zip(m,[1-b-u-v,b/3,2*b/3,2*u/3,u/3,v]))/n
def evaluate(t):
 from reference import reference
 assert reference()==c0
 import json
 sys.path.insert(0,str(here/"marg"))
 from verify import vertices
 poly=sum((json.loads((here/(f"marg/run{i}/poly.json")).read_text()) for i in [1,2]),[])
 vv=vertices(poly)
 assert len(vv)==48
 ev=gram8.Evaluator(t)
 raw=ev.raw.astype(object)
 H=coeff().tocsr();H.eliminate_zeros();assert np.min(np.diff(H.indptr))>0
 C,HIT=edge_data()
 T=census()
 assert list(T['r3'])==[0,1,3,7]
 X=T['C35'].astype('i8')
 B=X.sum(1)
 assert np.all(B.sum(1)==56)
 # Verify the ordering of the three-root classes and the edge identity on every row.
 triples=np.column_stack([raw[:,6],raw[:,7]+raw[:,8],raw[:,9]+raw[:,10],raw[:,11]])
 assert np.array_equal(triples,3*X.sum(2)) and np.array_equal(raw[:,8],2*raw[:,7]) and np.array_equal(raw[:,9],2*raw[:,10])
 assert np.array_equal(X.sum(2)@np.arange(4),6*HIT.sum(1))
 V=np.arange(32768,dtype='i4');lo=V.copy()
 for p in permutations(range(6)):lo=np.minimum(lo,sub(V,p))
 mask=min(sum(1<<(j*(j-1)//2+i) for i,j in combinations(range(6),2) if (i in S)==(j in S)) for S in combinations(range(6),3))
 assert np.unique(lo)[120]==mask==3873
 qnum=2*B[:,list(T['r5']).index(15)]+3*B[:,list(T['r5']).index(255)]+4*C[:,120]
 for name,(r,g,k) in cases.items():
    with np.load(here/'cert'/(name+'.npz'),allow_pickle=False) as s:
        assert s['a'].dtype=='i8' and s['m'].dtype=='i8'
        a,m=s['a'].astype(object),s['m'].astype(object)
        assert a.shape==(10220,) and min(a)>=0 and m.shape==({0:6,1:162,3:230}[k],)
        gram=ev.eval(s)
    center=['.468'] if name=='ex89835p0' else c0
    lhs=(raw[:,:6]*D-num(r)*raw[:,6:12])@m[:6]*240
    lhs+=(raw[:,12:]@a[:28])*(96*D)
    lhs+=np.add.reduceat(H.data.astype(object)*a[28:][H.indices],H.indptr[:-1])*(40320*D)
    if k:
        lhs+=(HIT.astype(object)@m[6:162]*D-(C.astype(object)@m[6:162])*num(center[0]))*1440
    full=gram*D+n*lhs
    assert type(full[0]) is int
    val=F(max(full),40320*D*n*n)
    box=[list(map(F,(x,y)))for x,y in [('.44787370','.47818871'),('.30594915','.34995238'),('.09805151','.12180013')]]
    vals=[total(m[:6],*c)for c in product(*box)]
    assert min(vals)>0
    vals=[total(m[:6],*(x/10**8 for x in c)) for c in vv]
    smin,smax=min(vals),max(vals)
    h=F(max(map(abs,m[6:]),default=0),n)
    print(name,'worst',val,'=',float(val),'Gbits',ev.bits,'R',float(smin),float(smax),'max m',float(h),'nonnegative rows',sum(full>=0),flush=True)
    assert smin>0
    low=F('.08991073600177')
    intervals={'fz90195p0': ('.450', '.557'), 'ee90009p0': ('.992', '1.143'), 'ex89835p0': ('1.437', '1.840')}
    lowJ,hiJ=map(F,intervals[name]);assert lowJ<smin<=smax<hiJ
    if k==0: assert val<0
    if name=='ex89835p0':
        assert val<0 and smin>F('1.435')
        right=vertices(poly+[[-1,0,0,-46740000]])
        assert right and min(total(m[:6],*(x/10**8 for x in c))for c in right)>F('1.589')
        assert (low-F(r))*F('1.589')>F('.0006')*F('.200')
    if name=='ee90009p0':
        assert val<0 and smax<F('1.143')
        ratio=(F(c0[0])-F('.45444'))/(F(c0[0])-F('.4543'))
        assert 0<ratio<1 and ratio*F('.00000493')>(1-ratio)*(F(r)-low)*F('1.143')
if __name__=='__main__':
 with tempfile.TemporaryDirectory()as t:evaluate(t)
