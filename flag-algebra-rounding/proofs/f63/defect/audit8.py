"""Integer evaluation of detector-local 8-vertex certificates."""
import sys,json,tempfile
from pathlib import Path
import numpy as np
from fractions import Fraction as R
from itertools import product
home=Path(__file__).resolve().parent
prev=home.parent/'branch'
sys.path.insert(0,str(prev))
sys.path.insert(0,str(home.parent/'joint'/'station'))
from check import gram8,coeff,census,total,n,c0,edge_data,D,num
from rewiring import raw as raw_rw
if not __debug__:raise RuntimeError('assertions required')
rho=R('.089910736001779905')
def multipliers(s):
 m=s['m'].astype(object);b=s['shift'].astype(object)
 assert s['m'].dtype==s['shift'].dtype=='i8' and b.shape==(3,) and m.shape==(230,)
 return [m[6:162]+b[0],m[162:196]+b[1],m[196:]+b[2]]
def evaluate(temp,tags,scalar=False):
 from reference import reference
 assert c0==reference()
 ev=gram8.Evaluator(temp);R0=ev.raw.astype(object)
 T=census();X=T['C35'].astype('i8')
 B=X.sum(1);C,HIT=edge_data()
 assert list(T['r3'])==[0,1,3,7]
 assert np.array_equal(X.sum(2)@np.arange(4),6*HIT.sum(1))
 assert np.all(B.sum(1)==56)
 H=coeff().tocsr();H.eliminate_zeros()
 assert np.min(np.diff(H.indptr))>0
 qnum=2*B[:,list(T['r5']).index(15)]+3*B[:,list(T['r5']).index(255)]+4*C[:,120]
 rw=raw_rw().astype(object)
 assert rw.shape==(12346,7)
 for tag in tags:
    s=np.load(home/'cert'/(tag+'.npz'),allow_pickle=False)
    assert s['a'].dtype=='i8' and s['extra'].dtype=='i8'
    a=s['a'].astype(object);m=s['m'].astype(object);fac,det=map(int,s['extra'])
    assert a.shape==(10227,) and min(a)>=0 and fac>=4000000 and det==0
    gram=ev.eval(s)
    if scalar:
        sys.path.insert(0,str(prev/'audit'))
        from test_gram import direct
        assert np.array_equal(gram,direct(ev,[s[f'A{i}']for i in range(170)]))
    lhs=(R0[:,:6]*D-num(rho)*R0[:,6:12])@m[:6]*240
    lhs+=(R0[:,12:]@a[:28])*(96*D)
    lhs+=np.add.reduceat(H.data.astype(object)*a[28:10220][H.indices],H.indptr[:-1])*(40320*D)
    lhs+=(rw@a[10220:])*(120*D)
    x,y,w=multipliers(s)
    lhs+=(HIT.astype(object)@x*D-C.astype(object)@x*num(c0[0]))*1440
    for i,v in [(2,y),(3,w)]:
        lhs+=(X[:,i,:].astype(object)@v*D-B.astype(object)@v*num(c0[i-1]))*720
    lhs+=(qnum.astype(object)*(360*fac))*(n*(D//10**9))
    g=gram*D+n*lhs
    assert type(g[0])is int
    beta=R(max(g),40320*D*n*n)
    box=[list(map(R,b))for b in [('.4575635','.4601635'),('.3462296','.3463325'),('.1000900','.1017982')]]
    vals=[total(m[:6],*p)for p in product(*box)]
    print(tag,'J',float(min(vals)),float(max(vals)),'beta',float(beta),'gamma',fac/1e9,'seed',det/1e9,'rw',list(map(int,a[-7:])),flush=True)
    assert min(vals)>R('.95') and beta<R('1e-14')
    yield tag,beta,min(vals)
if __name__=='__main__':
 with tempfile.TemporaryDirectory()as t:
    args=[v for v in sys.argv[1:]if not v.startswith('--')]
    out=list(evaluate(t,args or json.loads((home/'list.json').read_text()),'--scalar'in sys.argv))
    print('Tangent 8 PASS',len(out))
