"""Integer flag sums. A scalar sample X denotes induced P3."""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
import sys,os,numpy as np,json,tempfile
if not __debug__:raise RuntimeError('Keep assertions on')
here=Path(__file__).resolve().parent
older=here.parent/'branch'
sys.path.insert(0,str(older))
from check import gram8,total,coeff,census,n
from spec import certs,penalties
from check import edge_data
def pts():
 sys.path.insert(0,str(older/'marg'))
 from verify import vertices
 pol=json.loads((here/'poly/certs/combined.json').read_text())
 def get(lo,hi):
    s=pol+[[0,-1,0,int(-F(lo)*10**8)],[0,1,0,int(F(hi)*10**8)]]
    assert F(lo)*10**8==-s[-2][-1] and F(hi)*10**8==s[-1][-1]
    return [[x/10**8 for x in c]for c in vertices(s)]
 return get
def run(tmp,scalar):
 ev=gram8.Evaluator(tmp)
 raw=ev.raw.astype(object)
 H=coeff().tocsr();H.eliminate_zeros();assert np.min(np.diff(H.indptr))>0
 T=census()
 assert list(T['r3'])==[0,1,3,7]
 X=T['C35'].astype('i8')
 B=X.sum(1)
 U=X[:,2,:]
 assert np.all(B.sum(1)==56)
 assert np.array_equal(raw[:,9],2*raw[:,10]) and np.array_equal(raw[:,10],U.sum(1))
 assert np.array_equal(raw[:,8],2*raw[:,7])
 assert np.array_equal(raw[:,7]*3,3*X[:,1,:].sum(1))
 def count(g):
    return sum(sum((int(g)>>(j*(j-1)//2+i))&1 for i,j in combinations(a,2))==2 for a in combinations(range(5),3))
 cnt=np.array(list(map(count,T['r5'])))
 assert np.array_equal(B@cnt,10*U.sum(1))
 UU=U@cnt
 C,HIT=edge_data()
 # Same ordering of six-point hosts as branch/check.py
 assert np.array_equal(X.sum(2)@np.arange(4),6*HIT.sum(1))
 qnum=2*B[:,list(T['r5']).index(15)]+3*B[:,list(T['r5']).index(255)]+4*C[:,120]
 fixed={'Q':qnum.astype(object)*360,'v':X[:,3,:].sum(1).astype(object)*720,'d':HIT.sum(1).astype(object)*1440}
 out={}
 for name,(r,c,rad)in certs.items():
    with np.load(here/'cert'/(name+'.npz'),allow_pickle=False)as s:
        assert s['a'].dtype==s['m'].dtype=='i8'
        a,m=s['a'].astype(object),s['m'].astype(object)
        assert len(a)==10220 and min(a)>=0 and len(m)==(40 if rad is None else 7)
        G=[s['A'+str(i)]for i in range(170)];gram=ev.eval(G)
        if scalar:
            sys.path.insert(0,str(older/"audit"))
            from test_gram import direct
            assert np.array_equal(gram,direct(ev,G))
    D=10**24
    def num(x):
        v=x*D;assert v.denominator==1;return int(v)
    r=F(r);c=F(c)
    lhs=(raw[:,:6]*D-raw[:,6:12]*num(r))@m[:6]*240
    lhs+=(raw[:,12:]@a[:28])*(96*D)
    lhs+=np.add.reduceat(H.data.astype(object)*a[28:][H.indices],H.indptr[:-1])*(40320*D)
    if rad is not None:
        # m (rad^2-c^2+2 c u - u^2)
        assert m[6]>0
        f=num(F(rad)**2-c**2)*40320+num(2*c)*720*U.sum(1).astype(object)-D*72*UU.astype(object)
        lhs+=m[6]*f
    else:
        lhs+=720*(D*(U.astype(object)@m[6:])-num(c)*(B.astype(object)@m[6:]))
    if name in penalties:
        key,fac,center=penalties[name]
        lhs+=n*(num(F(fac))*fixed[key]-40320*num(F(fac)*F(center)))
    z=D*gram+n*lhs
    assert isinstance(z[0],int)
    h=F(-max(z),40320*D*n*n)
    print(name,'min slack',h,float(h),'M',float(F(m[6],n)), 'rows',len(z),flush=True)
    assert h>0
    out[name]=h
 return out
if __name__=='__main__':
 with tempfile.TemporaryDirectory()as t:
    bounds=run(t,'--scalar'in sys.argv)
    if '--save'in sys.argv:
        with (here/'bounds8.json').open('x')as f:json.dump({k:str(x)for k,x in bounds.items()},f,indent=2)
    else:assert {k:F(v)for k,v in json.loads((here/'bounds8.json').read_text()).items()}==bounds
