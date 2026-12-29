from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'marg'))
from tables import *
from detect9 import root, counts, orbit
def seven():
    H=np.loadtxt(base/'hosts.txt',dtype='i8')
    Y=ordered(H)
    P=list(products(Y))
    M=sp.hstack([m for _,m in P],format='csr')
    assert len(P)==39 and (M.sum(1)==15120).all() and min(M.data)>0
    F=indicators(Y)['f'].astype(object)
    g=root((0,1,2,3,5,6,7))
    assert len(orbit(g,7))==840
    R=(Y==g).sum(0).astype(object)*840
    assert set(R)=={0,5040} and sum(R)==5040
    for tag in ('better7',):
        s=np.load(here/(tag+'.npz'),allow_pickle=False)
        assert all(v.dtype=='i8' for v in s.values())
        flat=[]
        for j,((t,b,d),_)in enumerate(P):
            G=s['Y'+str(j)].astype(object);assert G.shape==(d,d)
            flat.append((G@G.T).ravel())
        gram=np.add.reduceat(M.data.astype(object)*np.concatenate(flat)[M.indices],M.indptr[:-1])
        a=int(s['a']);assert a>0
        t=10**14;l=8991073600177
        low=Q(int(min((R*n*n-gram)*t-a*n*(F*t-l*5040))),5040*n*n*t)
        print('p(R)-a [p(F)-l] >=',low,float(low),'a',float(Q(a,n)))
        assert low>Q(".00422195") and Q("1.91123")<Q(a,n)<Q("1.91124")
def nine():
    r,X=counts()
    v=np.array([4,6,6],dtype='i8')
    assert r.shape==(32768,) and X.shape==(32768,3) and np.all(X@v>=r)
    # The constants are individually tight for this particular counting argument.
    for i in range(3):
        y=X[:,i];assert any((y>0)&(X.sum(1)==y)&(r==y*v[i]))
    print('32768 labelled extensions; 72 r E <= 504 p15 + 756 p255 + 504 p2K3.')
if __name__=='__main__':seven();nine()
