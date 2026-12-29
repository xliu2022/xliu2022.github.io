from base import *
from fractions import Fraction as Q
def root_data():
 Y=ordered(np.loadtxt(base/'hosts.txt',dtype='i8'))
 E,V=build(Y,prior())
 P=list(products(Y));M=sp.hstack([m0 for j,m0 in P],format='csr')
 assert len(P)==39 and (M.sum(1)==15120).all() and np.all(np.diff(M.indptr)>0)
 return E,V.astype(object),M,P,Qbig
def audit(poly):
 dest=here/'certs'
 new=json.loads((dest/'poly.json').read_text())
 assert len(new)==8
 for i,line in enumerate(new):
    with np.load(dest/f'{i}.npz',allow_pickle=False)as f:
        assert f['v'].tolist()==line[:3] and bound(f,*poly)==line[3]
 print("Eight additional support inequalities PASS")
