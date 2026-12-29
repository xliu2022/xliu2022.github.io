from data import *
from itertools import combinations
import json
def inputs():
 Y=ordered(np.loadtxt(base/'hosts.txt',dtype='i8'));B,V=payload(Y)
 P=list(products(Y));M=sp.hstack([m for j,m in P],format='csr')
 assert len(P)==39 and (M.sum(1)==15120).all() and np.all(np.diff(M.indptr)>0)
 return B.astype(object),V.astype(object),M,P
def bound(s,B,V,M,P,ts=scale):
 v=s['v']
 assert v.dtype=='i8' and v.shape==(3,) and max(abs(x) for x in v.tolist())<=10**6
 flat=[]
 for i,((t0,b,d),_)in enumerate(P):
    G=s['Y'+str(i)]
    assert G.dtype=='i8' and G.shape==(d,d)
    G=G.astype(object)
    flat.append((G@G.T).ravel())
 a=s['a'];assert a.dtype=='i8' and np.all(a>=0) and a.shape==(B.shape[1],)
 gram=np.add.reduceat(M.data.astype(object)*np.concatenate(flat)[M.indices],M.indptr[:-1])
 lhs=ts*gram+n*(B@a.astype(object))
 Z=Q(max(sum(abs(u)for u in v.tolist())*lhs+(V@v.astype(object))*ts*n*n),5040*ts*n*n)
 return int(Z*10**8//1)+1
def vertices(poly):
 # exact integer support tests, Cramer's rule
 def triple(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0])
 verts=set()
 for A in combinations(poly,3):
    x,y,z,h=zip(*A)
    o=triple(x,y,z)
    if o==0:continue
    pt=tuple(Q(k,o) for k in (triple(h,y,z),triple(x,h,z),triple(x,y,h)))
    if all(a*pt[0]+b*pt[1]+c*pt[2]<=q for a,b,c,q in poly):verts.add(pt)
 return sorted(verts)
def show(poly):
 for a,b,c,h in poly:print([a,b,c],h/1e8)
 v=vertices(poly)
 print(len(v),'vertices')
 print('support ranges',[(float(min(x)/10**8),float(max(x)/10**8)) for x in zip(*v)])
 return v
