"""Exact bounds on all three shifted coefficients from seven iid points."""
from pathlib import Path
import sys,json
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'branch/stats'))
from coeff import *
if not __debug__:raise RuntimeError("Assertions required")
def evaluate(names):
 Y=ordered(np.loadtxt(base/'hosts.txt',dtype='i8'))
 D=indicators(Y);D.update(extra(Y))
 A,vv=[g.astype(object) for g in tags(Y)]
 assert vv.shape==(1044,34) and (vv.sum(1)==5040).all()
 P=list(products(Y));M=sp.hstack([m for j,m in P],format='csr')
 assert len(P)==39 and (M.sum(1)==15120).all() and np.all(np.diff(M.indptr)>0)
 t=10**14;l=8991073600177
 a=D['a'];aa=D['aa'];A0=D['d'];F=D['f'];m=D['M0'];h=D['M1']
 B=np.column_stack([t*a-l*A0,t*aa-l*(5040-A0),t*F-l*5040,t*h-(295*t//1000)*m,(699*t//1000)*m-t*h]).astype(object)
 U=3*((Y&7)==3).sum(0).astype(object);E=(Y&1).sum(0).astype(object)
 T3=((Y&7)==7).sum(0).astype(object)
 # Five-point representatives: 15 is a paw + isolated vertex, 255 is K5 - adjacent pair.
 five=np.arange(1024,dtype='i4')
 masks=list(np.unique(np.minimum.reduce([image(five,p)for p in permutations(range(5))])))
 q2=2*vv[:,masks.index(15)]+3*vv[:,masks.index(255)]+2*A[:,120]
 def lower(x,g):return t*x-int(Q(g)*t)*5040
 K=np.column_stack([B,lower(E,'.4575635'),-lower(E,'.4601635'),lower(U,'.3462296'),-lower(U,'.3463325'),lower(T3,'.1000900'),-lower(T3,'.1017982'),-lower(q2,'.001216')//2,-lower(F.astype(object),'.089912295')])
 out={}
 for name in names:
    f=np.load(home/'cert'/(name+'.npz'),allow_pickle=False)
    m=f['m'].astype(object);b=f['shift'].astype(object)
    vec=(A@(m[6:162]+b[0]),vv@(m[162:196]+b[1]),vv@(m[196:]+b[2]))
    r=[]
    for i,v in enumerate(vec):
      L=[]
      for j in [-1,1]:
        s=np.load(home/'cert'/f's{name}_{i}.{j}.npz',allow_pickle=False)
        flat=[]
        for k,((t0,b,d),_)in enumerate(P):
            G=s['Y'+str(k)]
            assert G.dtype=='i8' and G.shape==(d,d)
            G=G.astype(object);flat.append((G@G.T).ravel())
        a=s['a'];assert a.dtype=='i8' and np.all(a>=0) and a.shape==(K.shape[1],)
        gram=np.add.reduceat(M.data.astype(object)*np.concatenate(flat)[M.indices],M.indptr[:-1])
        lhs=t*gram+n*(K@a.astype(object))
        Z=Q(max(lhs+j*v*t*(n*n//2**54)),5040*t*n*n)
        L.append(j*Z)
      assert L[0]<=L[1]
      r.append(L)
    print(name,[[round(float(x),9)for x in p]for p in r],flush=True)
    out[name]=r
 return out
if __name__=='__main__':
 names=[x for x in sys.argv[1:] if not x.startswith('--')] or json.loads((home/'list.json').read_text())
 out=evaluate(names)
 if '--save' in sys.argv:
    with (home/'intervals.json').open('x')as f:json.dump(out,f,default=str,indent=2)
 else:
    if (home/'intervals.json').exists():
        assert json.loads((home/'intervals.json').read_text())==json.loads(json.dumps(out,default=str))
    print('Tangent 7 PASS',len(out))
