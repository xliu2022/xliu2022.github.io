"""Exact upper and lower bounds on the signed five-vertex multipliers."""
from pathlib import Path
import sys,json
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'branch/stats'))
from coeff import *
if not __debug__:raise RuntimeError("Assertions required")
def evaluate():
 Y=ordered(np.loadtxt(base/'hosts.txt',dtype='i8'))
 D=indicators(Y);D.update(extra(Y))
 vv=tags(Y)[1].astype(object)
 assert vv.shape==(1044,34) and (vv.sum(1)==5040).all()
 P=list(products(Y));M=sp.hstack([m for j,m in P],format='csr')
 assert len(P)==39 and (M.sum(1)==15120).all() and np.all(np.diff(M.indptr)>0)
 t=10**14;l=8991073600177
 a=D['a'];aa=D['aa'];A0=D['d'];F=D['f'];m=D['M0'];h=D['M1']
 B=np.column_stack([t*a-l*A0,t*aa-l*(5040-A0),t*F-l*5040,t*h-(295*t//1000)*m,(699*t//1000)*m-t*h]).astype(object)
 U=3*((Y&7)==3).sum(0).astype(object);E=(Y&1).sum(0).astype(object)
 B2=np.column_stack([B,t*U-3448*(t//10000)*5040,34634*(t//100000)*5040-t*U,t*E-45444*(t//100000)*5040,4674*(t//10000)*5040-t*E])
 out={}
 for pref,name,K in [('sv0','nr2',B),('sh0','gg34',B2),('sh1','uu3',B2),('fz0','uuhi11',B2),('fz1','ralo9',B2),('rj0','uuhi16',B2),('rj1','hq2',B2),('rj2','hv2',B2),('rj3','ld1',B2)]:
    m=np.load(home/'cert'/(name+'.npz'),allow_pickle=False)['m']
    v=vv@m[6:].astype(object)
    out[name]=[]
    for j in [-1,1]:
        s=np.load(home/'cert'/f'{pref}.{j}.npz',allow_pickle=False)
        flat=[]
        for i,((t0,b,d),_)in enumerate(P):
            G=s['Y'+str(i)]
            assert G.dtype=='i8' and G.shape==(d,d)
            G=G.astype(object);flat.append((G@G.T).ravel())
        a=s['a'];assert a.dtype=='i8' and np.all(a>=0) and a.shape==(K.shape[1],)
        gram=np.add.reduceat(M.data.astype(object)*np.concatenate(flat)[M.indices],M.indptr[:-1])
        lhs=t*gram+n*(K@a.astype(object))
        Z=Q(max(lhs+j*v*t*(n*n//2**54)),5040*t*n*n)
        print(name,j,float(j*Z),flush=True)
        out[name].append(str(j*Z))
 return out
if __name__=='__main__':
 out=evaluate()
 if '--save'in sys.argv:
    with (home/'bounds7.json').open('x')as f:json.dump(out,f,indent=2)
 else:assert out==json.loads((home/'bounds7.json').read_text())
