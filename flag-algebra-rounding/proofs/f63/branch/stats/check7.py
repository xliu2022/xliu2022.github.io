from coeff import *
def evaluate():
 Y=ordered(np.loadtxt(base/'hosts.txt',dtype='i8'))
 D=indicators(Y);D.update(extra(Y))
 v=marginal(Y)
 P=list(products(Y));M=sp.hstack([m for j,m in P],format='csr')
 assert len(P)==39 and (M.sum(1)==15120).all() and np.all(np.diff(M.indptr)>0)
 t=10**14;l=8991073600177
 a=D['a'];aa=D['aa'];A0=D['d'];F=D['f'];m=D['M0'];h=D['M1']
 B=np.column_stack([t*a-l*A0,t*aa-l*(5040-A0),t*F-l*5040,t*h-(295*t//1000)*m,(699*t//1000)*m-t*h]).astype(object)
 for line in sides:checkside(P,B,M,Y,line)
 for k in [7]:
    for j in [-1,1]:
        s=np.load(here/f'bound{k}.{j}.npz',allow_pickle=False)
        flat=[]
        for i,((t0,b,d),_)in enumerate(P):
            G=s['Y'+str(i)]
            assert G.dtype=='i8' and G.shape==(d,d)
            G=G.astype(object)
            flat.append((G@G.T).ravel())
        a=s['a'];assert a.dtype=='i8' and np.all(a>=0) and a.shape==(1091,)
        gram=np.add.reduceat(M.data.astype(object)*np.concatenate(flat)[M.indices],M.indptr[:-1])
        lhs=t*gram+n*(B@a.astype(object))
        Z=Q(max(lhs+j*v*t*(n*n//2**54)),5040*t*n*n)
        print(k,j,float(Z))
        yield Z
def checkside(P,B,M,Y,line):
 from edge import vector,den
 tag,*args=line
 s=np.load(here/(tag+'.npz'),allow_pickle=False)
 flat=[]
 for i,((t0,b,d),_)in enumerate(P):
    G=s['Y'+str(i)]
    assert G.dtype=='i8' and G.shape==(d,d)
    G=G.astype(object)
    flat.append((G@G.T).ravel())
 a=s['a'];assert a.dtype=='i8' and np.all(a>=0) and a.shape==(1091,)
 gram=np.add.reduceat(M.data.astype(object)*np.concatenate(flat)[M.indices],M.indptr[:-1])
 t=10**14
 lhs=t*gram+n*(B@a.astype(object))
 v=vector(Y,tags(Y)[0],*args)
 Z=Q(max(den*lhs+1000*v*t*(n*n//2**54)),5040*den*t*n*n)
 print('side',tag,float(Z))
 assert Z<Q('-.00493')
sides=[('west1','ee90009p0','.090009','.4578722676004274','.4543')]
if __name__=='__main__':
 bounds=list(evaluate())
 assert len(bounds)==2
 for z,r in zip(bounds,(-102,200)):
    assert 1000*z<r
 print('Seven-vertex bounds for the edge density PASS')
