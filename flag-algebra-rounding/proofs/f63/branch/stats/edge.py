from coeff import *
den=10**18
def denum(x):
 h=Q(x)*den;assert h.denominator==1
 return int(h)
def vector(Y,A,name,target,x,y):
 m=np.load(here.parent/'cert'/(name+'.npz'))['m']
 assert m.dtype=='i8' and m.shape==(162,)
 m=m.astype(object)
 role=2*((Y&1)+((Y>>1)&1))+((Y>>2)&1)
 R=np.stack([(role==j).sum(0) for j in range(6)],axis=1).astype(object)@m[:6]
 return ((denum(target)-denum('.08991073600177'))*R+(denum(x)-denum(y))*(A.astype(object)@m[6:]))
