"""Signed one-error and three-vertex correction polynomials. Inputs for the simplex check."""
from prism import *
import ctypes,sys,math
at=Path(sys.argv[1]).resolve() if __name__=='__main__' else Path()
def slots(c):return tuple(i for i,q in enumerate(c)for _ in range(q))
@lru_cache(None)
def match(x,y):
 # Sum over t-edge matchings of labelled occurrences, t=0,...,4.
 if not x or not y:return (1,0,0,0,0)
 a=list(match(x[1:],y))
 for k,j in enumerate(y):
  q=match(x[1:],y[:k]+y[k+1:])
  for t in range(1,5):a[t]+=Z[x[0]][j]*q[t-1]
 return tuple(a)
def taylor(a,exponents,den,sign):
 m=len(exponents)
 deg=sum(exponents[0])
 assert all(sum(u)==deg and len(u)==10 for u in exponents)
 assert a.dtype==np.int64 and abs(a).max()<10**11 and 0<den<=10**9
 assert a.shape[-1]==m and m<10000
 G=np.array([[[match(slots(x),slots(y))[q] for y in exponents]for x in exponents]for q in range(2,deg+1)],dtype=np.int64,order='C')
 a=np.ascontiguousarray(a);s=np.asarray(exponents,dtype=np.int64,order='C')
 out=np.zeros((*a.shape[:-1],14),dtype=np.int64)
 fn(a.size//m,m,deg,den,a.ctypes.data,s.ctypes.data,G.ctypes.data,out.ctypes.data,sign)
 assert out.min()>-2**31 and out.max()<2**31
 return out.astype('i4')
N=12
def capacity(h,r,k):
 # numerator, denominator of the Bernstein coefficient for a specified sequence
 assert 0<=k<=r<=N
 return Q(perm(h,k)*perm(N-h,r-k),perm(N,r))
def single(j):
 cols={}
 for t in combinations_with_replacement(range(10),4):
  l=(0,j)+t
  correct=graph(l)
  c=tuple(t.count(i)for i in range(10))
  cross=mask((i,k)for i,k in edges(6)if l[i]!=l[k])
  base=int(len(set(l))==6 and correct in P)
  patterns=set()
  for w in P:
   if w&cross!=correct^1:continue
   patterns.add(tuple(sum(bool(w&bit(i,a)) for a in range(2,6) if l[i]==l[a]) for i in (0,1)))
  if not base and not patterns:continue
  den=prod(factorial(u)for u in c)
  def bern(h,y):
   return base-sum(capacity(h,c[0],u)*capacity(y,c[j],v)*comb(c[0],u)*comb(c[j],v)for u,v in patterns)/Q(den)
  cols[c]=[bern(h,y)for h,y in product(range(N+1),repeat=2)]
 S=sorted(cols)
 den=math.lcm(*(u.denominator for v in cols.values() for u in v))
 a=np.asarray([[int(x*den)for x in cols[c]]for c in S],dtype=np.int64).T
 return taylor(a,S,den,1).reshape(N+1,N+1,14)
# U(I): actual inside-cell values incident to a vertex of I are fixed.
# Every other inside-cell pair is allowed to vary in the completion.
@lru_cache(None)
def cover(I,same):
 touched={x for a,b in edges(3) if bit(a,b)&I for x in (a,b)}
 fixed=mask((a,b)for a,b in edges(6)if not same&bit(a,b) or a in touched or b in touched)
 return fixed,{h&fixed for h in P}
def profiles(j,k,J):
 data=[]
 for t in combinations_with_replacement(range(10),3):
  c=tuple(t.count(i)for i in range(10))
  l=(0,j,k)+t
  correct=graph(l)
  same=mask((i,v)for i,v in edges(6)if l[i]==l[v])
  if J==7:assert not same&4
  fixed=tuple((i,v)for i,v in edges(6)if i<3 and l[i]==l[v])
  b0=int(not same and correct in P)
  for bits in product((0,1),repeat=len(fixed)):
   b=correct|mask(e for e,z in zip(fixed,bits)if z)
   def U(I):
    m,lib=cover(I,same)
    return int((b^I)&m in lib)
   h=U(J)+(J.bit_count()-1)*b0-sum(U(e)for e in (1,2,4)if J&e)
   if not h:continue
   if j==k and max(c)>=2:
    assert h<0
    continue
   r=tuple(sum(bool(b&bit(u,z))for z in range(3,6) if l[u]==l[z])for u in range(3))
   data.append((c,r,max(4*h,3*h),int(bool(b&4)) if j==k else 0))
 return data
@lru_cache(None)
def num(t,h):
 return np.asarray([perm(i,h)*perm(N-i,t-h)for i in range(N+1)],dtype=np.int64)
def triple(j,k,J):
 dim=(N+1,2,2,2) if j==k else (N+1,)*3
 data=profiles(j,k,J)
 if not data:return np.zeros((*dim,14),dtype=np.int32)
 S=sorted({c for c,r,h,b in data})
 def div(c):
  vs=[0]if j==k else [0,j,k]
  return 4*(3 if J==7 else 1)*prod(factorial(i) for i in c)*prod(perm(N,c[i])for i in vs)
 den=math.lcm(*(div(c)for c in S))
 assert len(data)*den*16<2**60
 V=np.zeros((*dim,len(S)),dtype=np.int64)
 for c,r,h,b in data:
  w=h*(den//div(c))
  x=num(c[0],r[0])
  if j==k:
   # Fixed status of the pair of leaves and a deterministic common-group tail signature.
   assert c[j]<=1
   for u,v in product(range(2),repeat=2):
    if not c[j] or (u,v)==r[1:]:
     V[:,b,u,v,S.index(c)]+=w*x
  else:
   V[:,:,:,S.index(c)]+=w*np.einsum('i,j,k->ijk',x,num(c[j],r[1]),num(c[k],r[2]))
 return taylor(V,S,den,-1)
def run():
 global fn
 fn=ctypes.CDLL(str(at/'tensor.so')).evaluate
 fn.argtypes=[ctypes.c_int]*3+[ctypes.c_int64]+[ctypes.c_void_p]*4+[ctypes.c_int]
 fn.restype=None
 s=np.stack([single(j) for j in range(1,10)])
 s.tofile(at/'single.bin')
 print('single constants at unit masses, lower',s[...,0].min((1,2)),flush=True)
 d=np.zeros((9,9,2,N+1,N+1,N+1,14),dtype=np.int32)
 diag=np.zeros((9,N+1,2,2,2,14),dtype=np.int32)
 for j in range(1,10):
  diag[j-1]=triple(j,j,3)
  for k in range(j+1,10):
   for b,J in enumerate((3,7)):
    v=triple(j,k,J)
    d[j-1,k-1,b]=v
    d[k-1,j-1,b]=v.transpose(0,2,1,3)
 d.tofile(at/'triple_75.bin')
 diag.tofile(at/'diag_75.bin')
 print('PASS correction coefficients',d.shape,diag.shape)
if __name__=='__main__':run()
