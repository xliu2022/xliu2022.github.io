"""Exact rational verification of the six point margin."""
from malgebra import *
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations as C
import json
def det(M):
 a,b,c=M
 return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0])
def pivot(M):
 n=len(M)
 assert all(M[i][j]==M[j][i]for i in range(n)for j in range(i))
 rows=[list(map(int,r))for r in M]
 d=1
 for k in range(n):
  p=rows[k][k]
  assert p>0
  for i in range(k+1,n):
   for j in range(k+1,n):
    rows[i][j],r=divmod(p*rows[i][j]-rows[i][k]*rows[k][j],d)
    assert not r
  d=p
def certify(path,high):
 param,S,Z,*R=json.loads(path.read_text())
 l,h,a,b,c,d,sv,op=param
 assert [l,h]==[380,650] and a==800*high and b>=665 and c>=460 and d>=85 and sv>=900 and not op and (v[5]%4==0).all()
 assert S==10**10 and len(Z)==D.shape[0]*2 and min(Z)>=0 and all(type(i)==int for i in Z)
 assert len(R)==len(G)
 slack=np.array((a*360+540000)-np.array([a,1000,b,c,d])@v[:5]-sv*(v[5]//4),dtype=object)*S
 W=np.concatenate([1000*D[:,1]-l*D[:,0],h*D[:,0]-1000*D[:,1]]).T
 slack-=W.astype(object)@np.asarray(Z,dtype=object)
 tight=[];loc=[]
 for z,(q,g) in enumerate(zip(R,G)):
  assert np.array(q).shape==g.shape[1:] and all(type(i)==int for row in q for i in row)
  slack-=np.sum(g.astype(object)*np.array(q,dtype=object),axis=(1,2))*1000
  for i in range(len(q)):
   if g[good,i,i].any():tight.append(list(map(int,1000*g[good,i,i])));loc.append((z,i))
 B=[0,1,3]
 for T in C(range(len(tight)),3):
  M=[[tight[t][r] for t in T]for r in B]
  den=det(M)
  if den:break
 assert den
 corrections=[]
 for j,t in enumerate(T):
  z,i=loc[t]
  cor=Q(det([[int(slack[good][r])if k==j else M[s][k]for k in range(3)]for s,r in enumerate(B)]),den)
  corrections.append((z,i,cor))
  slack-=1000*G[z][:,i,i].astype(object)*cor
 for z,r in enumerate(R):
  M=[[abs(den)*q for q in row]for row in r]
  for t,i,cor in corrections:
   if t==z:
    assert (cor*abs(den)).denominator==1
    M[i][i]+=int(cor*abs(den))
  pivot(M)
 assert max(map(abs,slack[good]))==0 and min(slack[~good])>0
 print('PASS',param,'corrected diagonals',corrections,'min slack on 152 strict hosts',Q(min(slack[~good]),1000*S*720),flush=True)
if __name__=='__main__':
 hosts,v,good,D,G=make()
 assert v[:5,good].tolist()==[[720,480,336,288],[0,360,576,648]]+3*[[0]*4]
 for col in [0,1]:certify(Path(__file__).resolve().parent/f'm{col}.json',col)
