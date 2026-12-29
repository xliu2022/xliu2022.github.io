"""Verify the numerical assumptions and loss in the constrained maximum lemma."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'six'/'repair'))
from verify import Q,C,ix,adj,pairs,bad,test,triples,legal,rows,combinations
if not __debug__: raise RuntimeError("Assertions required")
E=Q('1e-5');eta=Q('.0001')
l=Q('.08991073600177');U=Q('.089912295')
p=l-eta*E
from math import comb
import subprocess
caps=root.parent/'five'/'local'/'caps.py'
v=subprocess.check_output([sys.executable,'-B',str(caps)],text=True).splitlines()
assert len(v)==4 and [tuple(map(int,v[i].split()[:2])) for i in (1,3)]==[(18021906,37036440),(13905297,37036440)]
assert Q(18021906,36*comb(72,4))<Q('.49')
assert p-Q('7.35')*E>Q('.08983573599')
r=Q('.0267')
assert Q('.08983573599')+Q('.15')*(r-Q('2e-9'))**2>Q('.089942')
base=Q('.08982')
assert p-5*E-eta*(1+E)/3>base
m=min(Q(C[i],10**9)for i in ix)-r
assert m>Q('.054')
v=max(test(f,r)for f,b in bad)
assert v<Q('.089154')
assert min(sum(adj(i,k)!=adj(j,k)for k in ix)for i,j in combinations(range(10),2))>=3
assert len(legal)==9 and len(bad)==1006
assert all(len(set(e for i,e in a if i==j))<=1 for a in rows for j in range(10))
prob=(Q('.005')/Q('.054'))**3/6
assert prob<Q('.00014') and Q('.089154')+Q('.00014')+10*E<base
assert E/Q('.005')==Q('.002')
z=Q('.000234');a=Q('.352')
assert 20*E+eta/3<z and z/(base-Q('.089154'))<a
c=min((base-test(pol,r))/(Q(C[t],10**9)+r) for pol,b in bad for i in ix for t in ix if b[t]!=adj(i,t) and all(j==t or b[j]==adj(i,j)for j in ix))
D=Q('.0083')
assert c>Q('.044') and z/(Q('.044')*(1-a))<D
mu=E/(3*Q('.054')-D)
X=Q('.0084')
assert D+Q('.002')<3*m-D
assert mu<Q('.000066') and 3*mu<Q('.004') and D+mu<X and 2*X<3*m-D
A,B=triples(r,r+Q('.004'))
G=min(2*pol[0]-test(pol,r+3*mu) for pol,i,j in pairs)
assert G>Q('.036') and B<Q('.193')
gain=15*Q('.036')-30*(Q('.193')+Q(1,3))*(X+E/X)-105*E
assert gain>Q('.38')>eta
print('root, illegal cap, flip, mu, X, G, B, net',*[float(x)for x in (base,v,c,mu,X,G,B,gain)])
print('Local deficit PASS')
