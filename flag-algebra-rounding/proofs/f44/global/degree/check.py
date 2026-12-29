import sys
from fractions import Fraction as Q
from math import comb
assert __debug__
assert sum(1 <<(j*(j-1)//2+i) for i,j in ((0,1),(0,3),(0,4),(1,3),(1,5),(4,5)))==18521
p=[Q(1)]
for a,b in [(Q('-.44454'),1),(Q('-.08178'),1),(1,Q('-1.75'))]*2:
 p=[a*i+b*j for i,j in zip(p+[0],[0]+p)]
u=[sum(c*Q(comb(k,j),comb(7,j)) for j,c in enumerate(p)) for k in range(8)]
names=open('hosts.g6','rb').read().splitlines()
scores=open(sys.argv[1]).read().splitlines()
assert len(names)==12346 and len(scores)==12349 and scores[12346].startswith('mask 18521 ')
def score(name,num):
 assert len(name)==6 and name[0]==71
 bits=''.join(format(v-63,'06b') for v in name[1:])
 deg=[0]*8
 for v,(j,i) in zip(bits,((j,i) for j in range(8) for i in range(j))):
    if v=='1':deg[i]+=1;deg[j]+=1
 return Q(int(num),40320<<86)+sum(u[k] for k in deg)/160
mx=max(score(x,y) for x,y in zip(names,scores))
lo=Q('.0408541203371268')
print('8-point maximum',mx, float(mx),'moment',float(20*(mx-lo)))
assert 20*(mx-lo)<Q('.00008615')
assert mx<Q('.040858428')
for a,b in [('.16','.30'),('.18','.30'),('.19','.29'),('.20','.28'),('.21','.26')]:
 mn=min(sum(c*x**j for j,c in enumerate(p)) for x in [Q(a),Q(b)])
 print(a,b,'fraction at most',float(Q('.00008615')/mn))
 if a=='.20':assert Q('.00008615')<Q('.312')*mn
