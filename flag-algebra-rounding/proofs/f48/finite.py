from itertools import permutations, combinations, product
from collections import defaultdict, Counter
from fractions import Fraction as Q
from math import factorial,comb
if not __debug__:raise RuntimeError('assertions required')
E={(0,1),(0,2),(0,3),(1,2),(1,3),(4,5)}
A=range(12)
def edge(x,y):return x!=y and x//6==y//6
def mask(labels):return sum(edge(labels[i],labels[j])<<k for k,(i,j) in enumerate(combinations(range(len(labels)),2)))
def pattern(p):return sum((tuple(sorted((p[i],p[j]))) in E)<<k for k,(i,j) in enumerate(combinations(range(6),2)))
target={pattern(p) for p in permutations(range(6))}
assert len(target)==90
def pairs():
 for j in [0,1,6]:
  v=[0,0]
  for z in product(A,repeat=4):
   g=mask((0,j)+z)
   v[0]+=g in target;v[1]+=(g^1) in target
  print('Pair 0 and',j,*v,'margin',Q(v[0]-v[1],12**4))
  assert v[0]>v[1]
def vertex():
 # Use a separate root number 0. First five bits are its adjacencies.
 ways=defaultdict(list)
 for g in target:ways[g>>5].append(g&31)
 weights=Counter();c=Counter()
 for s in product(A,repeat=5):
  for want in ways[mask(s)]:
   for i,j in combinations(range(5),2):
    assert s[i]!=s[j] or ((want>>i)^(want>>j))&1==0
   must=sum(1<<v for v in set(s[i] for i in range(5) if want>>i&1))
   forbid=sum(1<<v for v in set(s[i] for i in range(5) if not want>>i&1))
   c[(must,forbid)]+=1
 for (must,forbid),num in c.items():
  rest=4095^must^forbid
  part=rest
  while True:
   weights[part|must]+=num
   if not part:break
   part=(part-1)&rest
 opt={sum(edge(i,j)<<j for j in A) for i in A}
 best=max(weights.values());runner=max(weights[g] for g in range(4096) if g not in opt)
 assert {g for g in range(4096) if weights[g]==best}==opt
 assert Q(best,12**5)==Q(125,576)
 print('Insertion best and runner-up',best,runner,'optimal',len(opt),'margin',Q(best-runner,12**5))
 print('Minimum Hamming distance',min((a^b).bit_count() for a,b in combinations(opt,2)))
def weighted():
 def mul(a, b):return [sum(x*y for i,x in enumerate(a) for j,y in enumerate(b) if i+j==k) for k in range(len(a)+len(b)-1)]
 def d(r):return Q(6*(r-1)*(r-2),r**3)
 def e(r):return Q(r-1,r) if r<15 else Q(1)
 g=Q(125,576);worst=g
 for r in range(2,16):
  for s in range(r,16):
   if r==s==6:continue
   for k in range(64):
    terms=[Q(0)]*7
    for a,b,i in [(r,s,4),(s,r,2)]:
     h=[15*d(a)*e(b)]
     for u in range(6):
      h=mul(h,[k,k+1] if u<i else [64-k,63-k])
     terms=[x+y for x,y in zip(terms,h)]
    worst=min(worst,min(g-y/(64**6*comb(6,h)) for h,y in enumerate(terms)))
 print('Uniform gap for non-(6,6)',worst,float(worst));assert worst>Q(1,10**6)
def constants():
 b=Q(77,1000);d=Q(32,100);m=Q(165,1000);e=Q(75,100000);x=Q(565,1000)
 loss=8*((2*d/3-b/6)*Q(104,1000)-(x*b+e)*Q(509,2000))
 gain=12*(b+e)*(2*m*m+2*e)+Q(288,125)*m**4
 print('Deletion loss and gain coefficients',loss,gain,15*(loss-gain))
 assert 15*(loss-gain)>Q(1,3)
 assert d*(1-x)-4*m*m>Q(3,100)
 assert 2*d-x>=Q(75,1000)
if __name__=='__main__':pairs();vertex();constants();weighted()

def de(m):
    v=[(m+i)//6 for i in range(6)]
    E=sum(x*y for x,y in combinations(v,2))
    D=sum(comb(t,2)*sum(x*y for x,y in combinations(v[:i]+v[i+1:],2)) for i,t in enumerate(v))
    return D,E
def outer(a,b):
    x,y=de(a);z,w=de(b)
    return x*w+y*z
def offset():
    least=10**20
    for r in range(12):
        for i in range(1,6):
            ds=[]
            for k in range(1,8):
                m=6*k+r//2;s=m+r%2
                ds.append(outer(m,s)-outer(m-i,s+i))
            for _ in range(4):ds=[y-x for x,y in zip(ds,ds[1:])]
            assert len(set(ds))==1 and ds[0]>0
            least=min(least,ds[0])
    print('Minimum winning fourth difference over 60 offsets',least)
if __name__=='__main__':offset()
