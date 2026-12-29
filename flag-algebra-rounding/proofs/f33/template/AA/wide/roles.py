from itertools import combinations as C, product, permutations as P
from collections import Counter
E={(0,1),(0,2),(0,4),(0,5),(1,2),(1,5)}
def edge(i,j):return int(tuple(sorted((i,j)))in E)
V=range(6)
def groups():
 for col in product(range(4),repeat=6): # A C D L
  if any(edge(i,j)!=int(x!=y and y<3)for i,j in C(V,2) for x,y in [sorted((col[i],col[j]))]if (x,y)not in [(0,0),(0,3)]):continue
  yield tuple(tuple(i for i in V if col[i]==k)for k in range(4))
def canonical(g):
 a,c,d,l=g
 return min((len(a),tuple((i,j)for i,j in C(range(len(a)),2)if not edge(p[i],p[j])),len(c),len(d),tuple(sorted(sum(edge(y,t)<<r for r,t in enumerate(p))for y in l)))for p in P(a))
if __name__=='__main__':
 for (k,m,c,d,l),n in sorted(Counter(map(canonical,groups())).items()):
  print(k,' '.join('%d%d'%e for e in m),c,d,l,n)
def project():
 # Enumerate the projected three-row monomials. For a non-clique on at least
 # three A vertices keep an induced P3 in the missing graph wherever possible.
 cnt=Counter(map(canonical,groups()))
 assert sum(all(edge(i,j)==edge(p[i],p[j]) for i,j in C(V,2)) for p in P(V))==2
 tally=Counter()
 for (k,m,c,d,l),n in sorted(cnt.items()):
  if not m:continue
  if k==4 and len(m)==1:
   assert m==((0,1),) and l==(0,4) and n==1
   tally['K']+=n
   continue
  if k==3 or (k==4 and m==((0,1),(0,2),(1,2))):
   tags=(0,1,2)
   if k==4:assert l==(0,11)
  elif k==4 and len(m)<4:tags=(0,1,2)
  elif k==4: tags=(0,1,3)
  elif k==5:tags={ (8,):(0,1,3), (20,):(0,2,3), (29,):(0,2,4), (22,):(0,3,4),(0,):(0,1,3) }[l]
  else:
   assert k==6
   tags=(0,1,5)
  T=tuple((i,j) for i,j in C(range(3),2) if (tags[i],tags[j])in m)
  assert T in [((0,1),),((0,1),(0,2)),((0,1),(0,2),(1,2))]
  missing=sum((0,j) in m for j in range(k) if j not in tags)
  if len(T)!=2: assert missing==0,(m,k,tags,l,T)
  masks=tuple(sorted(sum(((z>>j)&1)<<i for i,j in enumerate(tags))for z in l))
  tally[k,len(T),missing,c,d,masks]+=n
 assert tally==Counter({
  'K':1,(3,1,0,0,0,(0,4,7)):1,(3,1,0,0,0,(0,5,5)):1,
  (3,1,0,1,0,(0,4)):1,(3,1,0,0,1,(0,4)):1,
  (3,2,0,0,0,(2,6,6)):1,
  (4,2,0,0,0,(0,2)):2,(4,3,0,0,0,(0,3)):1,
  (4,2,1,0,0,(2,6)):2,(4,2,1,0,0,(0,7)):1,(4,2,1,0,0,(4,6)):1,(4,2,1,0,0,(6,6)):1,
  (4,2,1,1,0,(0,)):1,(4,2,1,0,1,(0,)):1,
  (5,2,2,0,0,(4,)):2,(5,2,2,0,0,(2,)):2,(5,2,2,0,0,(7,)):1,(5,2,1,0,0,(0,)):1,
  (6,2,3,0,0,()):1}),tally
 print('PASS maps',sum(cnt.values()),'including',sum(tally.values()),'with AA defect')
if __name__=='__main__':project()
