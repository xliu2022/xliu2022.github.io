from itertools import product,permutations,combinations
def E(i,j):return ''.join(map(str,sorted((i,j)))) in '01 02 04 05 12 15'.split()
def P(i,j):
 if i>j:i,j=j,i
 if i+j in ('AA','AM'):return 1
 if i+j in ('AL','MM'):return 2
 return 0
def patterns():
 for i,j in permutations(range(6),2):
  v=[k for k in range(6) if k not in (i,j)]
  for g in product('AML',repeat=4):
    s=tuple(g[k]+str(int(E(i,v[k])))+str(int(E(j,v[k]))) for k in range(4))
    if any(l.startswith("L")and l[-1]=='1' for l in s):continue
    if any(P(g[k],g[l])==0 and E(v[k],v[l])for k,l in combinations(range(4),2)):continue
    errors=tuple(''.join(sorted((g[k],g[l]))) for k,l in combinations(range(4),2) if P(g[k],g[l])==1 and not E(v[k],v[l]))
    errors+=tuple(l for l in s if l[0]=='A' and l!='A11' or l.startswith('M0'))
    yield i,j,v,g,s,errors
