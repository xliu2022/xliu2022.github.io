"""Five-vertex placements around a distinguished center or leaf of the double star."""
from itertools import product,combinations
from collections import Counter
from math import prod

F={(0,1),(0,3),(0,4),(1,2),(1,5)}
R=(1/3,1/6,1/6,1/3)
def placement_terms():
    terms=Counter()
    for root,factor in [(0,30),(3,60)]:
        vertices=[j for j in range(6) if j!=root]
        for assignment in product(range(4),repeat=5):
            c=dict(zip(vertices,assignment))
            def incompatible(u,v):
                i,j=c[u],c[v]
                return (i!=j or i not in (1,2)) and (abs(i-j)==1)!=((u,v) in F)
            if any(incompatible(u,v) for u,v in combinations(vertices,2)): continue
            n=tuple(assignment.count(j) for j in range(4))
            k=tuple(sum(c[u]==j and tuple(sorted((root,u))) in F for u in vertices) for j in range(4))
            terms[n,k]+=factor
    return terms
TERMS=placement_terms()
def poly_value(i,w,q):
    a,b,c,d=w
    top=180*a*a*b*c*d*d
    value=top*(2 if i in (0,3) else 1)/(6*w[i])
    for (n,k),factor in TERMS.items():
        if n[i]==5 and i in (1,2):continue
        value-=factor*prod((w[j]*q[j])**k[j]*(w[j]*(1-q[j]))**(n[j]-k[j]) for j in range(4))
    return value
def mistakes(i,w,q):
    return sum(w[j]*(1-q[j] if abs(j-i)==1 else q[j]) for j in range(4) if not (i==j and i in (1,2)))
