"""Optimize the shared-endpoint penalty over the nine possible neighbor classes."""
from itertools import combinations
from mixed_bounds import *
def classes(eps):
    groups2=defaultdict(dict)
    for (k,j),rr in groups().items():
        if k!=1:continue
        for (c,pat),g in rr.items():
            roots=(0,j);bad=[r for r,v in enumerate(roots) if c!=v and ((pat>>r)&1)!=int(not(LABELS[v]&LABELS[c]))]
            for r in bad:
                u,v=roots[r],roots[1-r]
                key=(int(not(LABELS[u]&LABELS[v])),int(not(LABELS[u]&LABELS[c])),2 if c==v else int(not(LABELS[c]&LABELS[v])))
                groups2[key][c,pat]=g
    cap={k:estimates(sub,1,7 if k[0] else 1,eps,1) for k,sub in groups2.items()}
    return {m:{''.join(map(str,k)):v[m] for k,v in cap.items()} for m in eps}
def matrix_of(caps):
    t=[int(not(LABELS[0]&LABELS[i])) for i in range(1,10)]
    def value(i,j):
        k=2 if i==j else int(not(LABELS[i+1]&LABELS[j+1]));return Q(caps.get(f'{t[i]}{t[j]}{k}',0))
    return [[(value(i,j)+value(j,i))/2 for j in range(9)] for i in range(9)],t
def nonsingular_subsets(M,t,a,c,exact):
    assert exact
    W=np.array([[Q(int((i==9)!=(j==9))) for j in range(10)] for i in range(10)],dtype=object)
    w=[a if x else c for x in t]
    for i,j in product(range(9),repeat=2):W[i,j]=(w[i]+w[j])/2-M[i][j]
    # Enumerate supports modulo permutations that fix Petersen color zero.
    import itertools
    perms=[]
    for p in itertools.permutations(range(5)):
        def perm(mask):return sum(1<<p[i] for i in range(5) if mask>>i&1)
        if perm(LABELS[0])==LABELS[0]:perms.append([LABELS.index(perm(z))-1 for z in LABELS[1:]])
    check=0
    for size in range(1,10):
        for s in combinations(range(9),size):
            if any(tuple(sorted(p[i] for i in s))<s for p in perms):continue
            ids=list(s)+[9];check+=1
            # Solve the bordered system over the rationals. A singular
            # support can be reduced to one of its proper subsets.
            A=[list(W[i,ids])+[Q(int(i==9))] for i in ids]
            for c in range(size+1):
                pivot=next((r for r in range(c,size+1) if A[r][c]),None)
                if pivot is None:break
                A[c],A[pivot]=A[pivot],A[c]
                A[c]=[v/A[c][c] for v in A[c]]
                for r in range(size+1):
                    if r!=c:
                        A[r]=[v-A[r][c]*w for v,w in zip(A[r],A[c])]
            else:
                if min(row[-1] for row in A)>0:return False,check
    return True,check
