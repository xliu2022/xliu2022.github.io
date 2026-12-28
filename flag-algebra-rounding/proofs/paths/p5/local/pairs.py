from itertools import combinations,permutations,product
from collections import Counter,defaultdict
import numpy as np
def bit(i,j):
    return (max(i,j)*(max(i,j)-1))//2+min(i,j)
P={sum(1<<bit(a,b) for a,b in zip(q,q[1:])) for q in permutations(range(5))}
T=list(map(set,combinations(range(6),3)))
J=np.array([[int(len(a&b)==2)for b in T] for a in T])
def dist(i,j):
    return -1 if i==j else len(T[i]&T[j])

def board(p):
    g=0;f=[]
    for i,j in combinations(range(5),2):
        if p[i]==p[j]:f.append(1<<bit(i,j))
        else:g|=int(J[p[i],p[j]])<<bit(i,j)
    return [g^sum(h) for r in range(len(f)+1)for h in combinations(f,r)]
def gain(g):
    return int(g in P)-int((g^1) in P)
