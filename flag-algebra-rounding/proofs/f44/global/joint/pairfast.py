import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from path20 import *
from itertools import combinations_with_replacement
from math import prod,factorial
def masks(k):
    pairs=[(j,i) for i in range(k) for j in range(i)]
    T=set()
    def edge(i,j):return abs(i-j)==1 or max(i,j)==5
    for pi in permutations(range(k)):
        T.add(sum(1<<b for b,(i,j) in enumerate(pairs) if edge(pi[i],pi[j])))
    assert len(T)==factorial(k)//2
    return pairs,T

from collections import defaultdict
from fractions import Fraction as Q
from math import comb,isqrt
def board(v):
    m=0;f=0
    for r in range(len(v)):
        for u in range(r):
            b=r*(r-1)//2+u
            if v[u]==v[r]:f|=1<<b
            elif adjacent(v[u],v[r]):m|=1<<b
    s=f
    while True:
        yield m|s
        if not s:break
        s=(s-1)&f
