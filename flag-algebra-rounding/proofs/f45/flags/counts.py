"""Count the thirteen excluded six-vertex graphs on each eight-vertex host."""
from pathlib import Path
from itertools import combinations
import numpy as np
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'checks'))
from template import OLD, six_lookup, graph6, bit
def eight_counts():
    masks={(i,j): bit(i,j) for i,j in combinations(range(8),2)}
    positions=[[masks[c[i],c[j]] for j in range(1,6) for i in range(j)] for c in combinations(range(8),6)]
    lookup=six_lookup();x=[]
    for h in (OLD/'source/hosts.g6').read_text().splitlines():
        g=graph6(h);v=[lookup[sum(1<<k for k,b in enumerate(pos) if g&b)] for pos in positions];x.append(np.bincount(v,minlength=15)[1:])
    return np.asarray(x)
