"""Check the split on all orbits of one additional vertex. Exact arithmetic."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations as C
from collections import Counter
import os,sys,subprocess,tempfile
import numpy as np
from patterns import A, edge, parts
if not __debug__:raise RuntimeError("Assertions required")
src=Path(__file__).resolve().parent
data=src.parent/'data'
def shapes():
 valid=Counter()
 for row in parts(5):
  cells=sum(([i]*k for i,k in enumerate(row)),[])
  for g in A:
   cross={}
   if not all(cross.setdefault((cells[i],cells[j]),edge(g,i,j))==edge(g,i,j)
         for i,j in C(range(5),2) if cells[i]!=cells[j]):continue
   valid[row]+=1
   if row==(5,):continue
   groups=[[j for j in range(5) if cells[j]==i] for i in range(len(row))]
   r=[edge(g,i,5) for i in range(5)]
   for group in groups:
    if len(group)>1:assert len({r[j] for j in group})==2
   if row[0]==3:
    k=next(i for i in range(3) if r[:3].count(r[i])==1)
    assert sum(edge(g,k,j) for j in range(3) if j!=k)==1
   if row in [(3,2),(4,1)]:
    assert cross[0,1]==0
    if row[0]==3:assert sum(r[:3])==2
    else:assert r[4]==1 and sum(r[:4]) in {1,2}
 print("Compatible labelled targets:",dict(valid))
 assert len(valid)==7 and len(A)==720
shapes()
