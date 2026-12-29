from itertools import combinations
from pathlib import Path
import numpy as np,os
here=Path(__file__).resolve().parent
def bit(i,j):
 i,j=sorted((i,j));return 1<<(j*(j-1)//2+i)
def adj(i,j):
 return ((i//5)==(j//5))^((i%5)==(j%5))
def hosts():
 return np.array([sum(((ord(t[1+i//6])-63)>>(5-i%6)&1)<<i for i in range(28))for t in (here/'hosts.g6').read_text().split()],dtype='i4')
