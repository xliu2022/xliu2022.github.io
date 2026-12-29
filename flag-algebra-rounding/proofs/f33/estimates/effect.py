from maps import *
from collections import Counter
def ids(G):
 return sum(1<<(j*(j-1)//2+i) for j in range(6)for i in range(j)if G(i,j))
mask={ids(lambda i,j:E(p[i],p[j])) for p in permutations(range(6))}
def gain(I):
 assert I%2==0
 return int((I+1)in mask)-int(I in mask)
