"""Local generation of both degree rows over all 5096 inequivalent rooted seven-graphs."""
from common import *

import seeds
def sub(H,S):
    return sum((((H&seeds.bit(a,b))!=0).astype('i4'))<<k
               for k,(a,b) in enumerate((a,b) for j,b in enumerate(S)for a in S[:j]))
