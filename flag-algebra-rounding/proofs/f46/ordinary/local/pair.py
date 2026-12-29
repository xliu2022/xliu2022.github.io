from tri import *
import numpy as np
def bern(a,b,i):
 return Q(comb(i,b)*comb(4-i,a-b),comb(4,a)*comb(a,b))
