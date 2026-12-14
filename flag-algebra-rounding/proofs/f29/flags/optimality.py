"""Necessary inequalities for maximizers. Every returned column is nonnegative in expectation."""
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from model import ELL
UPPER=F(155317469455,10**13)
# This upper threshold is rounded strictly upwards from the checked base certificate.
def features(table):
    data=np.memmap(table,mode='r',dtype='i4').reshape(12346,2120)
    pairs=data[:,:64];r=data[:,64:64+2048].reshape(-1,8,256);weights=data[:,2112:]
    col=[];keys=[];seen=set()
    def add(k,z):
        z=np.ascontiguousarray(z)
        v=z.tobytes()
        if not np.any(z) or v in seen:return
        seen.add(v);keys.append(k);col.append(z.astype(float)/40320)
    for i in range(64):add(('pair',i),pairs[:,i])
    for g in [0,1,3,7]:
        ref=r[:,g,170] # binary truth table h(signature) = signature & 1
        for h in range(256):add(('row',g,h),ref-r[:,g,h])
        for i in (170,204,240):
            add(('min',g,i),r[:,g,i]-float(ELL)*weights[:,g])
            add(('max',g,i),float(UPPER)*weights[:,g]-r[:,g,i])
    pent=Path(table).with_name('pentagon.bin')
    if pent.exists():
        counts=np.memmap(pent,mode='r',dtype='i4').reshape(-1,8,256)
        for g in (0,1,3,7):
            for h in range(256):add(('pentagon',g,h),counts[:,g,h])
    return keys,np.column_stack(col)
def numerators(table,key):
    a=np.memmap(table,mode='r',dtype='i4').reshape(12346,2120)
    def at(g,h):return a[:,64+256*g+h].astype('int64')
    if key[0]=='pentagon':
        counts=np.memmap(Path(table).with_name('pentagon.bin'),mode='r',dtype='i4').reshape(-1,8,256)
        return counts[:,key[1],key[2]].astype('int64'),F(0),None
    if key[0]=='pair':return a[:,key[1]].astype('int64'),F(0),None
    t,g,h=key
    if t=='row':return at(g,170)-at(g,h),F(0),None
    if t=='min':return at(g,h),-ELL,a[:,2112+g].astype('int64')
    if t=='max':return -at(g,h),UPPER,a[:,2112+g].astype('int64')
    raise ValueError(key)
