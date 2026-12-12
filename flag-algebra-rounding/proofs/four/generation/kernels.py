"""Compute a sparse basis over Q(cuberoot(2)) by exact row reduction."""
import pickle
import time
from sage.all import QQ,PolynomialRing,NumberField,ZZ,lcm
from model import load
import numpy as np
P=PolynomialRing(QQ,'z');z=P.gen();K=NumberField(z**3-2,'r');r=K.gen();rv=2**(1/3)
from functools import lru_cache
@lru_cache(maxsize=100000)
def el(a,b,c):return K([int(a),int(b),int(c)])
def convert(v):
    co=list(v.list());return co+[QQ.zero()]*(3-len(co))
def numeric(e):
    a,b,c=convert(e);return float(a)+rv*(float(b)+rv*float(c))
def ker(b):
    m=b.ext
    rows=[]
    for line in m:
        ids=np.flatnonzero(line.any(axis=1))
        row={int(i):el(*map(int,line[i])) for i in ids}
        rows.append(row)
    rows.sort(key=lambda line:len(line))
    piv={};order={}
    for row in rows:
        while True:
            old=[p for p in row if p in piv]
            if not old:break
            p=min(old,key=order.__getitem__)
            e=row.pop(p)
            for j,v in piv[p].items():
                nv=row.get(j,0)-v*e
                if nv:row[j]=nv
                elif j in row: del row[j]
        if not row:continue
        p=max(row,key=lambda j:abs(numeric(row[j])))
        order[p]=len(order);denom=row.pop(p);piv[p]={j:v/denom for j,v in row.items()}
    free=[j for j in range(len(b.codes)) if j not in piv]; asfree={j:i for i,j in enumerate(free)}
    basis={j:{asfree[j]:K.one()} for j in free}
    for p,d in reversed(list(piv.items())):
        result={}
        for j,v in d.items():
            for k,e in basis[j].items():result[k]=result.get(k,0)-v*e
        basis[p]={j:a for j,a in result.items() if a}
    common=lcm([x.denominator() for row in basis.values() for v in row.values() for x in convert(v)] or [1])
    arr=np.zeros((len(b.codes),len(free),3),dtype=object)
    for i,ro in basis.items():
        for j,v in ro.items():arr[i,j]=[int(x*common) for x in convert(v)]
    return int(common),free,arr
def main():
    _,bs=load();result={};tick=time.time()
    for b in bs:
        den,free,E=ker(b);result[b.t]=(den,free,E)
        if b.t>>16!=6 or len(result)%15==0:
            print(b.t,E.shape,'denbits',den.bit_length(),'maxbits',int(max(abs(E).flat,default=0)).bit_length(),round(time.time()-tick,2),flush=True)
    with open('kernels.pkl','wb') as f:pickle.dump(result,f,protocol=5)
if __name__=='__main__':main()
