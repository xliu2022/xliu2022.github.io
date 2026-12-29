from exact import *
from fractions import Fraction as Q
from math import isqrt
def features():
    T,lab,legal=root()
    N,P,A,R=prepare()
    for b,price in T.items():
        F=[0]*20;G=[0]*20
        def add(v,mask,f,g,w):
            n=(mask&b).bit_count()
            for i in v:
                f[i]+=w;g[i]+=n*w
            s=mask&b
            while s:
                z=s&-s;g[z.bit_length()-1]+=w;s-=z
        for v,mask,k,common in P:
            if b&mask==k:add(v,common,F,G,6)
        for v,mask in A:
            if b&mask==mask:
                for i in v:G[i]+=6
        rf=[];rg=[]
        others=[]
        for i,row in enumerate(R):
            Y=[[0]*20 for _ in range(2)];Z=[[0]*20 for _ in range(2)]
            for v,mask,k,common,w in row:
                if b&mask!=k:continue
                if w==2:
                    c=code(v)+64+256*(b>>v[2]&1)+512*(b>>v[3]&1)
                    e=int(c not in P5)
                    assert c+e in P5 and c+1-e not in P5
                    add(v,common,Y[e],Z[e],6)
                else:
                    for e in range(int(v[2]!=i),2):add(v,common,Y[e],Z[e],3)
            if price or T[lab[b^(1<<i)]]:
                for e in [0,1]:add((i,i,i,i),N[i],Y[e],Z[e],1)
            else:assert sum(map(sum,Y))+sum(map(sum,Z))==0
            rf.append(Y);rg.append(Z);others.append(lab[b^(1<<i)])
        if not price:assert sum(F)==630*4*6 and sum(G)==216*5*6
        yield b,price,others,F,G,rf,rg,T
