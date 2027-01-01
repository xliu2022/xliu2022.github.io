"""Eliminate a fixed row by a pointwise maximum, then average over the 5 x 5 law."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import permutations
import json,sys
if not __debug__:raise RuntimeError
def labels():
    # connected components under swaps of consecutive rows or columns and transposition
    ans=[-1]*65536;ct=0
    for x,k in enumerate(ans):
        if k!=-1:continue
        ct+=1
        queue=[x];ans[x]=x
        for y in queue:
            l=sum(((y>>(i*4+j))&1)<<(j*4+i)for i in range(4)for j in range(4))
            g=[l]
            for i in range(3):
                u=(y^(y>>4))&(15<<(i*4))
                g.append(y^u^(u<<4))
            for z in g:
                if ans[z]==-1:queue.append(z);ans[z]=x
                assert ans[z]==x
    assert ct==192
    return ans
def verify(folder):
    f=Path(folder)
    spec=json.loads((f/'settings.json').read_text())
    assert spec==[["r1a", ".00015", ".75", "0", "simple", [4678980978711]]]
    X=[list(map(int,k.split())) for k in open(f/'a')]
    Y=[list(map(int,k.split())) for k in open(f/'b')]
    assert len(X)==3684 and len(Y)==5624
    N=len(spec)
    assert all(len(z)==35+N for z in X)and all(len(z)==28+N for z in Y)
    key=labels();l=Q('.0659237418')
    G=1<<86;T=10**36;W=G*T
    U=Q(15,64)
    def exact(x):
        q=x*W;assert q.denominator==1;return int(q)
    for i,(name,ls,la,lg,mode,weights) in enumerate(spec):
        assert mode in ('simple','coleq','paircoleq','col','eq')
        assert min(weights)>=0
        L,A,g=map(Q,(ls,la,lg));assert L>0
        ws=[Q(d,10**16)for d in weights]
        c1,c2,c3,c4=[exact(L*x)for x in (A*Q('.0576')+Q('.24')*g,-Q('.48')*A-g,A,1)]
        top={}
        for x in X:
            n=576
            p,d,k,o,v=x[1:6]
            val=c1*n+c2*p+c3*d+c4*(k-o)+T*x[35+i]
            u,w=x[6:19],x[19:32]
            R=U*(2*u[0]+4*w[0])
            tests=[R-Q('.19760')*n]
            if 'pair' in mode:
                for j in range(3,11):
                    tests.append(U*(u[j]+w[j]+Q('.00173')*(abs(u[j])+abs(w[j]))))
            if 'col' in mode:
                for j in range(2):
                    q=p if j else n-p
                    B=U*(4*u[1+j]+2*w[1+j])
                    tests.extend([B-Q('.1972')*q,Q('.1984')*q-B])
            if 'eq' in mode:tests.append(Q('.19796')*n-R)
            assert len(tests)==len(ws)
            val+=exact(sum(c*t for c,t in zip(ws,tests)))
            h=key[x[0]>>4];top[h]=max(top.get(h,val),val)
        assert len(top)==192
        best=None
        for j,y in enumerate(Y):
            k=y[1];q=Y[k];assert q[1]==j
            # each background has 25 possible windows, step from 576 to 14400
            h=sum(top[key[z]]for z in y[3:28]);a=sum(top[key[z]]for z in q[3:28])
            assert h==a
            val=2*h+2*exact(U)*(y[2]+q[2])+T*(y[28+i]+q[28+i])
            best=max(best,val) if best is not None else val
        b=Q(best,28800*W)
        bound=(b-l)/L
        assert bound<Q('.003')
        print(name,'exact joint bound',b,'objective',bound,'upper <',Q(int(bound*10**10)+1,10**10),float(bound),flush=True)
if __name__=='__main__':verify(sys.argv[1])
