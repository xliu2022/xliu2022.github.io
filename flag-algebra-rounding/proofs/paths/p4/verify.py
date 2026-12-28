"""Run on a 64-bit machine with Python, NumPy and Numba, with assertions on."""
if not __debug__:raise RuntimeError('Enable assertions.')
import score as nine
import lower,ten,eleven
import numpy as np
from fractions import Fraction
from time import perf_counter
from math import lcm
import sys
def combined(r,D,u,lo,hi,tau,g,d,m,A,B,X,tab,words):
    # Each orbit has its own denominator.  Compute its score exactly.
    # For the maximum of 6,002,584 fractions we only need cross products.
    V=np.load(ten.here/'V.npy',allow_pickle=False)
    assert V.dtype==np.int64 and V.shape==r.shape
    assert max(-int(V.min()),int(V.max()))*10<2**63
    N=lcm(10*D,ten.S**2*tau.denominator,10*(2**20)*tau.denominator)
    a=tau.numerator*(N//(10*2**20*tau.denominator))
    sep9=max(r*(N//D)-V.astype(object)*(10*a))
    peak=None
    rr=r*(N//(10*D))
    k=(N//(ten.S**2*tau.denominator))*tau.numerator
    upper=np.empty(len(m),np.int64)
    num=None
    for j in range(0,len(m),50000):
        z=slice(j,j+50000)
        h=rr[d[z]].sum(1)
        gram=(A[z].astype(object)*ten.W+B[z])*k
        v=h*m[z]+gram
        sep=gram+V[d[z]].sum(1).astype(object)*a*m[z]
        for x,y in zip(sep,m[z]):
            y=int(y)
            if peak is None or peak*y<x*size:
                peak,size=x,y
        for i,(x,y) in enumerate(zip(v,m[z])):
            y=int(y)
            upper[j+i]=max(eleven.FLOOR,-((-x*eleven.SCALE)//(N*y)))
            if num is None or num*y<x*den:
                num,den,id0=x,y,j+i
    e=Fraction(num,N*den)
    e0=Fraction(sep9,N)+Fraction(peak,N*size)
    assert e<=e0
    # Also evaluate the winning eight-root term without using the extension table.
    import direct
    roots=ten.base8()[0]
    H=np.load(ten.here/'H.npy',allow_pickle=False)
    t=direct.average(int(g[id0]),roots,H,ten.S)
    assert e==Fraction(sum(int(r[j]) for j in d[id0]),10*D)+tau*t
    print('Independent root average',t,flush=True)
    c0=u+e0/(hi if e0<0 else lo)
    print('split residual and bound',e0,float(e0),float(c0),flush=True)
    c=u+e/(hi if e<0 else lo)
    print('max index (zero-based), graph mask, orbit size',id0,int(g[id0]),int(m[id0]))
    print('joint residual',e,float(e))
    print('bound',c,float(c),flush=True)
    e11,e12=eleven.lift(g,upper,X,tab,words)
    c11=u+e11/(hi if e11<0 else lo)
    print('new bound',c11,float(c11),flush=True)
    c12=u+e12/(hi if e12<0 else lo)
    print('final bound',c12,float(c12),flush=True)
    assert id0==1434922 and int(g[id0])==28583242346529 and int(m[id0])==453600
    assert e0==Fraction('285294684212565512771519182809986209/69672960000000000000000000000000000000000000')
    assert e==Fraction('228823002108558648348269597309425543/139345920000000000000000000000000000000000000')
    assert c==Fraction('28082745286250086943467750428269597309425543/138118479303985754112000000000000000000000000')
    assert e11==Fraction('2468790855/1585267068834414592') and c11==Fraction('152341361456907061227442944520179/749255707513800271436185600000000')
    assert e12==Fraction('116314681859/76092819304051900416') and c12==Fraction('7312385348888562950052362655327967/35964273960662413028936908800000000')
    assert c12<Fraction('0.203323591543') and c12<=c11<c<c0
    return c12
def run():
    lower.main()
    t=perf_counter()
    G=nine.generate()
    comp,tr=ten.ranks(G)
    s=nine.nine_scores(G,comp)
    print('Nine scores',perf_counter()-t,flush=True)
    a=G[np.fromiter((int(g).bit_count()<=17 for g in G),bool)]
    can=ten.extend(a,9)
    g=np.unique(can[can>=0])
    del can
    assert len(g)==6002584
    print('Generated',len(g),'hosts',perf_counter()-t,flush=True)
    d,m=ten.delete(g,G,tr)
    assert m.min()>0 and m.sum()==2**45 and 0<=d.min()<=d.max()<len(s[0])
    print('Deleted',perf_counter()-t,flush=True)
    m=m.astype(np.int64)
    # Independent consistency test for the orbit table of deletions.
    aut=np.array([ten.automass(ten.rows_of(x,9),9,x) for x in G])
    assert aut.min()>0 and (362880%aut==0).all()
    m9=np.zeros(len(s[0]),np.int64)
    np.add.at(m9,tr,362880//aut)
    assert m9.min()>0 and m9.sum()==2**36
    check=np.zeros_like(m9)
    for i in range(10):
        np.add.at(check,d[:,i],m)
    assert np.array_equal(check,5120*m9)
    print('Incidence counts verified.',flush=True)
    X,wt,tab,words=ten.build8(g,m)
    assert wt.min()>0 and wt.max()<=80640 and wt.sum()==2**28
    H=np.load(ten.here/'H.npy',allow_pickle=False)
    A,B=ten.gram(X,wt,m,H)
    print('Gram evaluated',perf_counter()-t,flush=True)
    combined(*s,g,d,m,A,B,X,tab,words)
    print('PASS. Joint bound verified.',perf_counter()-t,flush=True)
if __name__=='__main__':run()
