from polynomials import *
import multiprocessing as mp
import os
def worker(arg):
    k,chunk=arg
    return list(select({b:T[b]for b in chunk},lab,k))
def check(k,rows):
    den=500*6*20*10**12
    def cost(a,r):return a[0]*1000**5+sum(x*1000**(5-i)*r**i for i,x in enumerate(a) if i)
    def value(row,r):
        b,x,others=row
        y=2*x[0]*1000**5-cost(x,r)-sum(max(0,cost(t,r)) for t in others)
        return y*100//(den*1000**5),b
    assert {b for b,x,others in rows}=={b for b in T if T[b] and b!=2**20-1}
    assert len(rows)==sum(1 for b in T if T[b] and b!=2**20-1)
    for r in range(0,341,10):
        a=[value(row,r)for row in rows]
        out=[]
        for m in (None,19,18):
            v,b=min(x for x in a if m is None or x[1].bit_count()==m)
            out.extend([v,b])
        print(k,r,*out,flush=True)
if __name__=='__main__':
    T,lab,_=root()
    assert len(T)==1310
    # If both ends have price zero, the repeated-position polynomial must vanish.
    pre=prepare()
    for i,m in enumerate(pre[0]):
        for b in [m,m+(1<<i)]:
            F,D=mon(b,0,T,lab,pre)
            assert not any(D[i]) and F==mon(m,0,T,lab,pre,False)
    workers=max(1,min(16,int(os.getenv("OMP_NUM_THREADS","4"))))
    with mp.get_context('fork').Pool(workers) as pool:
        for k in map(int,sys.argv[1:]):
            rows=sum(pool.map(worker,[(k,list(T)[i::64])for i in range(64)]),[])
            check(k,rows)
