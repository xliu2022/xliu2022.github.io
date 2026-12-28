"""Mixed differences for one and two perturbed extensions."""
from pairs import board,gain,dist,product
import numpy as np
if not __debug__:raise RuntimeError("Enable assertions")
def check():
    first=np.array([[gain(g)-gain(g^a) for a in [2,4,6]]for g in range(1024)],np.int64)
    second=np.array([[gain(g^a)+gain(g^b)-gain(g^a^b)-gain(g)
                      for a in [2,4,6] for b in [8,16,24]] for g in range(1024)],np.int64)
    assert np.max(np.abs(second))<=3
    for c in range(3):
        j=next(w for w in range(1,20) if dist(0,w)==c)
        def allowed(k,a):
            return not ((a&1 and k==0) or (a&2 and k==j))
        def near(k,a):
            return (not a&1 or dist(0,k)==2) and (not a&2 or dist(j,k)==2)
        for k in range(20):
            M=np.empty((3,20,20),np.int64)
            for l in range(20):
                t=np.zeros(9,np.int64)
                for m in range(20):
                    states=board((0,j,k,l,m))
                    M[:,l,m]=first[states].max(0)
                    t+=second[states].max(0)
                # Charge a double bit flip as two single bit flips.
                for a,b in product(range(1,4),repeat=2):
                    if not (allowed(k,a) and allowed(l,b)):continue
                    same=(a&b).bit_count()
                    opp=a.bit_count()*b.bit_count()-same
                    assert t[3*(a-1)+(b-1)]<=22*same+(60 if c==0 else 36)*opp
            for a in range(1,4):
                if not allowed(k,a):continue
                t=M[a-1]
                assert np.array_equal(t,t.T)
                v=t.sum(0)*2
                G=20*(v@v)-v.sum()**2
                H=t*400-20*t.sum(0)[None,:]-20*t.sum(1)[:,None]+t.sum()
                p,q,r=((20,23,11) if c==2 and near(k,a) else (155,41,14))
                f=a.bit_count()
                assert t.sum()<=p*f and G<=20*(q*f)**2 and (H*H).sum()<=(400*r*f)**2
        print("PASS. Intersection",c,"first and second perturbations.")
if __name__=='__main__':check()
