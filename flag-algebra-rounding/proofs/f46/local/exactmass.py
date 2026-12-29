"""Verify an exact (zero-residual) orbit sum and its positive definite blocks."""
import os,sys,subprocess
from bareiss import check_sylvester
from mass import generate,D,W,EE,np,positive
from fractions import Fraction as Q
def check(program):
    table,words,alphas=generate(True)
    R,look=table['rhs'],table['lookup']
    assert len(words)==1806 and len(alphas)==197
    temp=W/'ids'
    def seq(t):return [EE.index(e)for e in t]
    with temp.open('x')as out:
        for t,r in zip(words,R):print(*seq(t),*r,file=out)
        for t,h in zip(alphas,look):print(*seq(t),*h.ravel(),file=out)
    subprocess.run([program,temp],check=True)
    with np.load(D/'e6-fixed.npz',allow_pickle=False) as z:
        assert Q(str(z['c']))==6
        den=int(str(z['den']))
        assert den==10**21*28**2*637421*256
        val=[int(x) for x in z['V']]
    # Index 27 serves as pivot in every centered block. Alpha=0 uses
    # the sixfold repetition of edge 0 and omits it from the linear forms.
    assert seq(alphas[0])==[0]*6
    obs=[0]*len(R)
    via=np.zeros(len(R),dtype=object)
    pos=0
    for j,t in enumerate(look):
        a=int(j==0)
        G=np.empty((27-a,27-a),dtype=object)
        for i in range(a,27):
            for h in range(i,27):
                g=val[pos];pos+=1
                G[i-a,h-a]=G[h-a,i-a]=g
                b=g if i==h else 2*g
                obs[t[i,h]]+=b
                obs[t[i,27]]-=b
                obs[t[h,27]]-=b
                obs[t[27,27]]+=b
        check_sylvester(G)
        if os.getenv('CROSSPOS'):positive(G)
        # Expand again by adjoining a row and column, with all row sums zero.
        pad=np.zeros((28,28),dtype=object)
        pad[a:27,a:27]=G
        pad[27,a:27]=pad[a:27,27]=-G.sum(1)
        pad[27,27]=G.sum()
        assert not any(pad.sum(1))
        np.add.at(via,t.ravel(),pad.ravel())
    assert pos==len(val)
    assert via.tolist()==obs
    for total,(A,B,C,H) in zip(obs,R.tolist()):
        want=Q(A,28)*(Q(38400,637421)*B-C+6*(Q(C,28)-H))
        assert Q(total,den)==want
    print('PASS exact mass identity: 197 positive blocks, 1806 orbits, residual 0')
if __name__=='__main__':check(sys.argv[1])
