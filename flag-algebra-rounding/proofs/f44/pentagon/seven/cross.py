"""Cross-check the solver-side C5 evaluation against the permutation audit."""
import verify as direct
from graph import *
h=Q(720,7619);g=Q(197523360,24380792381)
from products import compute,compute_map
def check():
    data=np.load(here/'seed.npz',allow_pickle=False)
    d=compute()
    F,X=make(d,compute_map(d))
    hosts=X['hosts']
    assert np.array_equal(data['hosts'],hosts)
    Y=direct.ordered(hosts)
    assert np.array_equal(X['C'],direct.count_seed(hosts).T)
    vec=np.zeros(F.shape[1],object)
    for j,(i,b) in enumerate(blocks()):
        v=data['U'+str(j)].astype(object)
        vec[i:i+v.size]=(v@v.T).ravel()
    assert j==38
    counts=np.add.reduceat(F.data.astype(object)*vec[F.indices],F.indptr[:-1])
    assert np.array_equal(counts,direct.psd(data,Y))
    U,M=direct.rank(6,1)
    m=data['co'].astype(object)
    degree=direct.sum_signed(U[Y&32767]+544*((Y>>15)&1),np.r_[-3*m[1:],7*m[1:]])
    assert np.array_equal(degree,120*((10*X['M1']-3*X['M0'])@m[1:]))
    S=2**40
    D=X['f'].sum(1);H=X['h'].sum(1)
    allv=[]
    for i,(c,e,r,s) in enumerate(X['C'].tolist()):
        obj=Q(100000*e+14000*r+5400*s-17*c,2100000)
        pen=Q(int(D[i]),42)-g+Q(1069,1000)*(Q(int(H[i]),210)-h)
        allv.append(obj+pen*m[0]/S+Q(degree[i],50400*S)+Q(counts[i],5040*S*S))
    print('Alternate max',max(allv),'index',allv.index(max(allv)))
    assert max(allv)==Q(-6451212340601808465952470913,13263556235424539102467494180500275200)
    assert allv.index(max(allv))==317
    print('Grouped vs ordered flags, labels and exact seed maximum PASS')
if __name__=='__main__':check()
