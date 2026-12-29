from verify import *
def cross(Y):
    idx,n=rank(4,0); assert n==11
    edges=np.array([a.bit_count()for a in range(8)])
    # last three indices 4,5,6
    r=edges[((Y>>14)&1)+((Y>>18)&6)]
    cl=idx[Y&63]
    base=11*np.arange(Y.shape[1])
    table=np.bincount((cl+base+r*11*Y.shape[1]).ravel(),minlength=4*11*Y.shape[1]).reshape(4,-1,11)
    first=edges[Y&7]
    pairs=np.bincount((first+4*np.arange(Y.shape[1])+4*r*Y.shape[1]).ravel(),minlength=16*Y.shape[1]).reshape(4,-1,4)
    assert np.array_equal(pairs,pairs.transpose(2,1,0))
    idx,n=rank(5,0);assert n==34
    p=idx[Y&1023]+34*np.arange(Y.shape[1]);bit5=(Y>>20)&1
    Q=np.bincount((p+bit5*n*Y.shape[1]).ravel(),minlength=2*Y.shape[1]*n).reshape(2,-1,n)
    return table,pairs,Q
Qbig=9*10**16
def amp(Y,poly):
    table,pairs,Q2=cross(Y)
    r=[]
    for a,b,c,h in poly:
        r.append([3*h-(a*j+3*b*(j==2)+3*c*(j==3))*10**8 for j in range(4)])
    H=np.array(r,dtype=object)
    C=[]
    # 3+4
    tab=table.astype(object).reshape(4,-1)
    C.append((H@tab).reshape(len(poly),Y.shape[1],11).transpose(1,0,2).reshape(Y.shape[1],-1)*300000000)
    # 3+3
    for i in range(len(poly)):
        v=(H[i]@pairs.transpose(1,0,2).astype(object))@H[:i].T
        C.append(v)
    # 2+5
    for a,b,c,h in poly:
        if b or c:continue
        C.append((h*Q2.sum(0).astype(object)-a*100000000*Q2[1].astype(object))*900000000)
    return np.column_stack(C)
