from tables import *
def extra(Y):
    mask=(Y&63)==63
    T=np.array([-1]*16)
    for j in range(4):T[15^(1<<j)]=j;T[1<<j]=5+j
    T[15]=4;T[0]=9
    u=T[(Y>>6)&15];v=T[(Y>>10)&15];w=T[(Y>>15)&15]
    good=(u//5==v//5)^(u%5==v%5)
    err=mask&(u>=0)&(v>=0)&(((Y>>14)&1)!=good)
    bad=mask&(u<0)
    out=dict(err=err.sum(0),bad=bad.sum(0),k4=mask.sum(0))
    for name,z in [('full',w==4),('none',w==9),('30',(w<4)&(w>=0)),('10',(w>=5)&(w<9)),('legal',w>=0)]:
        out[name+'e']=(err&z).sum(0);out[name+'z']=(bad&z).sum(0);out[name+'k']=(mask&z).sum(0)
    pos,num=rank(6,1)
    tag=pos[Y&32767]+np.arange(Y.shape[1])*num
    cot=tag+(((Y>>15)&1)*num*Y.shape[1])
    M=np.bincount(cot.ravel(),minlength=num*Y.shape[1]*2).reshape(2,-1,num)
    out['M1']=M[1];out['M0']=M.sum(0)
    return out
