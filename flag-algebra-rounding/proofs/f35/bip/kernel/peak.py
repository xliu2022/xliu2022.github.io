from bern import *
x,h=sy.symbols('x h')
w=(1-x)/3;v=x*(1-h);W=Q(45,8)*x**4*(1-x)**2
g=Q(45,8)*(6*w**4*(1-2*w)**2+6*w**2*x*v*(1-v-w)**2)+W*h**2*(1-h)
b=Q('.06592374733');half=Q(2,15);z=Q(1,7)
main=(Q('.256'),Q('.298'))
low=(Q('.04'),Q('.08'));high=(Q('.08'),Q('.23'))
def sign(a,P):
    T=[main,a]
    G=box(core(b-P,[x,h]),T)
    L=box(core(sy.diff(P,x),[x,h]),T)
    Y=box(core((1 if a[1]==z else -1)*sy.diff(P,h),[x,h]),T)
    cnt=[0,0,0]
    def rec(C,A,B,n):
        if C.min()>0:cnt[0]+=1;return
        if A.min()>0 or A.max()<0:cnt[1]+=1;return
        if B.min()>0:cnt[2]+=1;return
        assert n<72
        for t in zip(*(halve(g,n%2)for g in (C,A,B))):rec(*t,n+1)
    rec(G,L,Y,0)
    print('sign',a,cnt)
def run():
 for i,j in [(low,('.256','.264')),(high,('.263','.298'))]:
    prove('strict concavity',-sy.diff(g,x,2),[x,h],[(Q('.235'),Q('.325')),i])
    prove('left',sy.diff(g,x).subs(x,Q(j[0])),[h],[i])
    prove('right',-sy.diff(g,x).subs(x,Q(j[1])),[h],[i])
    prove('mean-missing at .227',sy.diff(g,x).subs(x,Q('.227')/(1-h)).together().as_numer_denom()[0],[h],[i])
    prove('mean-missing at .250',-sy.diff(g,x).subs(x,Q('.25')/(1-h)).together().as_numer_denom()[0],[h],[i])
 for y in main:prove('end',b-g.subs(x,y),[h],[(low[0],high[1])])
 prove('h<1/8',b-g,[x,h],[main,(low[0],Q(1,8))])
 C=Q('.0412')
 prove('rank8',b-g+C*W*h**3*(8*h-1),[x,h],[main,(Q(1,8),half)])
 sign((half,z),g-C*W*h**3*(1-7*h))
 sign((z,high[1]),g)
 print('factor',sy.factor(sy.diff(g,x).subs(h,z)))
if __name__=='__main__':run()
