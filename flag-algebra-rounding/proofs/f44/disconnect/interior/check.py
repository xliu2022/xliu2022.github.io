from pairloss import *
from rows import charges
h=Q(720,7619)
g=Q(197523360,24380792381)
b=Q('.274')
U=Q(24,20**4)
fees=[3659,3586,3510,3430,3347,3261,3172,3079,2983,2883,2780,2674,2564,2451,2334,2214,2090,1962,1830,1695,1556,1413,1267,1105,924]
def ceil(z,k=10**8):return Q(-(-z*k//1),k)
def poly(v,x):return sum(a*x**j for j,a in enumerate(v))
def gap(q,x):return 2*q[0]-poly(q,x)
def calcbox(C,J,E,r):
    w=(1+r)/20;z=(1-r)/20
    error=10*6*216*w**3
    mass=Q(60*312,20**3)+Q('1.89')*(10*r+5*r**2+r**3)
    H=Q('.0945')-mass*(r/20)**2-error*E
    d=Q(fees[-(-r*200//1)-1],100)
    alpha=630-2304*b-(630*((1+r)**4-1-4*r)+216*b*((1+r)**5-1-5*r))/20
    rho=((Q('5.4')+432*w**2+4*b*1440*w**3)*E/U+(1+r)**4*(1+9*b*(1+r))/24+20*b*(1+r)**5/120)
    # r0 <= rho / d + (1-alpha/d) min(k1,((1+r0)/2)^20)
    k1=(1-Q('.025')/(1+r))**20
    v=Q(1)
    for k in range(12):v=min(v,ceil((rho+(d-alpha)*min(k1,((1+v)/2)**20))/d))
    assert v<Q('.174') and d>0 and alpha<0
    # 1-exp(-u) <= v+u^8/8!
    t=Q('.6')
    for k in range(13):t=min(t,ceil((v+t**8/factorial(8)+t*t/2-t**3/6+t**4/24)))
    D=ceil(w*t);Z=2*D
    mu=ceil(E/(8*z-D))
    assert 0<8*z-D and mu<z and w+mu<Q('.06') and D<Q('.01')
    ret=[]
    for j in [4,9,1]:
        W=[]
        for k in [5,6]:
            p=k-2
            base=min(gap(q,r)for q in J[j,k])/20**p
            f,s=C[j,k]
            L,Y=[poly(q,r)/20**(p-1) for q in f]
            one=Z*L
            if j==1:one=min(one,Z*Y+2*mu*L)
            two=Z**2*poly(s,r)/20**(p-2)
            high=sum(comb(p,i)*(2*Z)**i for i in range(3,p+1))
            W.append(base-p*one-comb(p,2)*(two+2*E)-high)
        ret.append(min(W[0]+5*t0*W[1]for t0 in [Q('.27'),b]))
    return H,v,D,min(ret)
def sweep(C,J,K=Q('.000125'),P=4):
    assert K/P<(Q('.125')/20)**2
    rows=[]
    for i in range(1,126):
        r=Q(i,1000)
        E=K-P*((r-Q('.001'))/20)**2
        if E<0:break
        row=calcbox(C,J,E,r)
        rows.append((*row,i))
    vals=[op(rows,key=lambda x:x[i]) for i,op in enumerate([min,max,max,min])]
    print([['%.9g'%float(a)for a in v]for v in vals],flush=True)
    return vals

def tags():
    # Entries are extension codes, allowing arbitrary permutation of the new points.
    p3={ (0,2),(0,4),(2,4),(0,2,7),(0,4,7),(2,4,7),
        (1,3,5),(1,3,7),(1,5,7),(3,5,7),(3,3,5),(3,5,5) }
    T=[{3,5,6},{1,2,4,5,6},set(),set()]
    def edge(a,b):return abs(a-b)==1 or max(a,b)==5
    for k in [5,6]:
        for p in permutations(range(k)):
            x,y,z=p[:3]
            r=(edge(x,y),edge(x,z),edge(y,z))
            if list(r)!=sorted(r,reverse=True):continue
            u=tuple(sum((1<<i)*edge(p[i],j) for i in range(3))for j in p[3:])
            if tuple(sorted(u))!=u:continue
            n=sum(r)
            if n<2:
                classes=([{3},{5},{6}] if n==0 else [{1,2},{4},{5,6}])
                assert (k==5 or u[2]==7) and len({i for a in u[:2]for i,C in enumerate(classes)if a in C})==2
            if n==2:assert u in p3
            if n==3:
                assert k==6 and 0<sum(v in {1,2,4}for v in u)<3
                if len(set(u))==3:assert u in {(1,3,5),(2,3,6),(4,5,6)}
            if len(set(u))<len(u):
                assert k==6
                i=next(a for a in range(3) if u.count(u[a])==1)
                assert sum(edge(p[3+i],p[3+j]) for j in range(3)if j!=i)==1
    for m,t in [(4+80*b,80*b),(80*b,80*b-40*b*Q(32,81))]:
        assert 4*m**3/(27*t**2)<Q('5.4')
    assert 40*b*Q(3,8)<Q('5.4')
    # candidate proportion and minimum degree
    x=Q(60,71);y=1-x;hB=h-(Q('.040859')-g)*y/(6*x)
    assert x**5*Q('.09428')+5*x*y**4*hB>Q('.040859') and Q('.09428')*x**4>4*y**3*hB
    a=Q('.84462')
    assert a/(20*(1-a))>Q('.27') and x/(20*y)<b
    assert g+5*y/x*h>h and 5*(1-a)/a+5<Q('5.92')
    assert (10*h+3*Q('5.92'))*Q('.025')<5*h
    assert sum(1 for _ in fees)==25
if __name__=='__main__':
    tags()
    C=calc()
    J={a:ideal(a[1],a[0])for a in C}
    R=sweep(C,J)
    assert R[0][0]>Q('.09428') and R[3][3]>Q('.0011')
    assert charges()==dict(zip(range(5,126,5),fees))
    print('PASS')
