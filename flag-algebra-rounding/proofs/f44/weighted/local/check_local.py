from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'disconnect'/'interior'))
from pairloss import *
from rows_new import charges
U=Q(24,20**4)
b=Q(300,1069)
fees=[3697,3623,3547,3467,3384,3298,3208,3116,3019,2920,2817,2710,2600,2487,2370,2249,2124,1996,1864,1729,1589,1446,1299,1139,957,770]
def ceil(z,k=10**8):return Q(-(-z*k//1),k)
def poly(v,x):return sum(a*x**j for j,a in enumerate(v))
def gap(q,x):return 2*q[0]-poly(q,x)
def calcbox(C,J,E,r):
    w=(1+r)/20;z=(1-r)/20
    d=Q(fees[-(-r*200//1)-1],100)
    alpha=630-2304*b-(630*((1+r)**4-1-4*r)+216*b*((1+r)**5-1-5*r))/20
    rho=((Q('5.44')+432*w**2+4*b*1440*w**3)*E/U+(1+r)**4*(1+9*b*(1+r))/24+20*b*(1+r)**5/120)
    k1=Q('.91')**20/(1-r**2)
    v=Q(1)
    for k in range(12):v=min(v,ceil((rho+Q('.05')+(d-alpha)*min(k1,((1+v)/2)**20))/d))
    assert v<Q('.26')
    row_cap=v
    v=Q('.26')
    t=Q('.6')
    for k in range(18):t=min(t,ceil((v+t**8/factorial(8)+t*t/2-t**3/6+t**4/24)))
    D=ceil(w*t)
    mu=ceil(E/(8*z-D))
    R=r+29*mu
    Z=2*(D+mu)
    assert 8*z-D>2*(D+mu) and R<Q('.2') and D<Q('.018')
    ret=[]
    for j in [4,9,1]:
        W=[]
        for k in [5,6]:
            p=k-2
            base=min(gap(q,R)for q in J[j,k])/20**p
            f,s=C[j,k]
            one=Z*poly(f[0],R)/20**(p-1)/2
            two=Z**2*poly(s,R)/20**(p-2)/3
            high=sum(comb(p,i)*(2*Z)**i/(i+1) for i in range(3,p+1))
            W.append(base-p*one-comb(p,2)*(two+E)-high)
        ret.append(W[0]+5*b*W[1])
    return row_cap,D,min(ret)
def sweep(C,J,K,P):
    rows=[]
    for i in range(1,131):
        r=Q(i,1000)
        # Maximize E0 - (r_lo-R0)/350 over R0 <= r_lo and E0+P(R0/20)^2<=K
        x=r-Q('.001'); a=min(x,Q(200,P*350))
        E=K-P*(a/20)**2-(x-a)/350
        if E<0:break
        row=calcbox(C,J,E,r)
        rows.append((*row,i,E))
    vals=[op(rows,key=lambda x:x[i]) for i,op in enumerate([max,max,min])]
    print(float(K),[['%.9g'%float(a)for a in v]for v in vals],flush=True)
    assert vals[-1][2]>Q('.0008')
    assert K-P*(Q('.13')/20)**2<=0
    # R <= R0+350E0, a concave quadratic in R0 upon using the budget.
    # If P=4 the range ends at .13, otherwise use the unconstrained maximum.
    if P==4:
        assert K==Q('.000169') and 350*P*Q('.13')<200
    else:
        a=Q(200,P*350)
        assert a+350*(K-P*(a/20)**2)<Q('.13')
    return vals

def constants():
    c=Q('1.069')
    assert 10*b*c==3
    for m,t in [(4+80*b,80*b),(80*b,80*b-40*b*Q(32,81))]:
        assert 4*m**3/(27*t**2)<Q('5.44')
    assert 40*b*Q(3,8)<Q('5.44')
    # Batch costs, diameter and possible loss of degree.
    w=Q('.87')/20
    a=Q('1e-7')
    assert 5*c*U*Q('.05')-3*(10*c+15)*a>2*Q('1e-5')
    assert w*Q('.26')/100>a
    assert (350*Q('1.99')*w)**2>800
    assert Q('.000195')/(Q('1.99')*w*Q('.26'))<Q('.01')
    assert 10*w>Q('.1')
    assert Q('.74')*Q('.6')>Q('.26')
    # Substitution and joint excess.
    assert (c-Q('.7'))*Q(9,720000)*20*Q('.94')>Q('.00008')
    assert Q('.06')*Q('1.104')<c
    assert Q('.06')**5+Q('.16')**6<Q('.84')**6
    assert (Q('.040858428')-Q('.0408541203371268'))*Q('.06')**5/Q('.84462')**6<Q('1e-11')

if __name__=='__main__':
    constants()
    C=calc()
    J={a:ideal(a[1],a[0])for a in C}
    for u,p in [(169,4),(180,5),(195,8)]:
        sweep(C,J,Q(u,10**6),p)
    assert charges()==dict(zip(range(5,131,5),fees[:26]))
    print('LOCAL PASS')
