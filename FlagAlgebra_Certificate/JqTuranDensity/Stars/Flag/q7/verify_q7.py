"""Check the q = 7 link inequality and the scalar part of the proof.

Python 3.9+ standard library only. Run python verify_q7.py from any folder.
The JSON data are integers. No optimization package or numerical tolerance is used.
"""
import json
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
from math import prod
from pathlib import Path
from collections import defaultdict

def check(condition, message):
    if not condition:
        raise ArithmeticError(message)

def pairs(n):
    return [(i, j) for j in range(n) for i in range(j)]

def count(n):
    return n*(n-1)//2

def bit(i,j):
    return 1 << (count(max(i,j))+min(i,j))

def nonedge(g,i,j):
    return int(bool(g & bit(i,j)))

@lru_cache(None)
def reduced(r,n,g):
    # A bit equal to 1 represents a NONEDGE. Remove universal vertices
    # by placing them in the initial clique. Keep the rest up to isomorphism.
    remaining = [i for i in range(n) if any(nonedge(g,i,j) for j in range(n) if i!=j)]
    m = len(remaining)
    r += n-m
    if r>8:
        return None
    for c in combinations(remaining,9-r):
        if all(not nonedge(g,i,j) for i,j in combinations(c,2)):
            return None
    smallest=min(sum(bit(i,j)*nonedge(g,p[i],p[j]) for i,j in pairs(m))
                 for p in permutations(remaining))
    return r,m,smallest

def balanced_moment(key):
    # Probability on the balanced complete 8-partite graph.
    r,n,g=key
    parts=[]
    for i in range(n):
        for block in parts:
            if nonedge(g,i,block[0]):
                block.append(i)
                break
        else:
            parts.append([i])
    if sum(bit(i,j) for block in parts for i,j in combinations(block,2))!=g:
        return F(0)
    k=r+len(parts)
    return F(prod(8-i for i in range(k)),8**(r+n))

def psd(a):
    # Exact symmetric elimination. A zero diagonal must have a zero row.
    a=[list(map(F,row)) for row in a]
    while a:
        d=a[0][0]
        check(d>=0,"Negative pivot")
        if d==0:
            check(not any(a[0]),"Singular pivot with a nonzero row")
            a=[row[1:] for row in a[1:]]
        else:
            a=[[row[j]-row[0]*a[0][j]/d for j in range(1,len(a))] for row in a[1:]]

def matches(g,root,offset,flag):
    b,code=flag
    k=0
    for j in range(root,root+b):
        for i in range(j):
            h=i if i<root else i+offset
            if nonedge(g,h,j+offset)!=((code>>k)&1):
                return False
            k+=1
    return True

def verify_certificate():
    data=json.loads(Path(__file__).with_name("q7_certificate.json").read_text("utf-8"))
    scale=data["scale"]
    check(type(scale) is int and scale>0,"Invalid denominator")
    lam=F(data['numerator'],scale)
    R=defaultdict(F)

    def add(r,n,g,coeff):
        key=reduced(r,n,g)
        if key is not None:
            R[key]+=coeff

    # lambda*d + (9/49)*V - (6/7)*T
    # T is one specified open wedge of the nonedge graph.
    add(0,0,0,-lam/8+F(9,49*64))
    add(0,2,1,lam-F(9,49*4))
    add(0,3,3,F(9,49)-F(6,7))
    add(0,3,7,F(9,49))
    sizes=defaultdict(int)
    for r,a,u,op,flags,vec in data['blocks']:
        check(0<=r<=8 and 0<=a<=5 and 0<=u<1<<count(a),"Invalid root")
        check(all(0<=b<=5-a and 0<=w<1<<(count(a+b)-count(a)) for b,w in flags),
              "Invalid flag")
        k=len(flags)
        check(k>0 and len(vec)==count(k+1) and all(type(s) is int for s in vec),"Bad matrix")
        A=[[vec[count(max(i,j)+1)+min(i,j)] for i in range(k)] for j in range(k)]
        if op=='zero':
            check(r==0,"The zero factor must have an empty initial clique")
        else:
            psd(A)
        sizes[op if isinstance(op,str) else "cap"]+=1

        for j,(bj,_) in enumerate(flags):
            for i in range(j+1):
                bi=flags[i][0]
                n=a+bi+bj
                c=F(-A[j][i]*(1+(i!=j)),scale)
                if not c:
                    continue
                # A multiplier is a nonnegative scalar after fixing the roots.
                # The two flags use the same roots and independent further draws.
                if op=='one':
                    base,extra=F(1),0
                elif op in ('room','zero'):
                    base,extra=F(1),1
                elif op=='gap':
                    check(r==0,"Gap multiplier requires the full vertex space")
                    base,extra=F(155173,10**6),2
                else:
                    check(type(op) is int and 0<=op<a,"Bad cap multiplier")
                    base,extra=F(7,25),1
                check(n+extra<=5,"Pattern too large")
                # Enumerate only the unspecified bits of a labelled moment.
                for g in range(u,1<<count(n),1<<count(a)):
                    if not matches(g,a,0,flags[i]) or not matches(g,a,bi,flags[j]):
                        continue
                    add(r,n,g,c*base)
                    if not extra:
                        continue
                    for h in range(g,1<<count(n+extra),1<<count(n)):
                        if op=='gap' and not nonedge(h,n,n+1):
                            continue
                        if type(op) is int and not nonedge(h,op,n):
                            continue
                        add(r,n+extra,h,-c)

    check(sum(val*balanced_moment(key) for key,val in R.items())==0,
          "Residual does not vanish on balanced Turan graph")
    # Weighted stability gives |t_H - t_H^*| <= 11 * binom(|H|,2) * d.
    error=sum(11*count(r+n)*abs(v) for (r,n,g),v in R.items())
    print('Certificate blocks:',dict(sizes))
    print('Residual at the balanced graph: 0')
    print('Lambda =',lam,', error coefficient <=',error)
    check(error<F(1,100000),"Residual too large")
    check(lam+error<F(319,1000),"Link inequality not established")
    print('PASS: (6/7)T - (9/49)V <= (319/1000)d.')

def verify_constants():
    u,c,rho,p0=F(1,8),F(7,8),F(1,57),F(49,58)
    eps=c-p0+F(1,10**7)
    eta=2/(1+rho)
    A,B,C=F(5,28),F(9,49),F(6,7)
    ell,h,R,Z,L,omega,lam,kappa,gamma=map(F,(
        ".32",".5",".0278",".043",".5086",".104",".32",".33",".24"))
    # Elementary identities in the double-link lower bound and cancellation.
    check(eps==F(7,232)+F(1,10**7) and eps<F(".030173"),"deficit cap")
    check(A==4*c/49+(1-2*u)/7 and B==F(2,49)+F(1,7) and C==1-F(1,7),"coefficients")
    check(2*c*c/49-u*c/7==u*u and u*u==(c+u*u)*rho,"leading coefficient")
    check(eta*c*(1-rho)==2*p0 and eta*c==c+p0,"cancellation")
    check(c*(1-rho)**2==p0*(1-rho**2) and rho<ell,"stationarity")
    margins={}
    def positive(name,t):
        check(t>0,name)
        margins[name]=t
    for i,(l,r,s) in enumerate(((ell,R,F(".24")),(h,Z,F(".32")))):
        positive("preliminary bound "+str(i),s-(1-c+eps)/(1-l))
        for y in (r,s):
            positive("mass cap "+str(y),y*(2*(c-l)-c*y)-eps)
    positive('before normalization',2*(c-ell)-c*R-2*eps)
    positive('denominator',h-4*R)
    K=(2+c-eta*(h-3*R))/(h-4*R)
    positive('absorb square',4*K-2/ell)
    positive('P coefficient',eta*(c*(2-2*R-ell)-F(4,49))-2-2*eta*R-(4*K-1/ell)*R)
    positive('D coefficient',1-eta*L)
    positive('intermediate coefficient',eta*omega-(K+eta)*R)
    positive('link conversion',L-A-lam-kappa*eps)
    positive('link certificate',lam-F('.319'))
    positive('normalization order',lam-kappa*eps)
    positive('curvature',(C-B)*(1-2*u-F(1,7))-3*B*u)
    positive('rate',2*(F('.28')-u-eps)-gamma)
    positive('mass after deletion',1-Z-eps/gamma-(1-h)/F('.61'))
    def S(b,d):
        f=(1-2*u)*b*b+u+d-(1-b)**2/7
        return 2*(lam+2*kappa*d)*(b-u)-(C-B)*f+B*(3*u*b*b+u*u-4*u*b-2*u*d)
    check(F('.28')<1-Z-h<1-Z-ell<1-ell,"intermediate intervals")
    for b in (1-Z-h,1-Z-ell,1-ell):
        for d in (0,eps):
            positive('first '+str((b,d)),S(b,d)-omega*min(h-ell,b+h+Z-1))
    for b in (F('.28'),F('.61')):
        for d in (0,eps):
            positive('second '+str((b,d)),S(b,d)+lam*d-kappa*d*d)
    for label,v in margins.items():
        print(label, "floor(10^6 * margin) =", v*10**6//1)
    print("PASS:",len(margins),"strict rational inequalities.")
    # Theorem 1.3 uses the same near-equality bounds for every q >= 7.
    m=57
    gap=F(1,10**7*m**4)
    check(p0-gap>c-eps,"window for the induced copy")
    check(eta*c*(1-R)>1 and 1-eta*L>F(1,12000),"bounds for Z and D")
    check(1-2*R>F(1,2) and c-eps-3*R>F(3,4),"first three draws")
    check(32*m**4*gap<F(1,100)**2,"stopping probability")
    check(96*12000*m**4*gap<F(1,8),"bad triples")
    print("PASS: order-seven estimates for Theorem 1.3.")
    check(6*57*56*49//6==p0*(57**3-57),"construction")
    print("The symbolic proof uses these checks. The program does not formalize the proof.")

if __name__=='__main__':
    verify_certificate()
    verify_constants()

