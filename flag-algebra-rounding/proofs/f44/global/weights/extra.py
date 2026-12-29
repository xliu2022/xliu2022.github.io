from define import *
def lambdas(L):
    P=Q('0.039')/h+Q('0.429')*L if L<Q('.6') else g/h+L
    U=Q('0.040855')/h
    B=g/h+(U-g/h)*(1-L/Q('1.1'))
    return P,B
def ext2(t,L,cap):
    P,B=lambdas(L);u=cap/(1-cap)
    d=B+L-P
    c=6+L-6*P+u*d+Q('.1')
    m=Counter(t);a=Q(720,prod(factorial(z) for z in m.values()))
    z=coeff(t,L,Q(0))+(P-g/h-L)*a
    for i,r in m.items():
        if r<2:continue
        n=sum(adjacent(i,k) for k in t)
        v=6-r
        # (x_i-N_i/9)^2 times [(c-du)x_i^3 y_i-cu x_i^2 y_i^2]
        for j in [1,2]:
            k=v-j
            if 0<=k<=2:
                from math import comb
                z+=((c-d*u) if j==1 else -c*u)*Q(a,comb(6,r))*Q(comb(n,k),comb(v,k))*comb(2,k)*Q(-1,9)**k
    return z
