"""Numerical exploration; final profile proof uses Bernstein or interval arithmetic."""
from root_patterns import *
import numpy as np
from scipy.optimize import differential_evolution
ELL=.061731041963
def gaps(vals,rho=.0001,emin=.291):
    a,b,c=vals[:3];d=1-a-b-c;w=(a,b,c,d);q=vals[3:];A,B,C,D=q
    sq=sum((u-r)**2 for u,r in zip(w,R))
    e=rho-sq
    distances=[mistakes(i,w,q) for i in range(4)]
    # Both phantom terms require nonedges among two C or B vertices.
    inside=max(0,emin-2*(a*b+b*c+c*d)-2*max(0,e))
    nb=max(0, inside-b*b*(2*B-B*B)-c*c*(2*C-C*C))
    corr=30*min(a*d*d*A*D**2, a*a*d*A**2*D)*nb
    values=[poly_value(i,w,q)+corr for i in range(4)]
    top=180*a*a*b*c*d*d
    upper=top*2/(6*a)-values[0]
    return max(max(values)-40*max(0,e), ELL-upper-20*max(0,e)), min(distances),e
if __name__=='__main__':
    for delta in (.05,.06):
        def fun(v):
            p,dist,e=gaps(v);return p+160*max(0,-e)+4*max(0,delta-dist)
        ans=[]
        for seed in range(4):
            r=differential_evolution(fun,[(.3233,.3434),(.1566,.1767),(.1566,.1767)]+[(0,1)]*4,seed=seed,maxiter=320,popsize=9,workers=1)
            print(delta,r.fun,np.round(r.x,5),gaps(r.x),flush=True)
