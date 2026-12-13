"""First-layer repair with a variance bound on masses and sparsity of the defect graph."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import argparse,json
from root_polynomials import upper_sqrt
R=Path(__file__).resolve().parent
def bern(s,k,h):
    return F(comb(4-s,h-k),comb(4,h)) if 0<=h-k<=4-s else F(0)
def split(v):
    vals=[v]
    while len(vals[-1])>1:vals.append([(a+b)/2 for a,b in zip(vals[-1],vals[-1][1:])])
    return [a[0] for a in vals],[a[-1] for a in vals[::-1]]
def patches(A):
    boxes=[A]
    for _ in range(2):
        new=[]
        for B in boxes:
            for C in zip(*[split(row) for row in B]):
                new.extend([list(zip(*v)) for v in zip(*[split(list(t)) for t in zip(*C)])])
        boxes=new
    return [[t for row in B for t in row] for B in boxes]
def verify(f,e,eta,delta):
    s=upper_sqrt(eta);rem=(1+9*s)**4-1-36*s
    poly=defaultdict(dict)
    for r in (R/f'F{f}-pair.tsv').read_text().splitlines():
        i,j,*v=map(int,r.split());n=tuple(v[:9]);a,k,b,l,m=v[9:]
        G=poly[i,j].setdefault(n,[[F(0) for t in range(5)] for h in range(5)])
        for h,t in product(range(5),repeat=2):G[h][t]+=m*bern(a,k,h)*bern(b,l,t)
    res={}
    for ij,terms in poly.items():
        vals={n:sum(patches(B),[]) for n,B in terms.items()}
        low=[]
        for v in zip(*vals.values()):
            center=sum(v)*F(1,9**4);g=[sum(t*n[i] for n,t in zip(vals,v))*F(1,9**3) for i in range(9)]
            avg=sum(g)/9;err=upper_sqrt(eta*sum((t-avg)**2 for t in g))+sum(map(abs,v))*rem/9**4
            low.append(center-err)
        res[ij]=[min(low)]
    for which,size,power in [('sensitivity',5,3),('double',6,2)]:
        sens=defaultdict(lambda:defaultdict(int))
        for r in (R/f'F{f}-{which}.tsv').read_text().splitlines():
            z=tuple(map(int,r.split()));sens[z[:2]][z[2:size]]+=z[-1]
        for ij in res:res[ij].append(max(sens[ij].values())*(F(1,9)+s)**power)
    # Use the nonadjacent pair as the reference, charging any excess in the
    # other pair type to its own baseline before averaging over defective pairs.
    C1=res[0,4][1];C2=res[0,4][2]
    B=min(b-4*delta*max(0,c1-C1)-8*delta**2*max(0,c2-C2) for b,c1,c2 in res.values())
    net=B-12*e-2*C1*(delta+2*e/delta)-(2*C2+4*delta)*(delta**2+6*e)
    return {'types':{str(k):[str(t) for t in v] for k,v in res.items()},'gain_per_e':str(30*net),'decimal_gain_per_e':float(30*net),'eps':str(e),'eta':str(eta),'degree':str(delta)}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('case',type=int);p.add_argument('eps',type=int);p.add_argument('mass',type=int);p.add_argument('degree',type=int);a=p.parse_args()
    z=verify(a.case,F(a.eps,10**6),F(a.mass,10**6),F(a.degree,10**6));print(json.dumps(z,indent=2));raise SystemExit(int(F(z['gain_per_e'])<=0))
