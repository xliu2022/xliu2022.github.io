"""Exact construction densities and their first derivatives on the eight-vertex hosts."""
from itertools import combinations
from math import comb, factorial, prod
import json
import numpy as np
from sage.all import AA, QQ, ZZ, NumberField, PolynomialRing, matrix, vector
from products import ROOT

def edge(i,j):
    return 1 << (comb(max(i,j),2) + min(i,j))

def masks(n):
    name = 'hosts.g6' if n == 8 else f'h{n}.g6'
    graphs = (ROOT/name).read_bytes().splitlines()
    return np.array([sum(((g[1+i//6]-63) >> (5-i%6) & 1) << i
                         for i in range(comb(n,2))) for g in graphs],dtype='i8')

def parameters(case):
    polynomials = {9:([1,0,-528,0,504,0,1728,0,1296],43,44),
                   11:([-7,90,-312,384,-39,54],121,122),
                   20:([-8,66,-185,207,-75,27],262,263),
                   42:([-98,540,-1026,675],506,507),
                   57:([-13,142,-341,248,-33,162],126,127)}
    ring = PolynomialRing(QQ,'x')
    coeff,lo,hi = polynomials[case]
    p = ring(coeff)
    root, = [v for v,mul in p.roots(AA) if QQ(lo)/1000 < v < QQ(hi)/1000]
    field = NumberField(p,'a'); a = field.gen()
    parts, adjacency = None, None
    if case==9:
        b=(1080*a**7+1476*a**5+450*a**3-489*a+32)/64
        c=b+a
        parts=[b*c,b*(1-c),(1-b)*c,(1-b)*(1-c)]
        adjacency=[[int(i^j==1) for j in range(4)] for i in range(4)]
    elif case==42:
        r=-(95850*a**4+24858*a**3-182556*a**2+51839*a+8225)/14137
        c=1/(1+3*r+3*a)
        parts=[r*c]*3+[a*c]*3+[c]
        adjacency=json.loads((ROOT/'template42.json').read_text())
        assert adjacency==list(map(list,zip(*adjacency)))
    elif case==11:
        b=2*(8*a**3-3*a**2)/(9*a**4-12*a**3+24*a**2-12*a+1)
    elif case==20:
        b=4*(2*a**3-a**2)/(9*a**4-21*a**3+29*a**2-15*a+2)
    elif case==57:
        b=3*(9*a**4-4*a**3)/(27*a**4-20*a**3+17*a**2-10*a+1)
    embed=lambda v:ring(v.list())(root)
    if parts is None:
        assert 0<embed(b)<1 and 0<root<1
        return field,root,parts,adjacency,b
    assert sum(parts)==1 and all(embed(v)>0 for v in parts)
    return field,root,parts,adjacency,None

def construction(case, directory, info, target):
    H,root,masses,adj,beta=parameters(case)
    a=H.gen(); n=8
    hs=masks(n)
    if masses is not None:
        index=np.memmap(directory/'map8.bin',mode='r',dtype='u2')
        weights={}
        for bars in combinations(range(n+len(masses)-1),len(masses)-1):
            stops=(-1,*bars,n+len(masses)-1)
            sizes=[j-i-1 for i,j in zip(stops,stops[1:])]
            sides=[s for s,q in enumerate(sizes) for _ in range(q)]
            mask=sum(edge(i,j) for j in range(n) for i in range(j) if adj[sides[i]][sides[j]])
            h=int(index[mask]); ways=factorial(n)//prod(factorial(q) for q in sizes)
            w=ways*prod(m**q for m,q in zip(masses,sizes))
            if case==9:
                derivatives=[w*(sizes[i]/masses[i]-sizes[3]/masses[3]) for i in range(3)]
            else:
                derivatives=[w*(sum(sizes[i:i+3])/masses[i]-3*sizes[6]/masses[6]) for i in (0,3)]
            values=[w,*derivatives]
            if h not in weights:weights[h]=values
            else:weights[h]=[v+s for v,s in zip(weights[h],values)]
    else:
        orbits=np.loadtxt(directory/'orbit8.txt',dtype='i8')
        ecount=[int(s).bit_count() for s in hs]; weights={}; forms={}
        for cl in range(1<<n):
            clique=[i for i in range(n) if cl>>i&1]; indep=[i for i in range(n) if not cl>>i&1]
            q=len(clique); cross=q*(n-q)
            cm=sum(edge(i,j) for i,j in combinations(clique,2))
            im=sum(edge(i,j) for i,j in combinations(indep,2))
            for h0 in np.flatnonzero(((hs&cm)==cm)&((hs&im)==0)):
                h=int(h0);e=ecount[h]-comb(q,2)
                if (q,e) not in forms:
                    w=beta**q*(1-beta)**(n-q)*a**e*(1-a)**(cross-e)
                    forms[q,e]=(w,w*(q/beta-(n-q)/(1-beta)),w*(e/a-(cross-e)/(1-a)))
                vals=[int(orbits[h])*v for v in forms[q,e]]
                if h not in weights:weights[h]=vals
                else:weights[h]=[s+v for s,v in zip(weights[h],vals)]
    eq=sorted(weights)
    assert eq==info['eq']
    W=matrix(H,[weights[h] for h in eq]); count=vector(H,[int(target[h]) for h in eq])
    means=list(vector(H,[1]*len(eq))*W)
    assert means==[1]+[0]*(W.ncols()-1)
    induced=list(count*W/28)
    assert all(z==0 for z in induced[1:])
    value=induced[0]
    omit=sorted(set(eq)-set(info['rows']))
    assert len(set(info['rows']))==len(info['rows']) and set(info['rows'])<=set(eq)
    assert W[[eq.index(h) for h in omit],:].det()!=0
    p=PolynomialRing(QQ,'x')(info['poly'])
    lo,hi=map(QQ,info['interval'])
    theta,=[v for v,m in p.roots(AA) if lo<v<hi]
    generator,=[v for v,m in p.change_ring(H).roots() if PolynomialRing(QQ,'x')(v.list())(root)==theta]
    polynomial=PolynomialRing(QQ,'x')
    assert polynomial([QQ(s) for s in info['target']])(generator)==value
    powers=matrix(QQ,[(generator**j).list() for j in range(p.degree())]).T
    coeff=matrix(QQ,[w.list() for w in W.column(0)]).T
    reduced=powers.solve_right(coeff); assert powers*reduced==coeff
    numer=reduced*reduced.denominator()
    return theta, np.array([int(x) for x in numer.T.list()],dtype=object).reshape(len(eq),p.degree())
