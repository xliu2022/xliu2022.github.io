"""Check the three finite templates, distinguishing rooted graphs and curvature."""
from itertools import combinations, product
from math import comb, factorial, prod
from pathlib import Path
import json
import subprocess

import networkx as nx
import numpy as np
from sage.all import AA, QQ, PolynomialRing, NumberField, matrix, vector

from face import ROOT, DENSITY, read_certificate
from models import parameters


def floor_decimal(x,places=14):
    n=int((x*10**places).floor())
    if n<0: return '-'+f'{(-n)//10**places}.{(-n)%10**places:0{places}d}'
    return f'{n//10**places}.{n%10**places:0{places}d}'


def model(case):
    if case!=41:
        field,alpha,masses,adj,beta=parameters(case)
        return field,alpha,masses,adj,beta
    R=PolynomialRing(QQ,'a');poly=R([1,-8,14,-12,6])
    alpha,=[u for u,e in poly.roots(AA) if QQ(167)/1000<u<QQ(168)/1000]
    field=NumberField(poly,'a');a=field.gen()
    adj=[[int(i//5==j//5 and (i-j)%5 in (0,1,4)) for j in range(10)] for i in range(10)]
    return field,alpha,[a/5]*5+[(1-a)/5]*5,adj,None


def mask(adj,colors):
    return sum(int(adj[x][colors[i]])<<(comb(j,2)+i) for j,x in enumerate(colors) for i in range(j))


def occupancy(n,m):
    for bars in combinations(range(n+m-1),m-1):
        points=(-1,*bars,n+m-1)
        yield [v-u-1 for u,v in zip(points,points[1:])]


def corner(case,field,masses,adj,lookup):
    edges=json.loads((DENSITY/'targets.json').read_text())[str(case)]
    target=int(lookup[sum(1<<(comb(int(j),2)+int(i)) for i,j in edges)])
    m=len(masses);value=field(0);grad=vector(field,m);hess=matrix(field,m,m)
    for ns in occupancy(6,m):
        colors=[i for i,s in enumerate(ns) for _ in range(s)]
        if int(lookup[mask(adj,colors)])!=target:continue
        term=(factorial(6)//prod(factorial(k) for k in ns))*prod(w**k for w,k in zip(masses,ns))
        vector1=vector(field,[k/w for k,w in zip(ns,masses)])
        value+=term;grad+=term*vector1
        hess+=term*(vector1.column()*vector1.row()-matrix.diagonal(field,[k/w**2 for k,w in zip(ns,masses)]))
    T=matrix(field,m,m-1,lambda i,j:int(i==j)-int(i==m-1))
    assert (T.transpose()*grad).is_zero()
    return value,-T.transpose()*hess*T


def anchor(case,weights,adj):
    # A pair of edges, a pair of three-vertex paths, or a four-vertex path plus isolate.
    colored={9:(0,1,2,3),41:(0,1,2,5,6,7),42:(0,1,2,3,4)}[case]
    m=len(weights);n=len(colored);root=mask(adj,colored)
    G=nx.from_numpy_array(np.array(adj))
    autos=list(nx.algorithms.isomorphism.GraphMatcher(G,G).isomorphisms_iter())
    orbit={tuple(p[i] for i in colored) for p in autos}
    placements=[]
    def assign(c):
        if len(c)==n:
            placements.append(tuple(c));return
        j=len(c)
        for h in range(m):
            if all(adj[h][g]==((root>>(comb(j,2)+i))&1) for i,g in enumerate(c)):
                assign(c+[h])
    assign([])
    assert orbit==set(placements)
    signatures=[sum(adj[h][j]<<i for i,j in enumerate(colored)) for h in range(m)]
    assert len(set(signatures))==m
    if case==42:
        assert all(weights[p[i]]==weights[i] for p in autos for i in range(m))
    if case==41:
        for p in autos:
            assert all((p[i]//5==p[j]//5)==(i//5==j//5) for i in range(m) for j in range(m))
    h=sum(prod(weights[i] for i in c) for c in placements)
    return root,placements,signatures,h


def check_template(case,directory):
    folder,info,bases=read_certificate(case)
    field,alpha,weights,adj,_=model(case)
    R=PolynomialRing(QQ,'t')
    real=lambda x:R(x.list())(alpha)
    root,placements,sigs,h=anchor(case,weights,adj)
    assert real(h)>0 and sum(weights)==1 and all(real(x)>0 for x in weights)
    m=len(weights);lookup=np.memmap(directory/'map8.bin',mode='r',dtype='u2')
    support=set()
    for counts in occupancy(8,m):
        colors=[i for i,n in enumerate(counts) for _ in range(n)]
        support.add(int(lookup[mask(adj,colors)]))
    assert sorted(support)==info['eq']
    spec=directory/f'template{case}.txt'
    spec.write_text(str(m)+'\n'+'\n'.join(' '.join(map(str,row)) for row in adj)+'\n'+' '.join(map(str,sorted(support)))+'\n')
    extension=subprocess.check_output([directory/'extensions',spec,DENSITY/'hosts.g6',directory/'map8.bin'],text=True)
    total,admitted=map(int,extension.split())
    assert total==256*len(support)
    six=np.memmap(directory/'map6.bin',mode='r',dtype='u2')
    value,H=corner(case,field,weights,adj,six)
    if case==9:
        assert real(value)==(25*AA(10).sqrt()-70)/54
    elif case==41:
        assert real(value)==(80*AA(10).sqrt()-224)/375
    else:
        assert R([-321696484375,16034597829900,-354375530135280,2812914500525136])(value)==0
        assert QQ(6572675)/10**8 < real(value) < QQ(6572676)/10**8
    minors=[real(H[:j,:j].det()) for j in range(1,m)]
    print('Template',case,'parts',[round(float(real(x)),8) for x in weights],'extension',total,admitted,'Hessian minors',[round(float(x),8) for x in minors],flush=True)
    assert all(v>0 for v in minors)
    return dict(parts_floor=[floor_decimal(real(x)) for x in weights],density_floor=floor_decimal(real(value)),
                root_mask=root,root_vertices=len(placements[0]),root_coloring=placements[0],
                root_placements=len(placements),neighbourhood_masks=sigs,
                labelled_root_probability_floor=floor_decimal(real(h)),all_zero_eight_hosts=len(support),
                checked_nine_extensions=total,admitted_nine_extensions=admitted,
                constrained_gradient_zero=True,negative_hessian_principal_minors_floor=[floor_decimal(v,15) for v in minors])
