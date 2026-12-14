"""All constants entering the proofs are checked with integers or rational intervals."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod
from pathlib import Path
import json
import numpy as np
import marker_prices as mp

L = F(345600,7174453)
U = F(4830250357321271604764341340279,100273143182115802266829062144000)
UNIT = 630*90*40320*2**92
u = F(1,27)
b = F(513,10**6)
a = 1-b
E0 = F(76,100000)
XI = F(7,50000)
THETA = F(52,133)
F_EDGES = ((0,1),(0,2),(1,3),(2,3),(0,4),(1,5))

def up(x, grid=10**12):
    return F(-(-x.numerator*grid//x.denominator),grid)

def sqrt_up(x, grid=10**12):
    k=isqrt(x.numerator*grid**2//x.denominator)
    return F(k if k*k*x.denominator==x.numerator*grid**2 else k+1,grid)

def penalties(path):
    rows=path.read_text().splitlines()
    assert int(rows[0])==12005168
    beta=[F(86613583,10**9),F(101083645,10**9)]
    ans=[]
    for k in range(2):
        caps=[];zero=False
        for line in rows[1:]:
            j,n,host,n13,n2,g0,g13,g2=line.split()
            if int(j)!=k:continue
            v=int(n); ns=[int(n13),int(n2)]; gaps=list(map(int,(g0,g13,g2)))
            assert v==ns[k] and min(gaps)>=0
            if v==0:
                zero=True
                assert gaps==[0,0,0] and ns==[0,0]
                continue
            capacities=[F(210*gaps[0],UNIT*v)]
            capacities += [F(210*gaps[l+1],UNIT*v)+beta[l]*ns[l]/v for l in range(2)]
            caps.append((capacities[k+1],host,capacities,v))
        assert zero and caps
        gam,host,vals,v=min(caps)
        assert gam==max(vals) and gam>beta[k]
        t=F(106358,10**9)
        def derivative_at(t):
            x=t/(1-t)
            return (2*U-L)*(1+x)**5*(5*x-1)+U
        assert derivative_at(t)<0<derivative_at(t+F(1,10**9))
        assert F(v,210)>F(1,1000)
        rq=(U-L+U*(1-(1-t)**6-6*t*(1-t)**5))/(6*gam*t*(1-t)**5)
        if k==0:assert rq<F(295948,10**9)
        else:assert rq<F(253584,10**9)
        ans.append(dict(gamma=gam,witness=host,capacities=vals,detector_cards=v,
                        global_q=(U-L)/gam,root_q=rq,core_root_q=rq/a**5))
    return ans

def triple_bound():
    pats={}
    for p in permutations(range(6)):
        bit=lambda i,j:tuple(sorted((p[i],p[j]))) in F_EDGES
        key=sum(bit(i,j)*mp.bit(i,j) for i,j in combinations(range(3),2))
        triple=tuple(sorted(sum(bit(i,j)<<i for i in range(3)) for j in (3,4,5)))
        pats.setdefault(key,set()).add(triple)
    assert sorted(pats)==list(range(7))
    # Match the symbolic one-edge and two-edge forms up to permutations of five occupied colors.
    # (z,y1,y2,t1,t2) naming for 6*z*(y1+y2)*(t1+t2)+3*z*(t1^2+t2^2)+6*y1*y2*(t1+t2).
    for g,ts in pats.items():
        if g==0:continue
        cols=sorted({x for t in ts for x in t})
        assert len(cols)==5
        def candidate(z,y1,y2,t1,t2):
            return {tuple(sorted((z,y,t))) for y in (y1,y2) for t in (t1,t2)} | {
                    tuple(sorted((z,t,t))) for t in (t1,t2)} | {
                    tuple(sorted((y1,y2,t))) for t in (t1,t2)}
        assert any(candidate(*p)==ts for p in permutations(cols))
    # With zero edges, enumerate all compositions of eight sampled satellites by root-neighborhood.
    def compositions(n,k):
        for cuts in combinations(range(n+k-1),k-1):
            yield tuple(j-i-1 for i,j in zip((-1,)+cuts,cuts+(n+k-1,)))
    def score(v):
        return sum(prod(comb(v[i],m) for i,m in Counter(t).items()) for t in pats[0])
    z=max(map(score,compositions(8,8)))
    assert z==18 and F(z,comb(8,3))<F(4,9)
    # A polynomial of degree <=3 in each variable is determined on a 4 by 4 rational grid.
    def envelope(y,t):
        return 6*(1-y-t)*y*t+3*(1-y-t)*t*t+F(3,2)*y*y*t
    for t in map(F,range(4)):
        y0=F(2,3)-t
        assert envelope(y0,t)==2*t-3*t*t+F(3,2)*t**3
        for y in map(F,range(4)):
            assert envelope(y0,t)-envelope(y,t)==F(9,2)*t*(y-y0)**2
    assert envelope(0,F(2,3))==F(4,9)
    z=1-a**4-4*b*a**3*(1-F(4,9))
    needed=[15*z/a**4,5*z/a**4]
    assert needed[0]<F(1617,10**5) and needed[1]<F(522,10**5)
    return dict(three_root=F(4,9),empty_triple_max=F(18,56),
                old_thresholds=[15*(a**-4-1),5*(a**-4-1)],new_thresholds=needed)

def paired_witnesses(B, lookup, generators):
    masks={sum(mp.bit(p[i],p[j]) for i,j in F_EDGES) for p in permutations(range(6))}
    # Pair transitivity transfers the two complete enumerations to every pair of the template.
    out={}
    for y,name in [(7,'missing'),(6,'extra')]:
        pairs={(0,y)}
        todo=list(pairs)
        for x,z in todo:
            for p in generators:
                t=p[x],p[z]
                if t not in pairs:pairs.add(t);todo.append(t)
        assert all(B[x][z]==B[0][y] for x,z in pairs) and len(pairs)==27*(10 if y==7 else 16)
        data=[[],[]];target_hits=0
        for base in combinations([j for j in range(27) if j not in (0,y)],4):
            six=(0,y)+base
            k=sum(mp.bit(i,j)*B[six[i]][six[j]] for i,j in mp.PAIRS)
            assert lookup[k]==0
            target_hits+=k in masks
            for j in (0,1):
                if lookup[k^1]&(1<<j):data[j].append(base)
        assert target_hits==(1152 if y==7 else 1080)
        for fam,vs in zip(('two','thirteen'),data):
            n=len(vs);single=Counter(i for v in vs for i in v)
            double=Counter(t for v in vs for t in combinations(v,2))
            out[f'{fam}_{name}']=(n,max(single.values()),max(double.values()))
    assert list(out.values())==[(416,88,31),(1296,280,112),(600,144,24),(2240,608,112)]
    return out

def check_markers(labels,porb,entries,sorb,counts,prices,q):
    assert set(prices['keep'])==mp.WEAK
    X,Y=prices['X'],prices['Y']
    assert all(isinstance(z,int) and 0<=z<10**10 for z in X+Y)
    pmax,mins=mp.check(porb,entries,X)
    assert counts.shape==(32768,len(Y)) and (counts>=0).all()
    assert {i for i,row in enumerate(counts) if not row.any()}==set(labels)-mp.WEAK
    ymin=int((counts[sorted(set(range(32768))-set(labels))]@np.array(Y,dtype=np.int64)).min())
    assert ymin>0
    cx=max(z/m for z,m in zip([1/(a*a*E0),112*F(3,16)/b,112*F(27,128)/b],mins))
    cy=1/(b*ymin)
    keys=sorted({v[0] for v in porb})
    charge=[]
    for key in keys:
        x=sum(cnt*z for (g,_,_,cnt),z in zip(porb,X) if g==key)
        y=sum(sorted([z for (g,_,cnt),z in zip(sorb,Y) if g==key for j in range(cnt)])[-2:])
        charge.append((2*cx*x,cy*y))
    T=F(1,20);score=0
    for i in range(512):
        lo=XI*i/512;hi=XI*(i+1)/512
        m=u-sqrt_up(hi);p=1-(XI-lo)/m**2
        c=2*(XI-lo)/(m*p)
        b4=(u-sqrt_up(hi/4))**4;b5=(u-sqrt_up(hi/5))**5
        score=max(score,c/T+q/(720*p)*max(x/b4+y/b5 for x,y in charge))
    assert score<F(993,1000)
    assert 112*(L-5*b-5*T**4)>5+F(320,3)*b
    return dict(pair_orbits=len(X),vertex_orbits=len(Y),pair_constraints=len(entries),
                root_constraints=32768-len(labels),pair_minima=mins,root_minimum=ymin,
                worst_expectation=score,mark_mismatch_cap=T,exceptions=b,ordered_error=E0)

def concavity(r):
    return (F(7142552320,2*5230176237)
            -(F(566,100)+20*L/27**3)*r-(21+15*L/27**2)*r**2
            -(205+6*L/27)*r**3-(4320+L)*r**4)

def loss_bound():
    loss=15*U*b*b/a**6
    assert loss<F(1908,10**10)
    assert concavity(F(3,100))>F(48,100) and concavity(F(1,1000))>F(67,100)
    # Each coarse group is <.087. A vertex assigned to a different coarse group costs a mismatch.
    peak=(F(87,1000)+F(1,20))/a
    assert peak<F(138,1000)
    r0=sqrt_up(loss/(F(27,10**5)*(1-peak)))
    r1=sqrt_up(loss/F(48,100));r2=sqrt_up(loss/F(67,100))
    assert r0<F(3,100) and r1<F(631,10**6) and r2<F(534,10**6)
    mean_K=1-a**4+a**4*(peak**4+(8+12*peak)*E0)
    assert mean_K<F(972,100000)
    return loss,dict(peak=peak,global_simplex_radius=r0,first_radius=r1,second_radius=r2,
                     same_cell_mean_K=mean_K)

def price_repair(r,h,e):
    g1=(5376-22560*r-29160*r*r-144384*r**3-49920*r**4)/27**4
    g2=(12478-25544*r-29700*r*r-122888*r**3-39362*r**4)/27**4
    A=F(222934,137781)*(1+r)**3
    B=F(7178,1215)*(1+r)**2
    return 15*(min(g1,g2)-A*h-B*e/2)

def basin(bounds,loss,witnesses):
    delta=F(1,100);m=u-delta;M=u+delta
    qr=bounds[0]['core_root_q'];q=bounds[0]['global_q']/a**6
    p=up(qr/(120*m**5*960)+THETA*E0/(2*m*m))
    d=up(M*p/(1-p))
    # If the closest type were farther than z, its probability is <= exp(-z/M).
    # Other types require at least ten wrong specified coordinates.
    z=F(227,10000)
    other=(d/m)**10/factorial(10)
    assert p+other+1/sum((z/M)**j/factorial(j) for j in range(10))<1
    d=min(z,d)
    assert F(15,8)*(d+b)<L and 10*(d+b)**2<L
    T=up(E0/(10*m-d))
    for _ in range(4):
        assert 10*m-2*d-T>0
        T=min(T,up(E0/(2*(10*m-2*d-T))))
    m2=m-T;h=d+T;e=E0/2
    def detect(m2,h,e):
        k=120*m2**4*min(n-I*2*h/m2-J*e/m2**2 for n,I,J in witnesses)
        assert k>0
        return min(h,up(qr/k)),min(e,up(q/(6*k)))
    for _ in range(8):h,e=detect(m2,h,e)
    radius=sqrt_up(F(27))*delta+sqrt_up(F(2))*T
    rows=[]
    for i in range(6):
        assert radius<F(7,100) and concavity(radius)>0
        c=price_repair(27*min(delta+T,radius),h,e)
        debt=min(F(30),max(F(0),-2*c))*e
        rows.append([radius,h,e,c,debt])
        radius=min(radius,sqrt_up((loss+debt)/concavity(radius)))
        m2=max(m2,u-radius)
        h,e=detect(m2,h,e)
    assert radius<F(531,10**6) and h<F(1090,10**6) and e<F(59,10**9)
    r=27*radius
    c=price_repair(r,h,e)
    assert r<F(15,1000) and c>F(1,10)
    # All satellites in C and two roots in one cell require either six in that cell or a wrong cross-pair.
    high=u+radius;avg=2*e/(u-radius)
    K=1-a**4+a**4*(high**4+4*h+(4+12*high)*avg)
    assert K<F(65,10**4)
    t=F(16,10**5);gamma=bounds[1]['gamma']
    rq=bounds[1]['global_q']/(a*(u-radius))+(U-L+30*t*t*K)/(6*gamma*t)
    assert t<a*(u-radius) and rq<F(142,10**6)
    return dict(initial_mass_deviation=delta,noncanonical_probability=p,closest_error=d,moved_mass=T,
                iterations=rows,radius=radius,max_degree=h,unordered_error=e,repair_gain=c,
                same_cell_K=K,same_cell_R_two=rq)

def coarse_match(B,labels):
    groups=[(i,) for i in mp.MARKS]+[(0,24),(1,4),(2,5),(6,17),(9,11),(19,20)]
    for code,label in labels.items():
        for group in groups:
            miss=0
            for j,k in enumerate(mp.MARKS):
                if k in group:continue
                bits={B[h][k] for h in group}
                if len(bits)==1:miss+=int((code>>j&1) not in bits)
            assert miss>0 or label in group
    t=F(11,1000)
    shared=1152 if B[0][24] else 1080
    deficit=720*shared*u**4*t*t-L*((u+t)**6+(u-t)**6-2*u**6)
    assert 0<deficit<15*E0
    # Transfer equal small masses between two NON-adjacent first-level cells of the balanced recursion.
    swapped=F(1,10**6)
    lower_K=(1-swapped/u)*F(24*1080,27**4)
    assert lower_K>F(4,100)
    # Single heavy cell with all 26 others decreased equally. Check the old averaged coarse seed too.
    shift=F(101,10000); heavy=u+shift; light=u-shift/26
    collision=heavy**6+26*light**6
    density=720*(5760*heavy*light**5+20160*light**6)+L*collision
    singleton_cost=shift**2+38*(shift/26)**2
    double_cost=(25*shift/26)**2+35*(shift/26)**2
    estimated_cost=max(singleton_cost,double_cost)+2*L*collision/density
    assert estimated_cost<F(108,10**6) and 0<L-density<15*E0
    return dict(weight_example_shift=t,target_density_deficit=deficit,
                one_large_cell_shift=shift,one_large_cell_deficit=L-density,
                one_large_cell_mean_coarse_cost_upper=estimated_cost,
                swapped_mass_per_cell=swapped,swapped_root_K_lower=lower_K)

def mass_witness(certificate,generators):
    rep=tuple(certificate['representative'])
    orbit={rep};todo=[rep]
    for t in todo:
        for p in generators:
            s=tuple(sorted(p[i] for i in t))
            if s not in orbit:orbit.add(s);todo.append(s)
    assert len(set(rep))==4 and len(orbit)==certificate['orbit_size']==4320
    g=certificate['gram'];v=certificate['direction'];m=len(v)
    assert m==g['dimension']==26 and len(g['upper'])==m*(m+1)//2
    numerator=sum(int(a)*v[i]*v[j]*(1+(i!=j))
                  for (i,j),a in zip(combinations_with_replacement(range(m),2),g['upper']))
    denominator=int(g['denominator'])*len(orbit)*24*(27*sum(x*x for x in v)-sum(v)**2)
    ratio=F(numerator,denominator)
    assert ratio==F(certificate['increment_upper'])<F(13,10**9)
    return ratio
