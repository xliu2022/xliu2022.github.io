"""Rational separation of the weight region, with outward-rounded square roots."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import factorial, isqrt
from pathlib import Path
import json
import numpy as np

HERE = Path(__file__).resolve().parents[1]
CERT = HERE / "certificates"
U = F(4830250357321271604764341340279, 100273143182115802266829062144000)
L = F(345600, 7174453)
u = F(1, 27)
q = F(9442, 10**11)
qr = F(295948, 10**9)
xi = F(7, 50000)
old_b = F(513, 10**6)
old_E = F(76, 10**5)
K = F(6596, 10**10)
b1, E1 = F(3, 10000), F(1, 50000)
singles = (3,7,8,10,12,13,14,15,16,18,21,22,23,25,26)
doubles = ((0,24),(1,4),(2,5),(6,17),(9,11),(19,20))

def upper(x, grid=10**12):
    return F(-(-x.numerator * grid // x.denominator), grid)

def sqrt_up(x, grid=10**12):
    assert x >= 0
    k = isqrt(x.numerator * grid**2 // x.denominator)
    return F(k + (k*k*x.denominator != x.numerator*grid**2), grid)

def template():
    pairs = list(combinations(range(6), 2))
    def edge(i,j):
        if i == j: return 0
        if i > j: return edge(j,i)
        if j < 12: return int(i//6 != j//6 and i%6 != j%6)
        if i < 12: return int(i%6 in pairs[j-12])
        return int(not set(pairs[i-12]).intersection(pairs[j-12]))
    B = [[edge(i,j) for j in range(27)] for i in range(27)]
    assert (CERT/'base45.txt').read_text().split()==['27']+[''.join(map(str,r)) for r in B]
    return B

def lookup():
    table = bytearray(32768)
    family = json.loads((CERT/'detector-edges.json').read_text())
    degrees = []
    for edges in family.values():
        degrees.append(Counter(Counter(i for a in edges for i in a).values()))
        for p in permutations(range(6)):
            table[sum(1 << (max(p[i],p[j])*(max(p[i],p[j])-1)//2+min(p[i],p[j])) for i,j in edges)] = 2
    assert len(family)==13 and max(a[1] for a in degrees)==2 and max(a[4] for a in degrees)==3
    return table

def first_fifteen(B, table):
    """Check bootstrap minima and compatibility of nominal parent labels against all raw groups."""
    codes = {i:sum(B[i][x]<<k for k,x in enumerate(singles)) for i in range(27)}
    ordinary = {w:i for i,w in codes.items()}
    for k,i in enumerate(singles): ordinary[codes[i]|(1<<k)] = i
    assert len(ordinary)==42
    def patterns(k):
        subsets = np.array(list(combinations(range(15),k)), dtype=np.int64)
        base = np.array([sum(B[singles[t[i]]][singles[t[j]]] << (j*(j-1)//2+i)
                             for i,j in combinations(range(k),2)) for t in subsets])
        def restrict(w): return np.sum(((w>>subsets)&1)<<np.arange(k), axis=1)
        return base,restrict
    four,r4 = patterns(4)
    five,r5 = patterns(5)
    D = np.frombuffer(table,dtype=np.uint8)
    bad=[]
    for group in [(i,) for i in singles]+list(doubles):
        specified = [(k,B[group[0]][x]) for k,x in enumerate(singles) if x not in group
                     and len({B[i][x] for i in group})==1]
        def fits(w): return all((w>>k)&1==a for k,a in specified)
        assert not fits(0) and not fits(32767)
        for w,i in ordinary.items(): assert not fits(w) or i in group
        if len(group)==2:
            for w in range(32768):
                if fits(w) and w not in (codes[group[0]], codes[group[1]]):
                    bad.append(int(np.count_nonzero(D[five+(r5(w)<<10)])))
    pair=[]
    for ga,gb in combinations(doubles,2):
        for i in ga:
            for j in gb:
                mask=four+(r4(codes[i])<<6)+(r4(codes[j])<<10)+((1-B[i][j])<<14)
                pair.append(int(np.count_nonzero(D[mask])))
    assert len(bad)==628 and min(bad)>=10 and len(pair)==60 and min(pair)>=27
    return len(bad), min(bad), min(pair)

def entropy():
    # K(b)=sum_{j>=2} (6^{j-1}-1)b^j/j. Bound the remaining positive tail geometrically.
    b=old_b
    partial=sum((6**(j-1)-1)*b**j/j for j in range(2,9))
    bound=partial+(6*b)**9/(54*(1-6*b))
    assert upper(bound)<K and sqrt_up(2*K)<F(1149,10**6)
    assert L*(1-(1-6*b)/(1-b)**6)<F(1907,10**10)
    return dict(kl_upper=upper(bound), l1_upper=sqrt_up(2*K),
                deviations={str(x):frequency_gap(x) for x in (F(27,1000),u,F(47,1000))})

def frequency_gap(x):
    return K+sqrt_up(K*K+2*K*x*(1-x))

def test_profile(sign):
    t=sign*F(101,10000); x=u+t; y=u-t/26
    p_floor=L*(1-6*old_b)/(1-old_b)**6
    A=120*5760*y**5
    freq=frequency_gap(x)
    required = p_floor*(x-freq)-x*A-U*x**6 if sign==1 else x*A-U*(x+freq)
    assert required > (F(1048,10**7) if sign==1 else F(605,10**7))
    m,M=min(x,y),max(x,y); a=1-old_b
    p=upper(qr/(a**5*120*m**5*960)+F(52,133)*old_E/(2*m*m))
    d0=upper(M*p/(1-p))
    z=F(765 if sign==1 else 1830,100000)
    assert p+(d0/m)**10/factorial(10)+1/sum((z/M)**j/factorial(j) for j in range(10))<1
    d=min(d0,z)
    assert F(15,8)*(d+old_b)<L and 10*(d+old_b)**2<L
    moved=upper(old_E/(10*m-d))
    for _ in range(5):
        assert 10*m-2*d-moved>0
        moved=min(moved,upper(old_E/(2*(10*m-2*d-moved))))
    m2=m-moved; h=d+moved; e=old_E/2
    for _ in range(8):
        k=120*m2**4*min(n-2*I*h/m2-J*e/m2**2 for n,I,J in ((1296,280,112),(2240,608,112)))
        assert k>0
        h=min(h,upper(qr/(a**5*k)));e=min(e,upper(q/(a**6*6*k)))
    deriv_i=120*1152*(y+moved)**4
    deriv_all=120*1152*(y+moved)**3*(M+moved)
    diff=120*1152*abs(x-y)*y**4
    bound=upper(F(20,3)*2*e + x*moved*deriv_i + moved*(diff+moved*(deriv_all+deriv_i))
                +x*(M+moved)**5)
    assert bound < (F(19,10**6) if sign==1 else F(25,10**6))
    return dict(x=x,y=y,frequency_tolerance=freq,needed=required,allowed=bound,
                moved=moved,unordered_error=e,root_bound=d)

def landmark_score(rows):
    minima=[min(r[j] for r in rows) for j in (1,4,5,6)]
    assert minima==[396,442,712,3716]
    N5,No,N0,N1=minima
    T=F(1,20); worst=F(0); least=F(1)
    for j in range(512):
        lo=xi*j/512; hi=xi*(j+1)/512
        def m(k): return (u-sqrt_up(hi/k))**k
        dm=2*u-sqrt_up(hi)
        P=1-(xi-lo)/m(2)-q/(720*dm*m(5)*10)-q/(720*dm**2*m(4)*27)
        assert P>0
        scale=q/(720*P)
        C=2*(xi-lo)/(m(1)*P)
        b0=6*scale/(m(5)*N5)
        v=scale/m(4)*(F(3*2,8*N0)+F(27*3,64*N1))
        Z=30*scale/(m(4)*No)
        score=(b0+112*v)/b1 + Z/((1-b1)**2*E1) + C/T
        worst=max(worst,upper(score));least=min(least,-upper(-P))
    assert worst<F(77,100) and least>F(887,1000)
    assert 112*(L-5*b1-5*T**4)>5+F(320,3)*b1
    peak=(2*u+sqrt_up(xi)+T)/(1-b1)
    assert peak<F(138,1000)
    return dict(counts=minima,probability_floor=least,score_upper=worst,peak=upper(peak))

def concavity(r):
    return (F(7142552320,2*5230176237)-(F(566,100)+20*L/27**3)*r
            -(21+15*L/27**2)*r*r-(205+6*L/27)*r**3-(4320+L)*r**4)

def radii(b,E,peak):
    debt=15*U*b*b/(1-b)**6+F(20,3)*E
    r=sqrt_up(debt/(F(27,200)*(1-peak)))
    out=[r]
    for _ in range(6):
        assert r<F(7,100) and concavity(r)>0
        r=min(r,sqrt_up(debt/concavity(r)));out.append(r)
    return out

def weight_cut():
    rough=radii(b1,E1,F(138,1000))
    m=F(218,10000)
    assert u-rough[-1]>m
    p=1-E1/(2*m**2)
    dirty=E1/(p*m)
    honest=q/((1-b1)**6*360*p*1296*m**4)
    t=F(2,1000); z=F(2,10**6)
    score=dirty/t+honest/z
    assert score<F(928,1000)
    b2=b1+(1-b1)*t; E2=z/(1-t)**2; peak=F(138,1000)/(1-t)
    refined=radii(b2,E2,peak)
    r15=refined[-1]+t+b1
    assert r15<F(745,100000) and E1+2*b1<F(76,100000) and b1<old_b
    return dict(first_radii=rough,clean_mark_probability=p,discarded_expectation=upper(dirty),
                honest_error_expectation=upper(honest),joint_price=upper(score),
                retained_core_radii=refined,original_15_deviation=r15,
                original_15_ordered_error=E1+2*b1,original_15_deleted=b1)

def relaxation(B):
    t=F(101,10000)
    # Conditional probability of F on a given pair of distinct original labels.
    pair=F(24*1152,27**4)
    for i,j in combinations(range(27),2):
        assert sum(B[i][k]!=B[j][k] for k in range(27) if k not in (i,j))==(16 if B[i][j] else 10)
    ans={}
    for sign in (1,-1):
        x=u+sign*t; y=u-sign*t/26
        A=max([120*5760*y**5]+[120*(d*x*y**4+(5760-d)*y**5) for d in (1080,1152)])
        budget=15*pair*(2*t*F(320,26*27)+t*t)+15*L/27**5+6*t*A
        true_error=2*t*(10*u-t)
        assert budget<15*old_E and true_error>old_E
        ans[str(sign)]=dict(minimum_cost_upper=upper(budget),budget=15*old_E,
                            actual_error_lower=true_error)
    return ans

def run():
    B=template(); D=lookup()
    rows=[list(map(int,r.split())) for r in (CERT/'transversals.tsv').read_text().splitlines()]
    assert len(rows)==64 and all(r[0]==i and r[3]==50 for i,r in enumerate(rows))
    return dict(value=L,universal_upper=U,entropy=entropy(),bootstrap=first_fifteen(B,D),
                heavy=test_profile(1),light=test_profile(-1),relaxed_witness=relaxation(B),
                first_markers=landmark_score(rows),common_core=weight_cut())

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path);a=ap.parse_args()
    obj=json.dumps(run(),default=str,indent=2)+'\n'
    if a.out: a.out.write_text(obj)
    else: print(obj,end='')
