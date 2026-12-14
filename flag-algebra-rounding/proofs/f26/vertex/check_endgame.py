"""Check the endpoint inequalities and the projected mass tensors by finite sums."""
from fractions import Fraction as F
from itertools import combinations
from math import comb,factorial
from pathlib import Path
import json,sys
from class_sizes import HERE,coordinates,restrict,setup,model
from uniform import L
from root_enumeration import target,edge,BASE
sys.path.insert(0,str(HERE.parent/'local'))
from check_mass import match

def check():
    blocks=[s for s in combinations(range(10),6) if target(sum(edge(i,j)*BASE[s[i]][s[j]]
                                    for i,j in combinations(range(6),2)))]
    assert len(blocks)==60 and all(sum(i in s for s in blocks)==36 for i in range(10))
    assert all(sum(a in s and b in s for s in blocks)==20 for a,b in combinations(range(10),2))
    tree={(0,1),(0,2),(0,5),(1,3),(4,5)}
    for size in range(2,6):
        for subset in combinations(range(6),size):
            assert any(0<sum(tuple(sorted((i,j))) in tree for i in subset)<size
                       for j in range(6) if j not in subset)
    assert F(factorial(6)*len(blocks),10**6-10)==L
    def projected(sets):
        d=len(sets[0]);v=[0]*(d+1)
        # For square-free rows the matching counts depend only on the intersection size.
        hist=[0]*(d+1)
        for a in sets:
            for b in sets:hist[len(set(a)&set(b))]+=1
        for m,n in enumerate(hist):
            vals=match(tuple(range(d)),tuple(range(d-m,2*d-m)))
            for k,x in enumerate(vals):v[k]+=n*x
        return (F(120*len(sets),10**d),[F(120**2*v[j],factorial(j)**2*10**(2*d-j)) for j in range(1,d+1)])
    root=[tuple(c for c in s if c) for s in blocks if 0 in s]
    t,norms=projected(root);down,up,upper,err=model()
    assert t==F('0.0432') and norms[2:]==upper
    for q,(a,b) in zip(err,combinations(range(1,10),2)):
        assert q==projected([tuple(i for i in s if i not in (a,b)) for s in root if a in s and b in s])
    # Verify the two quadratic endpoints via exact Schur complements.
    H=[[F(120,2000)*sum(i in s and j in s for s in root) if i!=j else 0 for i in range(10)] for j in range(10)]
    sums=[sum(a) for a in H];tot=sum(sums)
    P=[[H[i][j]-F(sums[i]+sums[j],10)+F(tot,100) for j in range(10)] for i in range(10)]
    for sign,c in ((1,down),(-1,up)):
        M=[[int(i==j)*c+sign*P[i][j] for j in range(10)] for i in range(10)]
        while M:
            assert M[0][0]>0
            M=[[M[i][j]-M[i][0]*M[0][j]/M[0][0] for j in range(1,len(M))] for i in range(1,len(M))]
    # Read the previous positive star bounds and test the exact fixed-root errors.
    src=HERE.parent/'certificates'
    pair=json.loads((src/'single-pair.json').read_text());mk=json.loads((src/'mixed.json').read_text());t=F(23,1000)
    for typ in ('missing','extra'):
        assert F(pair['647'][typ])/30>sum(F(comb(4,k),k+1)*F(mk[f'{k}-{typ}']['647'])*t**k for k in range(1,5))
    smax=neg=sfinal=0
    for l in range(0,647,5):
        hi=min(647,l+5);e=F(647-l,10**6)
        r=restrict(hi,e)
        if r>=F(l,10**6):smax=max(smax,r)
        if l>=385:continue
        neg=max(neg,coordinates(hi,e)[0])
        small=restrict(hi,min(e,F(11,100000)))
        if small>=F(l,10**6):sfinal=max(sfinal,small)
    assert smax<=F(385,10**6) and neg<F(4,1000) and sfinal<F(29,10**6)
    rows=json.loads((HERE.parent/'forbidden/star-detector.json').read_text())['endpoints']
    mix=next(z for z in rows if F(z['mix'])==F(1,3))
    assert F(mix['maximum'])==F(4,9) and F(mix['pair'])==F(5,12)
    h,d=F('0.096'),F('0.179');A=min(8640*h**4/F('.273375'),1440*h**3/F('.405'))
    q=F(json.loads((HERE.parent/'forbidden/structure/verified.json').read_text())['upper_Q_at_p_ge_L'])
    vals=[]
    for x in (F('.000110'),F('.000647')):
        vals.append(A*x*(1-F(4,9)*(d+F(9,5)*x/d)/h-F(5,12)*x/h**2))
    assert min(vals)>q and F('.000110')+F('.000029')<F('.000150')
    bands=[(0,50,177000),(50,75,179000),(75,100,179000),(100,150,176000),
           (150,200,173000),(200,250,169000),(250,300,166500),(300,350,163500),(350,385,161500)]
    for lo,hi,degree in bands:
        assert F(degree,10**6)<=d and (F(2,5)-2*F(degree,10**6))**2>F(52,5)*F(hi,10**6)
    return dict(max_initial_s=str(smax),minimum_initial_mass=str(F(1,10)-neg),final_s_upper=str(sfinal),
                forbidden_lower_endpoints=list(map(str,vals)),Q_upper=str(q),bands=bands)
if __name__=='__main__':
    r=check();print('PASS independent mass tensors, fixed-root gains, label thresholds and detector endpoints')
    (HERE/'endgame.json').write_text(json.dumps(r,indent=2)+'\n')
