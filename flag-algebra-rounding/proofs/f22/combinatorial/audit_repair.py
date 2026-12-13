"""Check the forest-flow certificate independently with an integer accumulator."""
if not __debug__:
    raise RuntimeError("Exact checks require Python assertions. Run without -O or -OO.")
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations,product
from math import prod
from pathlib import Path
import gzip,json
ROOT=Path(__file__).resolve().parents[1]
def verify():
    proposal=json.loads(gzip.decompress((ROOT/'certificates/repair-flow.json.gz').read_bytes()))
    denominator=proposal['denominator'];assert denominator>0
    classes=('AA','AB','AC','AD','BC','BD','CD','DD')
    counts=Counter();debits=Counter()
    upper=dict(A=35,B=18,C=18,D=35);lower=dict(A=32,B=15,C=15,D=32)
    top=dict(A=2,B=1,C=1,D=2)
    adj=('134','025','1','0','0','1')  # neighbors by the F22 labels 0,...,5
    assert all((str(i) in adj[j])==(str(j) in adj[i]) for i in range(6) for j in range(6))
    edges=list(combinations(range(6),2))
    common=denominator*10**20
    multi=set()
    for index,colors in enumerate(product('ABCD',repeat=6)):
        bad=[];isolated=set(range(6));components=[{v} for v in range(6)]
        for idx,(u,v) in enumerate(edges):
            t=''.join(sorted((colors[u],colors[v])))
            if t not in classes or ((t in {'AB','BC','CD'})==(str(v) in adj[u])):continue
            bad.append(idx);isolated.discard(u);isolated.discard(v)
            uc=next(c for c in components if u in c);vc=next(c for c in components if v in c)
            if uc is not vc:uc.update(vc);components.remove(vc)
        counts[len(bad)]+=1
        if not bad:continue
        if len(bad)==1:options=[(denominator,bad[0],bad)]
        else:
            multi.add(str(index));options=proposal['placements'][str(index)]
        assert sum(w for w,_,_ in options)==denominator
        for w,anchor,matching in options:
            assert w>0 and anchor in matching and all(m in bad for m in matching)
            picked={u for m in matching for u in edges[m]}
            assert len(picked)==2*len(matching)
            assert all(c&picked for c in components if len(c)>1)
            type_name=lambda m:''.join(sorted(colors[u] for u in edges[m]))
            num=90*w*prod(upper[colors[v]] for v in isolated)*2**sum(colors[edges[m][0]]==colors[edges[m][1]] for m in matching)
            den=denominator*(100**len(isolated))*(20**(6-len(isolated)-len(picked)))*(10000**(len(matching)-1))
            assert common%den==0
            debits[type_name(anchor)]+=num*(common//den)
    assert multi==set(proposal['placements']) and counts[0]==4 and counts[1]==8
    slack={}
    for t in classes:
        i,j=t
        m=180*top[i]*(top[j]-(i==j))
        unit=F(m*prod(lower[c]**(top[c]-t.count(c)) for c in 'ABCD'),10**8)
        # Each additional error counted at both anchors when taking the union bound.
        loss=unit*(1-F(2*20,2*3*20)-F(48,2*10000))
        value=loss-F(debits[t],common)
        assert value>F(4,25);slack[t]=str(value)
    other=json.loads((ROOT/'certificates/verified-repair.json').read_text())['per_type']
    assert {'ABCD'[int(i)]+'ABCD'[int(j)]:k for (i,j),k in other.items()}==slack
    return dict(by_type=slack,certified_gain='4/25',minimum=str(min(map(F,slack.values()))),multiple_placements=len(multi))
if __name__=='__main__':print(json.dumps(verify(),indent=2))
