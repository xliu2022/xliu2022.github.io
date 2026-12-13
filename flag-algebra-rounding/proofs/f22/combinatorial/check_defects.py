"""Recount minimum disagreements using edge masks, then verify the two-defect double count."""
if not __debug__:
    raise RuntimeError("Exact checks require Python assertions. Run without -O or -OO.")
from itertools import product,combinations,permutations
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
P=Path(__file__).resolve().parents[1]
def main():
    pairs=list(combinations(range(6),2));E={(0,1),(0,3),(0,4),(1,2),(1,5)}
    def mask(es):return sum(1<<i for i,e in enumerate(pairs) if e in es)
    original=mask(E)
    all_masks={mask({tuple(sorted((p[i],p[j]))) for i,j in E}) for p in permutations(range(6))}
    assert len(all_masks)==90
    total=Counter();singles=Counter()
    for col in product(range(4),repeat=6):
        fixed=mask({(i,j) for i,j in pairs if col[i]!=col[j] or col[i] in (0,3)})
        ideal=mask({(i,j) for i,j in pairs if abs(col[i]-col[j])==1})
        changed=(original^ideal)&fixed;k=changed.bit_count();total[k]+=1
        if k==1:
            i,j=pairs[changed.bit_length()-1];singles[tuple(sorted((col[i],col[j]))),tuple(sorted(col[v] for v in range(6) if v not in (i,j)))]+=1
    attached=json.loads((P/'source/defect_check.json').read_text())
    assert {int(k):v for k,v in attached['assignments_by_defect_count'].items()}==dict(total)
    assert singles=={((0,2),(2,2,2,2)):4,((1,3),(1,1,1,1)):4}
    joint=Counter(len(set(e)&set(f)) for e,f in combinations(pairs,2))
    assert joint=={0:45,1:60}
    a=Q(32,100);b=Q(15,100);c=Q(18,100)
    lower=min(360*b*b*a*a,360*a**3*b,360*a**3*b-360*c**4,720*a*a*b*b,180*a**4)
    assert lower==Q(2592,3125)
    return dict(labelled_masks=len(all_masks),histogram=dict(sorted(total.items())),pair_overlaps=str(joint),repair_margin=str(lower-120*Q(3,500)-360*Q(1,10000)))
if __name__=='__main__':print(json.dumps(main(),indent=2))
