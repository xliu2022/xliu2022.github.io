"""Check all one- and two-vertex extensions of an anchored directed path."""
from functools import lru_cache
from itertools import combinations, product

def arc(i, j):
    return (0, 1, 0, 0, 0, 0, 0, 2)[(j-i) % 8]

def template(colors):
    return tuple(arc(colors[i], colors[j]) for j in range(len(colors)) for i in range(j))

@lru_cache(None)
def realizable(word):
    n = 7
    def extend(colors):
        j = len(colors)
        if j == n:
            return True
        left = j*(j-1)//2
        return any(extend(colors+(c,)) for c in range(8)
                   if all(arc(a,c)==word[left+i] for i,a in enumerate(colors)))
    return extend((0,))

def all_cards(word, n):
    for vertices in combinations(range(n), 7):
        sub = tuple(word[j*(j-1)//2+i] for j in vertices for i in vertices if i<j)
        if not realizable(sub):
            return False
    return True

def test():
    path = template(tuple(range(7)))
    signatures = [tuple(arc(i,j) for i in range(7)) for j in range(8)]
    passing = [x for x in product(range(3),repeat=7) if all_cards(path+x,8)]
    print('one-vertex passing',len(passing),'expected',len(signatures),flush=True)
    print('extra signatures',[p for p in passing if p not in signatures],flush=True)
    wrong=[]
    for i,j,d in product(range(8),range(8),range(3)):
        if all_cards(path+signatures[i]+signatures[j]+(d,),9)!=(arc(i,j)==d):
            wrong.append((i,j,d))
    print('pair-rule exceptions',wrong,flush=True)
    return passing,signatures,wrong

if __name__=='__main__':
    a,b,wrong=test()
    assert set(a)==set(b) and not wrong
