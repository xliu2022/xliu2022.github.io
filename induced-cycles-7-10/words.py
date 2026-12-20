"""Ten-site label enumeration by first prescribing the error set.
Uses the prescribed cost, choosing every mask and every compatible
assignment, with the only normalization that site 0 has label 0.
"""
from collections import defaultdict,Counter
from itertools import combinations
if not __debug__:
    raise RuntimeError("Checks require assertions")
k=10
sites=range(k)
all_labels=(1<<k)-1
nbr=[(1<<((i-1)%k)) | (1<<((i+1)%k)) for i in sites]
def bits(z):
    while z:
        y=z & -z
        yield y.bit_length()-1
        z-=y
roles={nbr[i]|free<<i:i for i in sites for free in [0,1]}
assert len(roles)==20
for mask in range(1<<k):
    moves=[i for i in sites if (mask ^ (1<<i)) in roles]
    if mask not in roles:
        assert len(moves)<=2
        continue
    assert moves==[roles[mask]]
    for i in sites:
        if i==roles[mask]: continue
        errs=(mask^nbr[i])&(all_labels^(1<<i))
        assert errs.bit_count()>=2
        assert errs&nbr[i] and errs&(all_labels^nbr[i])
        if errs.bit_count()==2:
            span=2 if mask & (1<<i) else 3
            assert any(errs==((1<<((i-v)%k))|(1<<((i+v*span)%k))) for v in [1,-1])

def word_generator(out,flips):
    n=k-out
    classified=(1<<n)-1
    # alternatives[label][adjacency][defect] gives allowed labels.
    maps=[]
    for j in sites:
        m=nbr[j]
        z=all_labels^m^(1<<j)
        maps.append(((z|(1<<j),m),(m|(1<<j),z)))
    f=[0]*n
    for a,b in flips:
        f[a]|=1<<b
        f[b]|=1<<a
    path=[None]*n
    def generate(left,possible):
        if not left:
            yield tuple(path)
            return
        i=min(bits(left),key=lambda p:possible[p].bit_count())
        rest=left^(1<<i)
        for c in bits(possible[i]):
            path[i]=c
            nxt=possible.copy()
            for j in bits(rest):
                nxt[j]&=maps[c][(nbr[i]>>j)&1][(f[i]>>j)&1]
                if not nxt[j]: break
            else:
                yield from generate(rest,nxt)
    yield from generate(classified,[1]+[all_labels]*(n-1))

def impossible(word):
    # A role requires hits at its two neighbors, permits a hit at its
    # center, and no other hits. List both choices for the center.
    used=0
    for x in sites:
        musthit=0
        miss=0
        for i,v in enumerate(word):
            if v==x:continue
            if nbr[x]&(1<<v):musthit|=1<<i
            else:miss|=1<<i
        for mask in roles:
            if (mask&musthit)==musthit and not mask&miss:
                used+=1
                break
    return k-used

def check(out,cost):
    n=k-out
    pairs=list(combinations(range(n),2))
    count=0
    mini=10
    spectrum=Counter()
    trials=0
    completions=defaultdict(set)
    for flips in combinations(pairs,cost):
        trials+=1
        deg=Counter(i for edge in flips for i in edge)
        for word in word_generator(out,flips):
            count+=1
            mult=Counter(word)
            if not cost:
                assert len(mult)==1 or len(mult)==n
                if out and len(mult)==n:
                    omitted,=set(sites)-set(word)
                    assert {word[0],word[-1]}==set(bits(nbr[omitted]))
                continue
            assert cost>=2-out
            d=impossible(word)
            assert d>=max(2,cost)
            mini=min(mini,d)
            if out:continue
            if cost==3:
                assert len(deg)!=3
                continue
            if len(deg)==3:
                center,= [u for u in deg if deg[u]==2]
                rest=word[:center]+word[center+1:]
                assert len(set(rest)) in [1,k-1]
                if len(set(rest))==k-1:
                    j,=set(sites)-set(rest)
                    assert j!=word[center]
                    # Reflect the actual contacts to the template.
                    actual=sum(1<<word[t] for t in bits(nbr[center]))
                    assert actual==nbr[j]
                spectrum["common vertex"]+=1
                continue
            assert len(deg)==4
            marks=Counter(word[i] for i in deg)
            if len(marks)==2:
                assert set(marks.values())=={2}
                if len(mult)==2:
                    spectrum["two labels"]+=1
                else:
                    assert len(mult)==3
                    third,=set(word)-set(marks)
                    assert mult[third]==1
                    twice,=[t for t in marks if mult[t]==2]
                    assert twice in bits(nbr[third])
                    spectrum["two labels plus one"]+=1
                continue
            assert sorted(marks.values())==[1,1,2]
            I,=[t for t in marks if marks[t]==2]
            J,K=sorted(set(marks)-{I})
            assert 3<=mult[I]<=8
            assert all(m==1 for c,m in mult.items() if c!=I)
            assert not set(word)&set(bits(nbr[I]))
            assert sum(a==I and b!=I for a,b in zip(word,word[1:]+word[:1]))==1
            assert all(nbr[i]&(1<<j) and I in (word[i],word[j]) for i,j in flips)
            completions[I,J,K].add(tuple(sorted(mult.items())))
            spectrum["one repeated label"]+=1
    for c in completions.values(): assert len(c)==1
    if not out and cost==2:
        assert spectrum == {"common vertex":150, "two labels":245,
                            "two labels plus one":120, "one repeated label":420}
    print('outside',out,'defects',cost,'masks',trials,'words',count,
          'min missing',mini if cost and count else '-',dict(spectrum),flush=True)
    return count,mini
if __name__=='__main__':
    check(0,0)
    assert check(0,1)[0]==0
    assert check(0,2)==(935,2)
    assert check(0,3)==(16700,3)
    check(1,0)
    assert check(1,1)==(180,2)
    print('All label and binary checks passed.')
