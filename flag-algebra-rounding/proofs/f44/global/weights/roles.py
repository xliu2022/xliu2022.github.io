from itertools import permutations
if not __debug__:raise RuntimeError("enable assertions")
states=set()
def e(i,j):return i!=j and (abs(i-j)==1 or 5 in (i,j))
for root in range(5):
 adj={i for i in range(6) if e(root,i)}
 other=set(range(6))-{root}-adj
 for w in permutations(other):
    signatures=tuple(sorted(sum(2**k for k,j in enumerate(w) if e(i,j))for i in adj))
    if len(adj)==2:
        assert signatures[1]==7 and signatures[0]in (1,2,4)
    else:
        assert len(adj)==3
        states.add((int(e(*w)),signatures))
assert states=={(0,(1,2,3)),(1,(0,1,3)),(1,(0,2,3))}
print("Root signatures",sorted(states),"PASS")
