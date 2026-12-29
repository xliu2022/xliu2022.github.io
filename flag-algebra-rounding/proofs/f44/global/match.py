from path20 import *
assert __debug__
tr=[frozenset(c) for c in combinations(range(1,7),3)]
def image(a):
 if a==18: return tr[0]
 if a==19: return tr[-1]
 i,j=divmod(a%9,3)
 b=(tr[0]-{1+i})|{4+j}
 return b if a<9 else frozenset(range(1,7))-b
v=[image(i) for i in range(20)]
assert set(v)==set(tr)
assert all(bool(adjacent(i,j))==(len(image(i)&image(j))==2) for i in V for j in V)
print('T to J(6,3) index', [tr.index(x) for x in v])
print("all 400 entries incl. diagonal PASS")
check()
