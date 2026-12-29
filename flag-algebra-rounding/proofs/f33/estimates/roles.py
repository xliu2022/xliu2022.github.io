"""Enumerate all roles needed at a fixed HM pair with all other HM edges present."""
from maps import *
from collections import Counter
from effect import mask
def signature(i,j,v,g,s):
 return (i,j,tuple(s),tuple(str(v[k])+str(v[l])for k,l in combinations(range(4),2)if P(g[k],g[l])==2 and E(v[k],v[l])))
def accepted():
 for i,j,v,g,s,e in patterns():
  if 5 in (i,j) and 2 not in (i,j):continue
  if any(f not in ('A01','AA')for f in e):continue
  if E(i,j) and e:continue
  yield signature(i,j,v,g,s)
def table():
 z=[]
 for i,j,s,w in accepted():
  z.append(''.join([str(int(E(i,j))),str(i),str(j),' ',','.join(s),' ',','.join(w) or '-']))
 return z
assert len(mask)==360
expected="""101 M11,L00,M10,M11 -
101 M11,L00,L10,M11 -
102 A11,L00,L10,M10 -
102 A11,L00,L10,L10 15
102 M11,L00,M10,M10 15
102 M11,L00,L10,M10 15
003 M10,M10,M10,M10 12,15
003 M10,M10,L10,M10 12,15
104 M10,M10,L00,M10 12,15
112 A11,L00,L00,M10 04
112 A11,L00,L00,L10 04,05
014 A11,M10,L00,M10 -
014 A11,M10,L00,L10 05
014 A11,L10,L00,M10 02
014 A11,L10,L00,L10 02,05
014 M11,M10,L00,M10 02,05
025 A11,A11,L00,L00 04
025 A11,M11,L00,L00 04
030 A01,A01,A01,A01 -
031 A01,A01,L00,A01 04
032 A01,A01,L00,L00 04,05,15
041 A11,A01,L00,A01 -
041 M11,A01,L00,A01 -
042 A11,A01,L00,L00 05,15
052 A11,A11,L00,L00 04
052 A11,M11,L00,L00 04""".splitlines()
assert table()==expected
if __name__=='__main__':print('PASS all adverse and retained positive patterns',len(expected))
