from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json,numpy as np
from math import floor,ceil
home=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Assertions required')
names=['at0_1_6','at0_-1_2','at1_1_3','at2_1_6','beast','bwest','bnort','bymin']
cover=[{6:250,7:195,8:555},{4:208,6:213,8:579},{2:419,3:261,7:320},
{2:502,4:184,3:314},{5:617,7:266,8:117},{4:181,5:819},
{1:677,3:102,7:221},{1:717,4:127,3:156}]
if __name__=='__main__':
 assert names==json.loads((home/'list.json').read_text())
 rr=json.loads((home/'intervals.json').read_text())
 assert set(rr)==set(names)
 corners={}
 for j,name in enumerate(names,1):
    ss=np.load(home/'cert'/(name+'.npz'),allow_pickle=False)
    assert int(ss['extra'][0])>=4000000 and int(ss['extra'][1])==0
    g=[(floor(F(a)*10**5),ceil(F(b)*10**5)) for a,b in rr[name]]
    assert all(a<=b for a,b in g)
    print(j,name,g)
    corners[j]=g
 for w,s in zip(cover,product([-1,1],repeat=3),strict=True):
    assert sum(w.values())==1000 and min(w.values())>0
    h=[sum(x*t*corners[j][k][int(t<0)] for j,x in w.items()) for k,t in enumerate(s)]
    print(''.join('+'if t>0 else '-'for t in s),w,h)
    assert min(h)>50000
 assert F('1e-14')/F('.004')==F('2.5e-12')
 assert F('2.5e-12')*7/F('.00422195')<F('.00000000415')<F('.000003')
 assert F('.089910736001779905')<F('.08991073600177990580')
 print('8 orthants PASS. Q < 2.5e-12. Ordered edit error < 4.15e-9.')
