"""Exact counts in small templates and rational examples for Table 1."""
from fractions import Fraction as Q
from itertools import combinations as choose, product
from math import comb, factorial
if not __debug__:
    raise RuntimeError('Run without -O')

def triples(s):
    return {tuple(sorted(int(i)-1 for i in e)) for e in s.split()}

T=triples("123")
H6=triples("123 234 345 451 512 136 246 256 356 146")
H7=triples("124 137 156 235 267 346 457 653 647 621 542 517 431 327")
C=triples("123 234 345 451 512")
M=C-triples("512")
D=triples("123 124 134")
J={(i,j,4) for i,j in choose(range(4),2)}
K=set(choose(range(4),3))
L=set(choose(range(5),3))

def hom(F,H,n,injective=False):
    """Enumerate maps, testing an edge when its last vertex is assigned."""
    q=1+max(map(max,F))
    due=[[(a,b) for a,b,c in F if c==i] for i in range(q)]
    def extend(p):
        if len(p)==q:
            return 1
        return sum(extend(p+(x,)) for x in range(n) if not (injective and x in p)
                   and all(tuple(sorted((p[a],p[b],x))) in H for a,b in due[len(p)]))
    return extend(())

def geometry(p,affine=False):
    pts=[(1,a,b) for a,b in product(range(p),repeat=2)]
    if not affine:
        pts += [(0,1,b) for b in range(p)]+[(0,0,1)]
    def det(i,j,k):
        (a,b,c),(d,e,f),(g,h,z)=[pts[t] for t in (i,j,k)]
        return a*(e*z-f*h)-b*(d*z-f*g)+c*(d*h-e*g)
    return {e for e in choose(range(len(pts)),3) if det(*e)%p}

def count(F,H,n,rec):
    q=1+max(map(max,F))
    return Q(factorial(q)*hom(F,H,n),hom(F,F,q,True)*(n**q-(n if rec else 0)))
def star(t,H,x,rec=False):
    total=Q(0)
    for i,j in choose(range(len(x)),2):
        mass=sum(x[k] for k in range(len(x)) if tuple(sorted((i,j,k))) in H)
        total+=x[i]*x[j]*mass**t
    return (t+2)*(t+1)*total/(1-(sum(a**(t+2) for a in x) if rec else 0))
def test(name,H,n,rec,expected):
    x=[Q(1,n)]*n
    seen=[star(f,H,x,rec) if type(f)==int else count(f,H,n,rec)
          for f in [T,2,3,4,D,K,L,M,C,J]]
    print(name,*seen)
    for key,value in expected.items():
        assert seen[key-1]==Q(value),(name,key,value)
for n,H in [(6,H6),(7,H7)]:
    assert all(sum(set(pair)<=set(e) for e in H)==2 for pair in choose(range(n),2))
    assert not hom(D,H,n)
assert not hom(C,H7,7)
assert all(sum(set(e)<=set(a) for e in H6) in (0,2) for a in choose(range(6),4))
test('T',T,3,False,{1:'2/9',2:'4/9',3:'20/81',8:0})
test('rec T',T,3,True,{1:'1/4',2:'6/13',3:'1/4',8:0})
test('H6',H6,6,False,{1:'5/18',2:'5/9',3:'25/81',8:'25/54',9:'5/54'})
test('rec H6',H6,6,True,{1:'2/7',2:'24/43',3:'80/259',8:'120/259',9:'24/259'})
test('H7',H7,7,False,{1:'12/49',3:'480/2401',8:'360/2401',9:0})
test('rec H7',H7,7,True,{1:'1/4',3:'1/5',8:'3/20',9:0})
test('K4',K,4,False,{1:'3/8',2:'9/8',3:'15/16',4:'45/64',5:'3/8',6:'3/32',8:'45/32'})
test('rec K4',K,4,True,{6:'2/21'})
test('K5',L,5,False,{6:'24/125',7:'24/625',10:'24/125'})
test('rec K5',L,5,True,{7:'1/26'})
P=geometry(2)
assert hom(M,P,7,True)==1008 and hom(M,P,7)==1344
test('rec PG2',P,7,True,{1:'1/2',2:'32/19',3:'8/5',4:'3840/2801',5:'32/57',8:'24/5',9:'3/5',10:0})
test('rec PG3',geometry(3),13,True,{1:'9/14',2:'162/61',3:'729/238',4:'98415/30941',5:'72/61',8:'1458/119',9:'216/119',10:'81/238'})
test('rec AG3',geometry(3,True),9,True,{6:'18/91'})

def pattern(F,weights,allowed,repeat=()):
    q=1+max(map(max,F))
    answer=Q(0)
    for p in product(range(len(weights)),repeat=q):
        if all(tuple(sorted(p[i] for i in e)) in allowed for e in F):
            add=Q(1)
            for v in p:
                add*=weights[v]
            answer+=add
    return answer*factorial(q)/hom(F,F,q,True)/(1-sum(weights[i]**q for i in repeat))
def S(t):
    return {(0,1,i+2) for i in range(t)}
cyc={(0,1,2),(0,0,1),(1,1,2),(0,2,2)}
bi={(0,0,1),(0,1,1)}
semi={(0,0,1)}
for F,a,b in [(T,'5/9','3/4'),(S(2),2,'15/4'),(S(3),'170/81','45/8'),
              (D,'16/27',2),(K,0,'3/8'),(M,'160/27','45/2'),(C,'20/27','15/4')]:
    assert pattern(F,[Q(1,3)]*3,cyc)==Q(a)
    assert pattern(F,[Q(1,2)]*2,bi)==Q(b)
assert pattern(J,[Q(1,2)]*2,bi)==Q(25,16)
assert pattern(S(4),[Q(1,2)]*2,bi)==Q(255,32)
def lower(label,value,cutoff):
    print(label, float(value))
    assert value>Q(cutoff), (label,value,cutoff)
for label,H,x,rec,c in [('A4',T,'0.647209',0,'.17041695'),('B4',T,'0.695066',1,'.18733582'),
    ('12.04',H6,'.5590115',0,'.21302118'),('02.04',H6,'.592242',1,'.22098866')]:
    k=max(map(max,H))
    lower(label,star(4,H,[Q(x)]+[(1-Q(x))/k]*k,rec),c)
for label,F,x,y,c in [('03.04',S(4),'.199165','.126891','2.1865567'),('03.10',J,'.202595','.018752','.4108480')]:
    lower(label,pattern(F,[Q(x),Q(y),1-Q(x)-Q(y)],cyc),c)
for label,F,x,c,repeat in [('06.05',D,'.746923','.42357017',True),('06.08',M,'.593326','2.09595542',True),
    ('08.03',S(3),'.785646','1.69410448',False),('08.04',S(4),'.831250','2.01760557',False)]:
    lower(label,pattern(F,[Q(x),1-Q(x)],semi,[1] if repeat else []),c)
print('PASS templates')
