"""Direct rational checks of the two-block formula, thresholds and equality argument."""
from fractions import Fraction as R
from itertools import combinations
from math import comb
if not __debug__:raise RuntimeError('enable assertions')
h=R(720,7619);g=R(197523360,24380792381)
T=[frozenset(c) for c in combinations(range(6),3)]
def edges(s):
    return {v:{w for w in s if len(v&w)==2}for v in s}
def is_path(s):
    g=edges(s)
    if sorted(map(len,g.values()))!=[1,1,2,2,2]:return False
    A={s[0]}
    for i in range(4):A|=set().union(*(g[v] for v in A))
    return len(A)==5
assert all(len(N)==9 for N in edges(T).values())
P=[c for c in combinations(T,5) if is_path(c)]
C=sum(all(len(t&v)==2 for v in c) for c in P for t in T)
assert (len(P),C)==(2520,720)
assert 20**5*h==120*len(P)+20*h
assert 20**6*g==720*C+20*g+1080*h
for n in (5,6):
    def adj(i,j):return abs(i-j)==1 or 5 in (i,j)
    mods=[s for k in range(2,n)for s in combinations(range(n),k)
          if all(len({adj(i,j)for j in s})==1 for i in range(n) if i not in s)]
    assert mods==([] if n==5 else [tuple(range(5))])
a=6*h-6*g;b=9*g-24*h;c=12*h-2*g
assert (a,2*b,3*c)==tuple(a*R(v,2925661)for v in [2925661,-24776978,18925656])
der=lambda x:a+2*b*x+3*c*x*x
assert 2*b+6*c/4<0 and c>0 and der(0)>0>der(R(1,4))
q=R('.13123519044318779891755797668969');u=q+R('1e-32')
assert der(q)>0>der(u)
x=R('.84462270609582909646304443965074');v=x+R('1e-32')
assert der(v*(1-v))>0>der(x*(1-x))
assert x>R('.84462') and v<R('.853') and 6*(1-v)/v>R('1.1') and 6*(1-x)/x<R('1.104')
l=R('.0408541203371268687')
assert l<g+a*q+b*u*u+c*q**3<g+a*u+b*q*q+c*u**3<l+R('1e-19')
assert R('.065')**5+(1-x)**6<x**6
assert 6*R('.147')/R('.853')>1 and 1/R('.065')>R('1.104')
def F(x):
    return g*(x**6+(1-x)**6)+6*h*(x**5*(1-x)+x*(1-x)**5)
def root(x):
    return (x**5+5*x*(1-x)**4)*h+(1-x)**5*g
def deriv(x):
    y=1-x
    return 6*g*(x**5-y**5)+6*h*(5*x**4*y-x**5+y**5-5*x*y**4)
for i in range(7):
    d=R(i,6);t=d*(1-d)
    assert F(d)==g+a*t+b*t*t+c*t**3
    assert root(d)==F(d)-d*deriv(d)/6
print('Scalar checks PASS',len(P),C,'L in',l,l+R('1e-19'))
