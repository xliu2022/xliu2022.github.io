from dataclasses import dataclass
from fractions import Fraction as Q
from typing import Any
@dataclass
class Stats:
    length: Any
    inc: Any
    fork: Any
    target: Any
    def plus(self,B):
        return Stats(self.length+B.length,self.inc+B.inc+self.length*B.length,
                     self.fork+B.fork,self.target+B.target+self.length*B.fork)
    def minus(self,B):
        return Stats(self.length+B.length,self.inc+B.inc,
                     self.fork+B.fork+B.length*self.inc,self.target+B.target)
def up(x):
    return Stats(x,x*x/2,0,0)
def tail(x,mu):
    return Stats(x,0,mu*x**3/6,0) # inc unused only when on the right of a skew sum
def density(w,mu):
    base=tail(w[-1],mu)
    # build outward from peak
    n=len(w)//2
    cur=up(w[n])
    for i in range(n+1,len(w)):
        cur=cur.minus(up(w[i]) if i+1<len(w) else base)
        j=2*n-i
        cur=(up(w[j]) if j else Stats(w[0],0,0,0)).plus(cur)
    return cur.target*24/(sum(w)**4-w[0]**4)
w0=['0.2174127723536347308692444843','0.0170598057899242722740620549','0.0516101402487892270230230972','0.4340722809873864994312953007','0.1479895625950390496250611829','0.0764457255805656971383351365','0.0554097124446605236389787433']
