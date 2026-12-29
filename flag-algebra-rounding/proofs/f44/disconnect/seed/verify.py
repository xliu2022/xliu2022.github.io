"""Audit the six-root cut certificate. All inequalities checked over Q."""
from itertools import combinations,permutations
from fractions import Fraction as Q
import sys
from pathlib import Path
if not __debug__:raise RuntimeError('enable assertions')
tags=[1187,1197,1199,1260,1261,1270,1271,3308,3448,3449,3452,3453,3885,3948,3958,3959,7917]
def bit(i,j):
    u,v=sorted((i,j))
    return 1<<(v*(v-1)//2+u)
def image(mask,order):
    return sum(bit(order[i],order[j])for i,j in combinations(range(len(order)),2)if mask&bit(i,j))
tag={}
for j,m in enumerate(tags):
    reached={0}
    for _ in range(5):
        reached.update({y for x in reached for y in range(6) if x!=y and m&bit(x,y)})
    assert len(reached)==6
    for p in permutations(range(6)):
        b=image(m,p)
        assert tag.setdefault(b,j)==j
assert len(tag)>0
def coefficients(code):
    assert code[0]=='G'
    bits=''.join(format(ord(c)-63,'06b')for c in code[1:])
    def edge(u,v):return int(bits[bit(u,v).bit_length()-1])
    for x,y in combinations(range(8),2):
        S=[i for i in range(8)if i not in (x,y)]
        t=sum(edge(S[i],S[j])*bit(i,j)for i,j in combinations(range(6),2))
        if t not in tag:continue
        a=int(any(edge(x,v)for v in S)); b=int(any(edge(y,v)for v in S))
        yield tag[t],a+b,a*b,(a^b)*edge(x,y)
def main():
    hosts=Path(sys.argv[1]).read_text().split()
    scores=Path(sys.argv[2]).read_text().splitlines()
    assert len(hosts)==12346 and len(scores)==12349 and scores[-3].startswith('mask 18521 ')
    low=Q('.0408541203371268')
    left,right,k=map(Q,sys.argv[3:6])
    rates=list(map(Q,sys.argv[6:]))
    if len(rates)==1:rates*=17
    assert len(rates)==17 and min(rates)>=0 and 0<left<right<=1 and k>0
    A=k*4/(right-left)**2
    value=[]
    for host,s in zip(hosts,scores):
        base=Q(int(s),40320<<86)
        adj=sum(rates[j]*(e-A*((left+right)*ab/2-prod-left*right))for j,ab,prod,e in coefficients(host))*Q(1,28)
        value.append(base+adj)
    mx=max(value)
    print('6-anchor cut',left,right,k,'all 12346 hosts verified')
    print('max',mx,'max-L0',float(mx-low),'index',value.index(mx))
    assert mx<low
    if (left,right,k)==(Q('.818'),Q('.857'),Q('.0006')):
        assert set(rates)=={Q('.15')}
        assert low-mx>Q('3.44e-7') and (low-mx)/(rates[0]*k)>Q('.00383')
        assert mx==Q(331895315519913307023416798851,8123981507810308054025502720000)
    elif (left,right,k)==(Q('.809'),Q('.853'),Q('.00115')):
        assert set(rates)=={Q('.113')} and low-mx>Q('7.26e-8')
        assert mx==Q(15804644171162227267750089,386856262276681335905976320)
    print('STRICT NEGATIVITY PASS')
if __name__=='__main__':main()
