"""Exact q spectrum. Two implementations use different coordinates and sums."""
from fractions import Fraction as F
from heapq import merge
from math import lcm
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import argparse
if not __debug__:
    raise RuntimeError("Assertions required.")
base=Path(__file__).resolve().parent
L,H=F(4,57),F(1,13)
U,Q=F(".073796"),F(447812343269,5850000000000)
C=81*2401
def addition(A,B):
    # Merge the sorted translates of B. Endpoints may be integer or Fraction.
    def shift(u,v):
        for x,y in B:
            yield (x+u,y+v)
    out=[]
    for a,b in merge(*(shift(u,v) for u,v in A)):
        if out and out[-1][1]>=a:
            if out[-1][1]<b:
                out[-1]=(out[-1][0],b)
        else:
            out.append((a,b))
    return out

def scaled(a,d):
    n=a*d
    assert n.denominator==1
    return n.numerator
def iterate(with_middle):
    d=lcm(L.denominator,H.denominator)
    if with_middle:
        d=lcm(d,U.denominator,Q.denominator)
    words=[(scaled(L,d),scaled(H,d))]
    expected=[3,9,15,16,16] if with_middle else [2,12,190,646,714,714]
    for depth,count in enumerate(expected,1):
        # Compute directly in q coordinates. All endpoints have denominator d.
        pair=addition(words,words)
        triple=addition(words,pair)
        seven=addition(triple,addition(pair,pair))
        low=[(81*(168*d+a),81*(168*d+b)) for a,b in seven]
        high=[(2401*(6*d+a),2401*(6*d+b)) for a,b in triple]
        mid=[(scaled(U,C*d),scaled(Q,C*d))] if with_middle else []
        nxt=low+mid+high
        print("depth",depth,"parts",len(low),len(mid),len(high),"total",len(nxt))
        assert len(nxt)==count
        assert all(a<b for a,b in nxt)
        assert all(x[1]<y[0] for x,y in zip(nxt,nxt[1:]))
        equal=nxt==[(C*a,C*b) for a,b in words]
        assert equal==(depth==len(expected))
        if equal:break
        d*=C
        words=nxt
    result=[(F(a,d),F(b,d)) for a,b in words]
    assert result[0][0]==L and result[-1][1]==H
    if not with_middle:
        assert len(low)==236 and len(high)==478
        assert result[235][1]==(24+H)/343 and result[236][0]==(2+L)/27
    else:
        assert len(low)==6 and len(high)==9
        assert result[6]==(U,Q)
    return result

def simpler_outer_check(actual):
    # Direct sums of exact fractions, one child at a time.
    def step(A):
        cur=[(F(0),F(0))]
        for r in range(1,8):
            raw=sorted((x+u,y+v) for x,y in cur for u,v in A)
            cur=[]
            for x,y in raw:
                if not cur or x>cur[-1][1]:
                    cur.append((x,y))
                else:
                    cur[-1]=(cur[-1][0],max(y,cur[-1][1]))
            if r==3:
                hi=[((6+x)/81,(6+y)/81) for x,y in cur]
        return [((168+x)/2401,(168+y)/2401) for x,y in cur]+[(U,Q)]+hi
    p=[(L,H)]
    for _ in range(4):
        p=step(p)
    assert actual==p==step(p)

def normalized_tsv(name,intervals,save):
    # Include exact q values and common-denominator coordinates for the C++ check.
    z=[((a-L)/(H-L),(b-L)/(H-L)) for a,b in intervals]
    d=lcm(*(v.denominator for pair in z for v in pair))
    if name=="mixed":assert d<=C**5
    tsv="q_lo\tq_hi\tz_lo_num\tz_hi_num\tz_den\n"
    for (a,b),(x,y) in zip(intervals,z):
        tsv+=f"{a}\t{b}\t{scaled(x,d)}\t{scaled(y,d)}\t{d}\n"
    tab=base/(name+".tsv")
    if save:tab.write_text(tsv)
    assert tab.read_text()==tsv
    width=sum(b-a for a,b in intervals)
    print(name,"z denominator",d,"q length",width,"relative",float(width/(H-L)))
    return tab

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument('--save',action='store_true',help='regenerate the two tables')
    args=parser.parse_args()
    mixed=iterate(False)
    outer=iterate(True)
    simpler_outer_check(outer)
    for a,b in mixed:assert any(x<=a and b<=y for x,y in outer)
    table=normalized_tsv("mixed",mixed,args.save)
    normalized_tsv("outer",outer,args.save)
    with TemporaryDirectory() as temp:
        exe=Path(temp)/'check'
        run(['g++','-O3','-std=c++17',base/'check.cpp','-o',exe],check=True)
        run([exe,table],check=True)
    print('PASS exact spectrum')
