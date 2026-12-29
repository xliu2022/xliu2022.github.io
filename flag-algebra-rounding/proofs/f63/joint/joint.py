"""Joint clipping after the preliminary exact bounds of conclude.py."""
from conclude import *
from math import lcm,gcd
from verify import vertices

pol=json.loads((here/'poly/certs/combined.json').read_text())
def row(fn):
 # fn(d,u,v)<=0. Variables scaled by 1e8, as in poly.
 c=fn(F(0),F(0),F(0))
 h=[fn(*[F(i==j)for j in range(3)])-c for i in range(3)]+[-10**8*c]
 den=lcm(*(x.denominator for x in h))
 num=[int(x*den)for x in h]
 g=gcd(*num)
 assert g
 return [x//g for x in num]
names=['uuhi11','uuhi16','uu3','ralo9','gg34','ld1','hv2','hq2','nr2']
def residual(name,p,L=F(l),q=F(0)):
 d,u,v=p
 r,c,_=certs[name]
 z=slack[name]+(L-F(r))*total(m(name)[:6],d,u,v)+min((u-F(c))*y for y in slopes[name])
 if name in penalties:
    var,k,b=penalties[name]
    z+=F(k)*({'d':d,'v':v,'Q':q}[var]-F(b))
 return z
def clip(a,b,L=F(l),q=F(0)):
 middle=(a+b)/2
 rows=pol+[row(lambda d,u,v:a-u),row(lambda d,u,v:u-b)]
 for tag in names:
    r,c,_=certs[tag]
    assert not a<F(c)<b
    y=slopes[tag][middle<F(c)]
    k=F(0);var='Q';origin=F(0)
    if tag in penalties:
        var,fac,ct=penalties[tag];k,origin=F(fac),F(ct)
    rows.append(row(lambda d,u,v:slack[tag]+(L-F(r))*total(m(tag)[:6],d,u,v)+(u-F(c))*y+k*({'d':d,'v':v,'Q':q}[var]-origin)))
 out=[tuple(y/10**8 for y in x)for x in vertices(rows)]
 for p in out:
    assert a<=p[1]<=b
    for name in names:
        assert total(m(name)[:6],*p)>0 and residual(name,p,L,q)<=0
 return out
def run(cuts):
 assert cuts==sorted(cuts) and cuts[0]==F(".346204") and cuts[-1]==F(".346334")
 vv=get('.346204','.346334')
 assert vv and all(total(m(tag)[:6],*x)>0 for tag in names for x in vv)
 assert all(slopes[tag][0]<=slopes[tag][1] for tag in names)
 allv=[];mx=F(0)
 for a,b in zip(cuts,cuts[1:]):
    V=clip(a,b)
    if V:
        hi,tag=min((max(F(l)-residual(name,x)/total(m(name)[:6],*x)for x in V),name)for name in names)
        print('u',float(a),float(b),len(V),tag,'estimate',float(hi))
        mx=max(mx,hi)
        allv.extend(V)
 q=max(-residual('hq2',p)/F(penalties['hq2'][1]) for p in allv)
 ranges=[(min(z),max(z))for z in zip(*allv)]
 print('ranges',[(float(x),float(y)) for x,y in ranges])
 print('preliminary upper',float(mx),'Q',float(q))
 return ranges,mx,q
if __name__=='__main__':
 cuts=list(map(F,['.346204','.3463144','.3463144035686845','.346334']))
 ranges,mx,q=run(cuts)
 for (x,y),lo_,hi_ in zip(ranges,['.4575635','.3462296','.1000900'],['.4601635','.3463325','.1017982']):
    assert F(lo_)<x<=y<F(hi_)
 assert q<F('.000608')
 # For Lambda at least this value the entire polytope is empty.
 for a,b in zip(cuts,cuts[1:]):
    assert not clip(a,b,F('.089912295'))
    print('Excluded Lambda >= .089912295 on',a,b)
 print('All joint bounds PASS')
