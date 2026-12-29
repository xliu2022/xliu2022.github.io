"""Rational checks on a cover of the possible u-interval, in proof order."""
from verify8 import *
from functools import lru_cache
base=here/'cert'
@lru_cache(None)
def m(tag):return np.load(base/(tag+'.npz'),allow_pickle=False)['m'].astype(object)
slack={k:F(v)for k,v in json.loads((here/'bounds8.json').read_text()).items()}
slopes={k:list(map(F,v))for k,v in json.loads((here/'bounds7.json').read_text()).items()}
lo,hi='.30594915','.34995238'
u0,u1='.3448','.34634'
l='.08991073600177'
get=lru_cache(None)(pts())
def check(tag,a,b,target=l,trial=False,wide=False):
 r,c,rad=certs[tag];r=F(r);c=F(c);w=m(tag)
 assert tag not in penalties
 if rad is None:
    if wide:
        assert tag=='uu3'
        z=w[6:]-m('nr2')[6:]
        ymin,ymax=[v+F(k,n)for v,k in zip(slopes['nr2'],[min(z),max(z)])]
    else:
        if tag!='nr2':assert F(u0)<=F(a)<=F(b)<=F(u1)
        ymin,ymax=slopes[tag]
 V=get(a,b)
 assert V and F(lo)<=F(a)<=F(b)<=F(hi)
 def term(u):
    if rad is not None:return F(w[6],n)*(F(rad)**2-(u-c)**2)
    return min((u-c)*ymin,(u-c)*ymax)
 js=[total(w[:6],*x)for x in V]
 assert min(js)>0
 limit=max(r-(slack[tag]+term(x[1]))/j for j,x in zip(js,V))
 if not trial:
    print(tag,a,b,' J>=%.6g'%float(min(js)),'bound≈%.12f'%float(limit),'<',target,flush=True)
    assert limit<F(target)
 return limit
if __name__=='__main__':
 check('ft250',lo,'.333')
 check('mt200','.333','.342')
 check('vm69.9','.342',u0)
 check('uu3',u1,hi,wide=True)
 check('gg34',u0,'.34589')
 check('uuhi11','.34589','.346204')
 check('uu3','.346334',u1)
 check('uuhi11','.346204','.3463065','.0899127')
 check('uu3','.3463065','.346334','.0899127')
 print('F63, joint upper bound PASS')
