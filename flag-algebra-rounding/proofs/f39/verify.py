"""Rebuild the order-eight certificates and check each row using integers."""
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
import gzip
import json
import math
import numpy as np

ROOT = Path(__file__).resolve().parent
OLD = ROOT
from products import BLOCKS, CASES, check_complete_flags, enumerate_products

LOWER = Q(6289542711256585,10**17)
if (144*LOWER+70)**2 >= 6250:
    raise ValueError('Candidate lower endpoint is too large.')


def scores(path, terms_path, hosts, raw, weighted, collect=False, objective_rows=None):
    z=path if isinstance(path,dict) else json.loads(gzip.decompress(path.read_bytes()))
    name=z['objective']
    if objective_rows is not None:
        numerator,den=objective_rows
    elif collect:
        numerator,den=np.zeros(len(hosts),dtype='i8'),1
        assert name=='ordinary'
    else:
        raise ValueError('Missing objective')
    basebits=46
    scales=z['block_multipliers']
    m=z['density_multiplier']
    if m<0 or len(scales)!=len(BLOCKS) or min(scales)<0:
        raise ValueError('Invalid multiplier.')
    scalar=1<<z['multiplier_bits']
    common=scalar*(1<<(2*basebits))
    extra=common//(1<<(2*z['square_bits']))
    assert extra*(1<<(2*z['square_bits']))==common
    vectors=defaultdict(list)
    for b,v in z['squares']:
        assert 0<=b<len(BLOCKS) and len(v)==BLOCKS[b]['n']
        vectors[b].append(v)
    coeff=[]
    from contextlib import ExitStack
    with ExitStack() as stack:
        archive=stack.enter_context(np.load(OLD/'certificates/F39.npz',allow_pickle=False))
        full=None
        if 'factor_file' in z:
            full=stack.enter_context(np.load(ROOT/z['factor_file'],allow_pickle=False))
            assert set(full.files)=={f'F{b}' for b in range(len(BLOCKS))}
        for b,meta in enumerate(BLOCKS):
            n=meta['n']
            if scales[b] and b<169:
                assert archive[f'L{b}'].dtype.kind=='i' and archive[f'L{b}'].shape[0]==n
                F=archive[f'L{b}'].astype(object)
                G=(F@F.T)*scales[b]
            else:
                G=np.zeros((n,n),dtype=object)
            if vectors[b]:
                V=np.array(vectors[b],dtype=object);G+=extra*(V.T@V)
            if full is not None:
                factor=full[f'F{b}']
                assert factor.ndim==2 and factor.shape[0]==n and factor.dtype.kind=='i'
                F=factor.astype(object)
                G+=extra*(F@F.T)
            coeff.extend(int(G[i,j]) for i in range(n) for j in range(i+1))
    coeff=np.array(coeff,dtype=object)
    arr=np.memmap(terms_path,dtype='u4',mode='r')
    at=0; target=CASES.index(39); Z=math.lcm(den,28*scalar,LOWER.denominator*scalar,40320*common)
    maximum=None;arg=None
    values=[] if collect else None
    for h in range(len(hosts)):
        nn=int(arr[at]);hit=int(arr[at+1+target]);at+=1+len(CASES)
        terms=arr[at:at+2*nn].reshape(-1,2);at+=2*nn
        gram=int(terms[:,1].astype(object)@coeff[terms[:,0]])
        val=(int(numerator[h])*(Z//den)+m*hit*(Z//(28*scalar))
             -m*LOWER.numerator*(Z//(LOWER.denominator*scalar))+gram*(Z//(40320*common)))
        if maximum is None or val>maximum:maximum=val;arg=h
        if collect:values.append(Q(val,Z)+LOWER)
    assert at==len(arr)
    val=Q(maximum,Z)
    if collect:return values
    print(name,len(hosts),'maximum',str(val),'host',arg,flush=True)
    return dict(objective=name,maximum=str(val),host=arg,hosts=len(hosts))
