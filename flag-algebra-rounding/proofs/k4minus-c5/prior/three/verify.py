"""Exact colour checks, conditional only on the previous global d <= .25063."""
from fractions import Fraction as R
from pathlib import Path
import subprocess as sp, sys
root=Path(__file__).parent.resolve()
import argparse,tempfile
if not __debug__:raise RuntimeError('Enable assertions')
parser=argparse.ArgumentParser()
old_root=root.parent/'old'
if not old_root.is_dir():
    old_root=root.parents[1]/'seven'/'release'
parser.add_argument('--old',type=Path,default=old_root,help="Prior seven/release directory containing cut/")
args=parser.parse_args()
old=args.old.resolve()/'cut'
def build(src):
    name=tmp/src.stem
    sp.run(['g++','-O3','-std=c++17','-UNDEBUG','-fsanitize=undefined','-fno-sanitize-recover=undefined',src,'-o',name],check=True,cwd=tmp)
    return name
def existing():
    for x in ('pre','enhance','size'):
        sp.run([build(old/(x+'.cpp'))],check=True,cwd=tmp)
    exe=build(old/'exact.cpp')
    for key in ('strength','tight','fine','round2','round3'):
        sp.run([exe,old/(key+'.cert'),'base' if key=='strength' else key],check=True,cwd=tmp)
    for x in map(R,('.23','.45')):
        assert R(3,2)*x*(1-x)**2<R('.205')
    def ratio(eta):
        return 2/R(eta)-1
    for t,k,l,h in [('.205',ratio('.91'),'.285','.385'),('.205',ratio('.9267'),'.289','.38'),('.22',ratio('.987'),'.326','.341'),('.22',ratio('.99728'),'.329','.338')]:
        for a in map(R,(l,h)):
            assert (1-a**3-(1-a)**3/4)/4-k*R(3,2)*a*(1-a)**2+(k-1)*R(t)>0
    for eta,l,h,u,v in [('.987','.326','.341','.25007','.24825'),('.99728','.329','.338','.25002','.24962')]:
        D=(ratio(eta)-1)*(R(2,9)-R('.22'))
        assert R(1,4)+D/(1-R(h)**2)<R(u)
        assert R(1,4)-D/R(l)**3>R(v)
    assert ratio('1.0028')<1
    print('Five earlier colour checks passed',flush=True)
prior=R('.220')
tau=R('.219')
def old_bounds(name,eta,kgoal):
    d=[R(int(x),10**8) for x in (old/(name+'.cert')).read_text().splitlines()[1].split()]
    assert len(d)==1200
    ub=d[1]+d[399]
    um=d[2]+d[297]
    E=R(eta)
    k=(2-E+(prior-tau)*um)/(E-(prior-tau)*ub)
    print(name,'uB,uM',ub,um,'eta',eta,'implied k',k,flush=True)
    global current
    assert E-(prior-tau)*ub>0 and 0<k<R(kgoal)
    current=R(kgoal)
def limits(k,l,h,g,p):
    k,l,h,g,p=map(R,(k,l,h,g,p))
    for a in (l,h):
        assert (1-a**3-(1-a)**3/4)/4-k*R(3,2)*a*(1-a)**2+(k-1)*tau>0
    assert R('.289')<=l<R(1,3)<h<=R('.380')
    assert R('.75')-R('.69')>(R('.38')-R(1,3))*(R('2.25')-2*R('.69'))
    D=(k-1)*(R(2,9)-tau)
    assert R(1,4)+D/(1-h*h)<g
    assert R(1,4)-D/l**3>p
def test(name,k,l,h,g,p,eta,kgoal):
    limits(k,l,h,g,p)
    E=R(eta)
    global current
    assert R(k)==current and 0<E<2 and (2-E)/E<R(kgoal)
    current=R(kgoal)
    args=[R(v)*10**5 for v in [tau,l,h,g,p,k,prior]]+[E*10**8]
    assert all(a.denominator==1 for a in args)
    print(name,'input',k,'next k',kgoal,'args',*args,flush=True)
    sp.run([tmp/'proof',root/(name+'.cert'),*map(str,args)],cwd=tmp,check=True)

with tempfile.TemporaryDirectory() as temp:
    tmp=Path(temp)
    existing()
    build(root/'proof.cpp')
    old_bounds('fine','.98745','1.04211')
    test('c01','1.04211','.32272','.34411','.25016','.24596','.98422','1.033')
    test('c02','1.033','.32388','.34292','.25013','.24687','.98747','1.027')
    test('c03','1.027','.32474','.34203','.25010','.24745','.99002','1.021')
    test('c04','1.021','.32572','.34103','.25008','.24804','.99289','1.015')
    test('c05','1.015','.32687','.33986','.25006','.24861','.99421','1.0117')
    test('c06','1.0117','.32761','.33911','.25005','.24892','.9952','1.011')
    test('c07','1.011','.32778','.33893','.25005','.24899','.99572','1.009')
    test('c08','1.009','.32830','.33840','.25004','.24918','.99703','1.007')
    test('c09','1.007','.32889','.33781','.25003','.24936','.99865','1.003')
    test('c10','1.003','.33041','.33627','.25002','.24973','1.00025','1')
    assert current==1
    print('PASS: T3 >=',tau)
