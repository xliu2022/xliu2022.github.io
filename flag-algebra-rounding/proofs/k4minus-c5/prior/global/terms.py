from pathlib import Path
from fractions import Fraction as R
import sys,os,json
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'old/global'))
import form
parameters={'low':('.0625','.073796',0),'high':('.07688','.08355',0)}
def inputs():
 old=Path.cwd();os.chdir(root)
 a=[];b=[]
 try:
    for label,(l,h,delta) in parameters.items():
        m=json.loads((root/'certs'/(label+'.json')).read_text())
        high=label=='high'
        assert (m['a'],m['b'],m['delta'])==(l,h,delta)
        assert m['mode']==('joint' if high else 'r7')
        assert [m['v'],m['c'],m['v7'],m.get('center','0'),m['alpha']]==(['.219','15','.225','.28','0'] if high else ['.225','37','0','0','0'])
        assert len(m['multipliers'])==3+high and all(type(x)==int and x>=0 for x in m['multipliers'])
        name,mul,*co=form.score(label)
        assert len(co)==42
        if label=='high':
            assert m['multipliers'][0]<=8340*10**9 and m['multipliers'][2]<=236*10**11
        a.append(' '.join(map(str,[name,delta,mul,*co])))
        b.append(' '.join(map(str,[name,delta,*[-(-x//(4*10**11*mul))for x in co]])))
 finally:os.chdir(old)
 return ['\n'.join(s)+'\n'for s in (a,b)]
if __name__=='__main__': print(inputs()[int(sys.argv[1])],end='')
