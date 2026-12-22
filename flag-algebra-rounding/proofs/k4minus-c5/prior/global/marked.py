"""Additional joint bound on the two markings, with colour mass penalty."""
import terms,os,json,math,sys
from fractions import Fraction as F
# a,b,v,v7,penalty,delta,center
spec={
 'reach':('.073796','.07417','.205','.187','.475',0,'0'),
 'joint187':('.07417','.07655','.205','.187','.45',0,'0'),
}
def inputs(label='reach'):
 lo,hi,v,v7,k,delta,center=spec[label]
 penalty=F(k)
 root=terms.root
 cwd=os.getcwd()
 try:
    os.chdir(root)
    d=json.loads((root/'certs'/(label+'.json')).read_text())
    assert d['mode']=='joint' and d['delta']==delta
    assert [F(d[k]) for k in ('a','b','v','v7','center','c','penalty')]==list(map(F,(lo,hi,v,v7,center,'15')))+[penalty]
    path,mul,*c=terms.form.score(label)
    w=F(d['multipliers'][3],10**11)
    den=4*10**22
    C=[F(i,den*mul) for i in c]
    C[1+27]+=w*penalty/168
    C[1+26]-=w*penalty/2352
    D=math.lcm(den,*(x.denominator for x in C))
    assert w>0 and len(c)==42
    for a in range(4):
        for b in range(a+1):
            assert (a*(a-1))*C[27]+b*(b-1)//2*C[28]==w*penalty/56*(F(b*(b-1),6)-F(a*(a-1),42))
    return [' '.join(map(str,[path,delta,D//den,*[int(x*D) for x in C]]))+'\n',
            ' '.join(map(str,[path,delta,*[math.ceil(x*10**11) for x in C]]))+'\n']
 finally:os.chdir(cwd)
if __name__=='__main__':print(inputs()[int(sys.argv[1])],end='')
