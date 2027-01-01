from nominal import *
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'kernel'))
from peak import g as profile,x as sx
# Verify all central bounds only where the center equation holds.
def check_margin(j,L,U,target,rank):
    p=margin(0,j,v,w,h,s,rank)
    T=[(Q(L),Q(U)),(Q('.256'),Q('.298'))]
    B=box(core(p-Q(target),[h,s,v,w]),T+[(0,'.036')]*2)
    A=box(core(sy.diff(profile,sx).subs(sx,s),[h,s]),T)
    ok=[0,0]
    def visit(A,B,k):
        if A.min()>0 or A.max()<0:ok[0]+=1;return
        if B.min()>0:ok[1]+=1;return
        assert k<50
        for x,y in zip(halve(A,k%2),halve(B,k%2)):visit(x,y,k+1)
    visit(A,B,0);print(j,L,U,target,B.shape,ok,flush=True)
def run():
    for j in [1,3]:
        for T in [('.04','.08','.014',False),('.08','.125','.007',False),('.125',Q(1,7),'.007',True),(Q(1,7),'.17','.007',False),('.17','.23','0',False)]:
            check_margin(j,*T)
    prove('far',Q('.0659224')-profile,[sx,h],[('.256','.298'),('.17','.23')])
if __name__=='__main__':run()
