from bern import *
def run():
    r=sy.symbols('r:4')
    h=sy.symbols('h:4')
    s=sy.Symbol('s')
    y=[a*(1-b) for a,b in zip(r,h)]
    c={r[i]:(1-s)/3 if i<3 else s for i in range(4)}
    # derivative in the first ordinary density, at coincident left and right masses
    g=Q(45,8)*(-2*r[0]**2*sum(r[j]*y[j]*(1-y[0]-y[j])*(1-3*y[0]-y[j])for j in range(1,4))+r[0]**4*(1-r[0])**2*h[0]*(2-3*h[0]))
    W=list(h)+[s]
    for a,b,t in [(('.04','.08'),('.256','.264'),'.00055'),(('.08','.23'),('.263','.298'),'.0011')]:
        T=[(0,'.013')]*3+[a,b]
        prove('density derivative',-g.subs(c)-Q(t),W,T)
        for i,j in [(0,1),(0,3),(1,2),(1,3)]:
            v=(sy.diff(g,r[i])-sy.diff(g,r[j])).subs(c)/2
            for k in (1,-1):
                prove('mass / density',Q('.088' if i==0 else '.01')-k*v,W,T)
if __name__=='__main__':run()
