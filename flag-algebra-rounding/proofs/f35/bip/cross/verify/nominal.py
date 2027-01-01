from bern import *
u,s,h,v,w=sy.symbols('u s h v w')
def K(x,y):return (1-x-y)*((x+y)*(1-x-y)-2*x*y)
def Kx(x,y):return (1-x-y)**2-(2*x+4*y)*(1-x-y)+2*x*y
def m(x,y):return y*(1-x-y)*(1-3*x-y)
def margin(i,j,v,w,h,s,q):
    x=(1-s)/3
    a=[x]*3+[s]
    c=[x]*3+[s*(1-h)]
    def V(i,j,z,t):
        d=c[i];b=c[j];k=K(d,b);kx=Kx(d,b)
        R=Q('.016') if q and i==3 else Q(0)
        p=Q('1.002')*a[i]*(1-a[i]-z)**2
        D=sum(a[l]*m(d,c[l])for l in range(4)if l!=i)
        A=Q('.998')*(k+kx*(b-t))+p+2*R
        return Q('.998')*k*(d-z)-D-p*(a[i]-d+z)-R*z-A**2*z/(4*(Q('.090')-R))
    return V(i,j,v,w)+V(j,i,w,v)+6*v*w-Q('.00006')
if __name__=='__main__':
 for q in [False,True]:
    for j in [1,3]:
        z=margin(0,j,v,w,h,s,q)
        P=sy.lambdify([v,w,h,s],z)
        a=np.linspace(0,.036,40)
        for t in [.04,.08,.11,.125,.135,1/7,.15,.17,.19,.2,.21,.23]:
            if q and not (.125<=t<=1/7): continue
            T=.276+.22*(t-1/7)+.4*(t-1/7)**2
            V=P(a[:,None],a,t,T)
            print(q,j,round(t,4),round(1000*V.min(),3),[round(a[k],3)for k in np.unravel_index(np.argmin(V),V.shape)])
