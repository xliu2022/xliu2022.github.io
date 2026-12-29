from tables import *
from extra import extra
import sys
scale=10**14
low=8991073600177
def payload(Y):
 D=indicators(Y);D.update(extra(Y));a=D['a'];aa=D['aa'];A=D['d'];F=D['f'];m=D['M0'];h=D['M1'];t=scale;l=low
 B=np.column_stack([t*a-l*A,t*aa-l*(5040-A),t*F-l*5040,t*h-(295*t//1000)*m,(699*t//1000)*m-t*h]+[t*D['r'+str(j)]for j in range(6)])
 u=(((Y&7)==3).sum(0)*3)
 V=np.column_stack((A,u,D['k3']))
 return B,V
