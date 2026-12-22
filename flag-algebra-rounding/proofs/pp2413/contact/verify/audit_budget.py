from fractions import Fraction as Q
N=10**6
# Net fees have common denominator 12000 * 10^? Use normalized values.
def check(L,s,fee): # L in 1/1000, s in 1/1000, fee in 10^-13
 # q(w)=g w^4-.035*.987/(12*s_real)*[s_real(w-L)-.54w^2]^3
 #       s_real(w-L)-.54w^2 = [s*N*(i-1000*L)-540*(i+1)^2]/(1000*N^2)
 # multiply by 12*s*10^12*N^6
 for i in range((120+L)*1000):
  D=max(0,s*N*(i-1000*L)-540*(i+1)**2)
  net=4365*12*s*10**6*N**2*(i+1)**4-35*987*D**3
  assert net*10 <= fee*12*s*N**6
for L,s,fee in [(4,577,20),(21,1240,15400)]:check(L,s,fee)
# L=0 is nonpositive by division by w^3.
assert Q(4365,10**6)*Q(12,100)<Q(35,1000)*Q(987,1000)*Q(577,1000)**2/12*(1-Q(54,100)*Q(12,100)/Q(577,1000))**3
assert Q(1673,1000)>Q(124,100)*(Q(1006,994)+Q(21,1000)+Q(12,100))**2
print('Passed first and last exemption intervals, per side net < 1.542e−9.')
