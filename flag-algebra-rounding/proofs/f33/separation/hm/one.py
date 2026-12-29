"""Recheck the single missing edge branch of the earlier three-row inequality."""
import sys
sys.argv[1:]=['.01842','0','1','1']
from widen import *
def C(i):
 return (Y[i]-p*qX-Q('.55')*(sum(X)-X[i]-2*qX))**2
if __name__=='__main__':
 qX=qB*p
 V=Q('2.8')*(X[0]-qX)**2+Q('2.3')*((X[1]-qX)**2+(X[2]-qX)**2)
 V+=Q('4.5')*((a-qA)**2+(t-qT)**2)
 V+=Q('1.4')*(C(1)+C(2))-Q('.20')*C(0)
 assert check(scores(1)[0]-V,Q('.07595'))
 print('PASS S1')
