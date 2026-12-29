"""Finite rational comparisons in kappa.md."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Run without -O.")
a=F(".26")
assert a*a*F(".00885") < F(".0006")
assert F(".16815824")-F(".09261191")-2*F("1e-8")>F(".0755")
assert F(".23")*2 <= 1-F(".25")
assert F(".54")-F(".25")>a
assert 360*F(".23")==F("82.8")
assert F(".08")-F(".028")==F(".052")
for row in [(".157",".000346",".028","64.146"),
            (".081",".000325",".028","63.945"),
            (".081",".000325",".0054","64.623")]:
    v,z,b,k=map(F,row)
    rate=360**2*a**3*v*z/4*(F(".55")**2/b+1/F(".56"))
    lhs=rate+360*F(".23")*F(".77")
    assert lhs<k
    print("PASS",row,"upper rounded to millionths", -((-lhs*10**6)//1))
