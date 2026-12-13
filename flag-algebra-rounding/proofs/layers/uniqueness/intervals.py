"""Closed rational intervals. All endpoints are integer multiples of 10**-80."""
from dataclasses import dataclass
from fractions import Fraction
from math import isqrt

SCALE = 10**80


@dataclass(frozen=True)
class Interval:
    lo: int
    hi: int

    def __post_init__(self):
        if self.lo > self.hi:
            raise ValueError("reversed interval")

    def __add__(self, other):
        other = box(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) + (-self)

    def __mul__(self, other):
        other = box(other)
        products = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(products) // SCALE, -(-max(products) // SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = box(other)
        if other.lo <= 0 <= other.hi:
            raise ZeroDivisionError("divisor interval contains 0")
        reciprocal = Interval(SCALE**2 // other.hi, -(-SCALE**2 // other.lo))
        return self * reciprocal

    def __pow__(self, n):
        if not isinstance(n, int) or n < 1:
            raise ValueError("positive integer powers only")
        endpoints = (self.lo**n, self.hi**n)
        low = 0 if n % 2 == 0 and self.lo <= 0 <= self.hi else min(endpoints)
        divisor = SCALE**(n-1)
        return Interval(low // divisor, -(-max(endpoints) // divisor))

    def abs_upper(self):
        upper = max(abs(self.lo), abs(self.hi))
        return Interval(upper, upper)

    def decimal_bounds(self, places):
        def signed_decimal(integer):
            whole, frac = divmod(abs(integer), 10**places)
            return ("-" if integer < 0 else "") + f"{whole}.{frac:0{places}d}"
        step = 10**(80-places)
        return [signed_decimal(self.lo // step), signed_decimal(-(-self.hi // step))]


def box(value, right=None):
    if right is not None:
        return Interval(box(value).lo, box(right).hi)
    if isinstance(value, Interval):
        return value
    if isinstance(value, int):
        return Interval(value*SCALE, value*SCALE)
    exact = Fraction(value)*SCALE
    return Interval(exact.numerator // exact.denominator, -(-exact.numerator // exact.denominator))


def cells(left, right, count):
    left, right = Fraction(left), Fraction(right)
    width = (right-left)/count
    for i in range(count):
        yield box(left+i*width, left+(i+1)*width)


def phi(t):
    return t*(1-t)**2


def dphi(t):
    return (1-t)*(1-3*t)


floor_sqrt = isqrt(3*SCALE**2)
rho = (Interval(floor_sqrt, floor_sqrt+1)-1)/2
C = phi(rho)/(1-rho**3)
B = phi(rho)/(1-rho**4)
M = box("0.025")


def value_bounds(s):
    curvature = Interval(0, M.hi)
    return C-B*s+curvature*s**2/2, -B+curvature*s
