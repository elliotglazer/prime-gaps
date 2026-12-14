"""Directed integer intervals for the independent 158 transform audit.

Each endpoint is an integer in units of 2^-224. There is no binary
floating-point computation in the comparisons. Printed floats are diagnostics.
"""
from fractions import Fraction as F
from math import factorial

P = 224
D = 1 << P


class I:
    __slots__ = ("lo","hi")

    def __init__(self, lo, hi):
        assert type(lo) == type(hi) == int and lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        b = grid(other)
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __sub__(self, other):
        b = grid(other)
        return I(self.lo - b.hi, self.hi - b.lo)

    def __rsub__(self, other):
        return grid(other) - self

    def __mul__(self, other):
        if type(other) == int:
            a,b=self.lo*other,self.hi*other
            return I(min(a,b),max(a,b))
        b = grid(other)
        z = (self.lo*b.lo,self.lo*b.hi,self.hi*b.lo,self.hi*b.hi)
        return I(min(z) >> P, -((-max(z)) >> P))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if type(other) == int:
            assert other > 0
            return I(self.lo//other, -((-self.hi)//other))
        b = grid(other)
        assert b.lo > 0
        return self * I(D*D//b.hi, -((-D*D)//b.lo))

    def __rtruediv__(self, other):
        return grid(other) / self

    def __pow__(self, n):
        assert type(n) == int and n >= 0
        v = grid(1)
        for _ in range(n):
            v = v * self
        return v

    def __abs__(self):
        a,b = abs(self.lo),abs(self.hi)
        return I(0 if self.lo <= 0 <= self.hi else min(a,b),max(a,b))

    def __lt__(self, other):
        return self.hi < grid(other).lo

    def __gt__(self, other):
        return self.lo > grid(other).hi

    def __le__(self, other):
        return self.hi <= grid(other).lo

    def widen(self):
        return I(self.lo-1,self.hi+1)

    def upper(self):
        return F(self.hi,D)


def grid(x):
    if isinstance(x,I):
        return x
    if type(x) == int:
        return I(x*D,x*D)
    assert isinstance(x,(str,F))
    y = F(x)*D
    return I(y.numerator//y.denominator,-((-y.numerator)//y.denominator))


def atan_inverse(k):
    # Alternating series at 1/k, 60 terms.
    x = F(1,k)
    total = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(60))
    return I(grid(total).lo,grid(total+x**121/121).hi)


pi = 16*atan_inverse(5) - 4*atan_inverse(239)
assert grid("3.14159265358979323846")-grid("1e-18") < pi < grid("3.14159265358979323846")+grid("1e-18")


def exp(x):
    x = grid(x)/32
    assert abs(x) < F(1,2)
    # The degree-48 remainder is less than one grid interval.
    assert 2*D < (1<<49)*factorial(49)
    t = grid(1)
    for j in range(48,0,-1):
        t = 1+x*t/j
    t = t.widen()
    for _ in range(5):
        t = t*t
    return t


def log(x):
    x = grid(x)
    y = (x-1)/(x+1)
    assert abs(y) < F(1,3)
    # Twice the tail starting at degree 151.
    assert 2*D*9 < 8*151*3**151
    t = grid(0)
    z = y*y
    for j in range(149,0,-2):
        t = t*z + grid(1)/j
    return (2*y*t).widen()


def rotation(x):
    x = grid(x)
    assert abs(x) < 2
    # Real Taylor theorem. Cosine through degree 72, sine through 73.
    assert D*2**73 < factorial(73) and D*2**74 < factorial(74)
    u = v = grid(1)
    z = -x*x
    for j in range(72,0,-2):
        u = 1+z*u/(j*(j-1))
        v = 1+z*v/(j*(j+1))
    return u.widen(), (v*x).widen()


def self_test():
    vals=[F(a,b) for a in (-19,-2,0,1,7) for b in (3,128,1001)]
    for a in vals:
        for b in vals:
            x,y=grid(a),grid(b)
            cases=[(x+y,a+b),(x-y,a-b),(x*y,a*b)]
            if b>0:
                cases.append((x/y,a/b))
            for interval,exact in cases:
                assert interval.lo<=exact*D<=interval.hi
    for x in (grid(0),grid(1)/7,pi/2):
        c,s=rotation(x)
        identity=c*c+s*s
        assert identity.lo<=D<=identity.hi
    for x in (grid(1),grid(3)/2,grid(19)/10):
        y=exp(log(x))
        assert y.lo<=x.lo<=x.hi<=y.hi
    for x in (grid(0),grid(-1)):
        try:
            grid(1)/x
        except AssertionError:
            continue
        raise AssertionError("accepted invalid denominator")
