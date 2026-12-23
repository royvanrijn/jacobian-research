"""Rational bounds for the scalar inequalities in FOUR_CUT_INTERPOLATION.md."""
from fractions import Fraction as F
from math import isqrt


def alternating_atan(x, n):
    return sum((-1)**j * x**(2*j+1)/(2*j+1) for j in range(n+1))


# Machin's identity, alternating bounds.
lo = 16*alternating_atan(F(1, 5), 15)-4*alternating_atan(F(1, 239), 6)
hi = 16*alternating_atan(F(1, 5), 16)-4*alternating_atan(F(1, 239), 5)
pi_lo, pi_hi = F("3.14159265358"), F("3.14159265360")
assert pi_lo < lo < hi < pi_hi


def sqrt_lo(x):
    scale = 10**13
    return F(isqrt(int(x*scale**2)), scale)


phi0_lo = sqrt_lo(1/(2*pi_hi))
phi0_hi = sqrt_lo(1/(2*pi_lo)) + F(1, 10**13)


def poly(x, n, integral=False):
    """Truncate exp(-x) or its integral after substituting x*t^2, 0<=t<=1."""
    term = total = F(1)
    for j in range(1, n+1):
        term *= -x/j
        total += term/(2*j+1) if integral else term
    return total


def tail_hi(x):
    return F(1, 2)-x*phi0_lo*poly(x*x/2, 15, True)


def tail_lo(x):
    return F(1, 2)-x*phi0_hi*poly(x*x/2, 16, True)


a, b = F(".674489"), F(".674490")
assert tail_lo(a) > F(1, 4) > tail_hi(b)
assert 4*poly(b*b, 15)/(2*pi_hi) > F(".4039")
assert 9/(8*pi_lo) < F(".3581")
assert tail_hi(F("1.2")) < F(1, 8)
assert poly(F(".72"), 15) > F(".48")

# On |z| in [x,y], p or 1-p is at most Q(x).
for j in range(2000):
    x, y = F(j, 1000), F(j+1, 1000)
    distance = max(F(0), F(1, 4)-tail_hi(x))
    assert poly(9*y*y/14, 17) + 12*distance**2 >= F(".61")
assert 12*(F(1, 4)-tail_hi(F(2)))**2 >= F(".61")
print("Normal quantile, first moments, curvature and 2000 density intervals passed.")

# An upper sum for the midpoint values and an analytic midpoint remainder.
n = 512
upper = F(0)
for i in range(n):
    q = F(2*i+1, 6*n)
    upper += poly(a*a/(1-q), 12)/(2*pi_lo*sqrt_lo(1-q*q))
base = F(1, 4)-4*(upper/(3*n)+F(10, 27*24*n*n))
assert base > F(".125476")
s = F(".075")
assert poly(s, 7) > F(25, 27)
assert F("1.04")**2*(1-F(".28")**2) < 1
d, c = F(".0457"), F(".61")
scale = F("1.04")*F(2, 3)
loss = scale*(c+9*d)*(s+s*s/2)
bonus = scale*(c*d*(s+s*s/2)-(c+9*d)*F(".3581")*(s*s/2+s**3/3))
assert loss < F(".056") < F(1, 4)
assert bonus > F(".000755")
assert 1-base-bonus < F(".873769")
print("4h > 0.125476, gain > 0.000755, hardness ceiling < 0.873769.")
