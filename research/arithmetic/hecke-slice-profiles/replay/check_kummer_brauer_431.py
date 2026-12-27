"""Exact inputs for the product and Kummer surface of conductors 431 and 228442499.

Python 3, standard library. Run without -O. All point counts are exhaustive.
"""

from fractions import Fraction as Q
from math import gcd, isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def cubic(coeffs, x):
    a, b, c = coeffs
    return ((x + a) * x + b) * x + c


def complete_square(model):
    a1, a2, a3, a4, a6 = model
    return (a2 + Q(a1 * a1, 4), a4 + Q(a1 * a3, 2), a6 + Q(a3 * a3, 4))


def invariants(coeffs):
    a, b, c = coeffs
    disc = a*a*b*b - 4*b**3 - 4*a**3*c - 27*c*c + 18*a*b*c
    return 16 * (a*a - 3*b), 16 * disc


def mod(t, p):
    return t.numerator * pow(t.denominator, -1, p) % p


def character(t, p):
    v = pow(mod(t, p), (p - 1) // 2, p)
    return -1 if v == p - 1 else v


def trace(coeffs, p):
    return -sum(character(cubic(coeffs, x), p) for x in range(p))


E = complete_square((1, -1, 1, -9, -8))
F = (0, -139, -634)
H = complete_square((1, 1, 1, -7139512, -280704426840))
gamma = Q(-19321, 2536)
h = 634 * cubic(F, gamma)
r = Q(-75313433, 10144)
assert h == -Q(530029, 5072)**2
assert 61 * 8689 == 530029 and 431 * 530029 == 228442499
for p in (3, 7, 19, 61, 431, 8689):
    assert all(p % i for i in range(2, isqrt(p) + 1))

# After clearing denominators the two identities have degree at most three.
for x in range(4):
    assert cubic(F, 4*x - 1) == 64 * cubic(E, x)
    assert (x - gamma)**3 * cubic(H, h / (x - gamma) - r) == 634*h**2 * cubic(F, x)
# Degree four identity giving the square ratios of root differences.
for x in range(5):
    assert (2*x*x - 139)**2 - 2536*(x - gamma) == 4*x*cubic(F, x)
assert invariants(E) == (417, -431)
assert invariants(H) == (342696577, -431 * 530029**4)
for model in E, H:
    c4, delta = invariants(model)
    assert gcd(int(c4), int(delta)) == 1
assert invariants(F)[1] == -431 * 16**3
assert all(cubic(F, x) % 3 for x in range(3))
assert (-431) % 8 == 1
assert [(trace(F, p), trace(H, p)) for p in (7, 19)] == [(2, -2), (7, 3)]
print("Models, discriminants, root matching and traces at 7 and 19 verified.")


def local_row(p, roots, simple, repeated, digit, x, u, d, y0, w0):
    # Three distinct roots of F and H=(X-simple)(X-repeated)^2 modulo p.
    assert len(set(roots)) == 3 and all(cubic(F, a) % p == 0 for a in roots)
    a = mod(gamma, p)
    assert a in roots and simple != repeated
    for t in range(3):  # monic cubics, difference of degree at most two
        assert mod(cubic(H, t) - (t-simple)*(t-repeated)**2, p) == 0
    assert mod(-r, p*p) == repeated + digit*p and 0 < digit < p
    assert u == repeated and character(repeated - simple, p) == -1
    # The square roots modulo p lift, and the last sign tests the Hilbert symbol.
    assert character(d, p) == -1
    assert mod(Q(cubic(F, x), d), p) == y0*y0 % p != 0
    assert mod(cubic(H, u) / (p*p*d), p) == w0*w0 % p != 0
    assert character(d*(x-a), p) == -1
    print(f"p={p}: (x,u,d)=({x},{u},{d}), square roots {y0},{w0}, invariant 1/2.")


local_row(61, (13, 51, 58), 11, 32, 47, 2, 32, 2, 6, 17)
local_row(8689, (927, 1270, 6492), 3208, 3826, 8668, 5, 3826, -1204, 1, 2794)
