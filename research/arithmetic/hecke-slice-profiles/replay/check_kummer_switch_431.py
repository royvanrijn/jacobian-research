"""Cubic specializations switching to the nonsquare unit at 61 or 8689."""
from fractions import Fraction
from math import gcd

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

A, B, C = Fraction(5, 4), Fraction(-14279023, 2), Fraction(-1122817707359, 4)
R = Fraction(-75313433, 10144)
D = -101
# Ordered roots of F (starred first), simple root of H, t at O,O, group size.
LOCAL = {61: ((51, 13, 58), 11, 8, 62),
         8689: ((6492, 927, 1270), 3208, 1, 8642)}
# t, initial F root, index in R + j[3R-L], group order, final x and u.
ROWS = {
    61: [
        (1, 13, 2, 74, 23, 9),
        (4, 51, 2, 56, 21, 54),
        (11, 13, 2, 77, 51, 32),
        (5, 51, 2, 59, 49, 55),
        (3, 51, -2, 62, 16, 37),
        (14, 13, -2, 61, 58, 32),
        (7, 51, -2, 72, 42, 39),
        (6, 13, -2, 63, 39, 18),
        (4, 51, -2, 56, 29, 34),
        (3, 51, 2, 62, 35, 18),
    ],
    8689: [
        (3, 6492, -2, 8669, 100, 666),
        (1, 6492, 2, 8642, 7657, 1902),
        (141, 6492, -24, 8695, 6492, 3826),
        (7, 1270, -2, 8595, 4076, 8568),
        (1, 6492, -2, 8642, 8568, 6659),
        (4, 927, 14, 8830, 1270, 3826),
        (3, 1270, 2, 8669, 3183, 4505),
        (7, 6492, -2, 8595, 1130, 7833),
        (7, 927, 2, 8595, 6816, 806),
        (1, 927, -2, 8642, 6417, 2559),
    ],
}


def mod(x, m):
    return x.numerator * pow(x.denominator, -1, m) % m


def F(x):
    return x**3 - 139*x - 634


def derivative(x):
    return 3*x*x - 139


def count(p, t):
    """Check smoothness over the algebraic closure, then count rational points."""
    a, b, c = (mod(z, p) for z in (A, B, C))
    assert t % p and p > 3  # smooth at infinity
    # H' splits since H has a simple and a double root. F' has no
    # common root with t^2 F-H(u) iff the latter has nonzero discriminant.
    freq = [0]*p
    for u in range(p):
        value = (((u+a)*u+b)*u+c) % p
        freq[value] += 1
        if (3*u*u + 2*a*u+b) % p == 0:
            constant = -634 - value*pow(t*t, -1, p)
            assert (4*139**3 - 27*constant**2) % p
    assert sum(1 for u in range(p) if (3*u*u+2*a*u+b) % p == 0) == 2
    return sum(freq[t*t*F(x) % p] + int((x**3-t*t) % p == 0) for x in range(p))


def image(p, t, root, index):
    m = p*p
    a, b, c = (mod(z, m) for z in (A, B, C))

    def H(u):
        return ((u+a)*u+b)*u+c

    def dh(u):
        return 3*u*u + 2*a*u + b

    def lift(x, fun, der):
        assert fun(x) % p == 0
        z = (x - fun(x)*pow(der(x), -1, m)) % m
        assert fun(z) % m == 0
        return z

    def third(i, j):
        x, u = points[i]
        y, v = points[j]
        if i == j:
            slope = t*t*derivative(x)*pow(dh(u), -1, m) % m
        else:
            slope = (v-u)*pow(y-x, -1, m) % m
        # Expand in X-x. One root is 0 and another is y-x.
        quad = slope*slope*(3*u+a) - 3*t*t*x
        step = (-quad*pow(slope**3-t*t, -1, m) - (y-x)) % m
        z, w = (x+step) % m, (u+slope*step) % m
        assert (H(w)-t*t*F(z)) % m == 0
        return z, w

    points = {0: (lift(root, F, derivative), lift(LOCAL[p][1], H, dh))}
    for k in range(1, abs(index)+1):
        # The third index is -1-i-j.
        points[-k] = third(k//2, k-1-k//2)
        points[k] = third(-k, -1)
    return points[index]


def check(p, q):
    roots, simple, _, _ = LOCAL[p]
    _, _, keep, size = LOCAL[q]
    assert keep in (1, 8) and count(q, keep) == size
    assert size % p and pow(D, p//2, p) == p-1
    assert all(F(x) % p == 0 and derivative(x) % p for x in roots)
    assert len(set(roots)) == 3 and (simple+mod(R, p)) % p
    labels = set()

    def bit(v):
        assert v % p
        return int(pow(v, p//2, p) == p-1)

    for t, root, j, n, x, u in ROWS[p]:
        assert root in roots and count(p, t) == n
        assert n % q and j % gcd(n, size) == 0
        x0, u0 = image(p, t, root, j)
        x1, u1 = image(p, t+p, root, j)
        assert (x0 % p, u0 % p) == (x1 % p, u1 % p) == (x, u)
        assert u0 != u1
        first = tuple(bit(derivative(x) if x == r else D*(x-r)) for r in roots[:2])
        if (u+mod(R, p)) % p:
            assert bit(F(x)) == 1 and x0 != x1
            labels.add(first + (0, bit(D*(u+mod(R, p)))))
        else:
            assert x in roots and first[0] == 0
            labels.update(first + (1, w) for w in range(2))
    expected = {(e, f, v, w) for e in range(2) for f in range(2)
                for v in range(2) for w in range(2) if e*v == 0}
    assert labels == expected
    print(p, len(ROWS[p]), "specializations,", len(labels), "zero patterns")


if __name__ == "__main__":
    check(61, 8689)
    check(8689, 61)
