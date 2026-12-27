"""Finite checks for HECKE_FREY_MAZUR_TWISTS.md. Python 3.12, standard library."""

from fractions import Fraction as Q
from math import isqrt


# y^2 + a3*y = x^3 + a2*x^2 + a4*x + a6.
# Last two models from Frengley, arXiv:2111.05813v2, Theorem 1.3.
# (a2,a3,a4,a6), discriminant class, irreducibility prime, trace prime,
# expected trace, last Selmer exponent, coordinates on X7 and X55.
ROWS = [
    ((0, 0, -1, 1), -23, 3, 5, -2, 1, None, None),
    ((0, 0, -12, 20), -3, 7, 5, -4, 2, Q(-1, 4), None),
    ((1, 0, 1995, 58727), -11, 3, 19, 8, 3, Q(49, 136), Q(-3, 2)),
    ((0, 1, -3014658660, 150916472601529),
     -2643, 23, 79, -16, 4, Q(-83521, 175480), Q(7, 26)),
    ((0, 1, -26668521183591560, -1676372876256754456631251),
     -106123, 11, 89, -16, 4, Q(-38950081, 1656911352), Q(-47, 130)),
]

# The two non-CM images on Rouse and Zureick-Brown's X441 page.
EXCEPTIONS = {
    -2643: Q(-18234932071051198464000, 48661191875666868481),
    -106123: Q(-35817550197738955933474532061609984000, 2301619141096101839813550846721),
}


def check_curve(model, d, q, p, expected, k, t, u):
    a2, a3, a4, a6 = model
    b2, b4, b6 = 4*a2, 2*a4, a3*a3 + 4*a6
    c4 = b2*b2 - 24*b4
    c6 = -b2**3 + 36*b2*b4 - 216*b6
    disc, rem = divmod(c4**3 - c6**2, 1728)
    assert rem == 0 and disc < 0 and disc == d * isqrt(disc // d)**2
    assert all(d % (r*r) for r in range(2, isqrt(-d) + 1))
    j = Q(c4**3, disc)
    if t is not None:
        assert j == (32*t - 4) / t**4
    if u is not None:
        assert t == (2*u*u - 1)**2 / (32*u**4 - 32*u**2 + 32*u - 8)
    if k == 4:
        assert j == EXCEPTIONS[d]

    def cubic(x):
        return 4*x**3 + b2*x*x + 2*b4*x + b6

    for prime in (q, p):
        assert prime >= 3 and all(prime % r for r in range(2, isqrt(prime) + 1))
        assert disc % prime
    assert all(cubic(x) % q for x in range(q))
    assert pow(d, (p-1)//2, p) == p-1

    # Count both smooth projective curves, including the point at infinity.
    def trace(multiplier):
        count = 1 + sum((y*y - multiplier*cubic(x)) % p == 0
                        for x in range(p) for y in range(p))
        return p + 1 - count

    a, b = trace(1), trace(d)
    assert (a, b) == (expected, -expected)
    assert (a-b) % 2**(k+1) == 0 and (a-b) % 2**(k+2) != 0
    print(f"j={j}  d={d}  q={q}  p={p}  traces={a},{b}  v2(gap)={k+1}")


def check_normalizer(n, generators):
    """Check RZB's generators using the order-three subgroup they normalize."""
    def mul(g, h):
        a, b, c, d = g
        e, f, u, v = h
        return ((a*e+b*u) % n, (a*f+b*v) % n, (c*e+d*u) % n, (c*f+d*v) % n)

    identity = (1, 0, 0, 1)
    group = {identity}
    todo = [identity]
    while todo:
        g = todo.pop()
        for h in generators:
            gh = mul(g, h)
            if gh not in group:
                group.add(gh)
                todo.append(gh)
    assert len(group) == 6*(n//2)**2
    roots = [r for r in group if r != identity and mul(r, mul(r, r)) == identity]
    assert len(roots) == 2
    r, s = roots
    assert mul(r, r) == s
    assert all(mul(g, r) in (mul(r, g), mul(s, g)) for g in generators)
    print(f"level={n}  normalizer order={len(group)}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    check_normalizer(4, [(2, 1, 3, 1), (3, 1, 2, 1)])
    check_normalizer(8, [(7, 5, 7, 2), (6, 7, 5, 7), (3, 2, 7, 5)])
    for row in ROWS:
        check_curve(*row)
