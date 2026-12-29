"""Exact checks for SIX_PRYM.md. Run from the repository root with sage -python."""
from itertools import combinations, combinations_with_replacement
from math import isqrt

from sage.all import EllipticCurve, GF, QQ, PolynomialRing, kronecker, prime_range

R = PolynomialRing(QQ, "t")
t = R.fraction_field().gen()
lam = (1+2*t)/((1-t)*(1+t)**3)
mu = (1+2*t)**3/((1-t)**3*(1+t))


def orbit(x):
    return (x, 1-x, 1/x, 1-1/x, 1/(1-x), x/(x-1))


def trace(p, f):
    return -sum(kronecker(f(i), p) for i in range(p))


def local():
    allowed = {}
    for p in (3, 5, 7, 11):
        bound = isqrt(4*p)
        allowed[p] = [(a, b) for a in range(0, bound+1, 2)
                      for b in range(-bound, bound+1) if b % 2 == 0
                      and 6*a <= p+1-b
                      and 6*abs(a*a-2*p) <= (p+1)**2-b*b-12]
    assert allowed == {3: [], 5: [], 7: [], 11: [(0, 0), (2, -4), (2, -2), (2, 0)]}
    print("necessary (abs(a), b)", allowed)
    failures = [p for p in prime_range(7, 151)
                if 6*abs(trace(p, lambda x: x*(x-1)*(x+3))) >
                p+1-trace(p, lambda x: x**3-25*x)]
    assert failures == [11, 19, 23, 31, 41, 101, 113]
    print("first-count failures through 149", failures)


def menus():
    u = 1/(1-t*t)
    assert 3*u**4-4*(1+lam)*u**3+6*lam*u*u-lam**2 == 0

    def image(r, s, w):
        return r+2*(r+(r-s)*(r-w)/(u-r)-u)

    a, b, c = image(0, 1, lam), image(1, 0, lam), image(lam, 0, 1)
    assert (c-a)/(b-a) == mu
    return [(t,), (t*t, ((1-t)/(1+t))**2),
            (t**4, ((1-t)/(1+t))**4, (2*t/(1+t*t))**2), (lam, mu)]


def triangles():
    for index, row in enumerate(menus()):
        values = sum((orbit(f) for f in row), ())
        hits = set()
        for a, b, c in combinations_with_replacement(values, 3):
            f = (a*b*c-1).numerator()
            assert f
            for s in f.roots(QQ, multiplicities=False):
                if all(v.denominator()(s) and v(s) not in (0, 1) for v in values):
                    hits.add(s)
        expected = {e*q for e in (-1, 1) for n in (2, 3) for q in (QQ(n), 1/QQ(n))}
        assert hits == (expected if index == 1 else set())
        print("menu", index+1, "triangle parameters", sorted(hits))
        for s in hits:
            pool = {v(s) for v in values}
            # Normalize a vertex of valency three to 1.
            configs = {q for q in combinations(sorted(pool), 3)
                       if sum(a/b in pool for a, b in combinations(q, 2)) >= 2}
            assert configs == {(-3, -QQ(1)/3, h) for h in (QQ(1)/9, QQ(9))}
    v = [QQ(1), QQ(-3), -QQ(1)/3, QQ(9)]
    # The symmetric difference of the two triangles.
    signs = []
    for i, j in [(0, 2), (1, 2), (0, 3), (1, 3)]:
        a, b = [int(x % 11) for x in (v[i], v[j])]
        assert a*b*(a-b) % 11
        signs.append(trace(11, lambda x: x*(x-a)*(x-b)))
    assert signs == [-4, -4, 4, -4]
    print("four-cycle traces at 11", signs)


def deletions():
    a, b = (t+1)*(t+2)/(t*(t-1)), (t+1)*(2*t+1)/(t-1)
    assert a*a == (1-mu)/(1-lam) and b*b == mu/lam
    roots = (a, -a, b, -b, t**0, -t**0)
    count = 0
    for x, y, z, w in combinations(roots, 4):
        ratio = (x-z)*(y-w)/((y-z)*(x-w))
        for v in orbit(lam)+orbit(mu):
            f = (ratio-v).numerator()
            assert f
            for s in f.roots(QQ, multiplicities=False):
                if s in (-2, -1, -QQ(1)/2, 0, 1):
                    continue
                assert len({r(s) for r in roots}) < 6
            count += 1
    assert count == 180
    print(count, "deletion comparisons, no admissible matches")


def rectangle():
    u, v, w = t**4, ((1+t*t)/(2*t))**2, t*(1+t*t)/2
    assert u*v == w*w
    pool = sum((orbit(f) for f in menus()[2]), ())
    ratios = [u*v, u/v]+[(1+s*w)**2/(u+v+2*s*w) for s in (-1, 1)]
    for q in ratios:
        for y in pool:
            f = (q-y).numerator()
            assert f and all(z in (-1, 0, 1) for z in f.roots(QQ, multiplicities=False))
    s = QQ(2)/3
    r = [u(s), v(s), w(s)**2]
    d = (1-r[0])*(1-r[1])*(1-r[2])
    a, b, c = [972**2*d/(h-1) for h in r]
    assert (a, b, c) == (126000, -582400, 131625)
    model = EllipticCurve([0, -a-b-c, 0, a*b+b*c+a*c, -a*b*c])
    point = model(132600, 2145000)
    for p, n, k in [(17, 16, 8), (19, 24, 3)]:
        curve = model.change_ring(GF(p))
        assert curve.cardinality() == n and curve(point).order() == k
    print("72 rectangle comparisons, no additional matches. Point orders 8 and 3")


if __name__ == "__main__":
    local()
    triangles()
    deletions()
    rectangle()
