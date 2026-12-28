"""Exact finite steps for LONG_TWIST_OBSTRUCTIONS.md. Run with sage -python."""

from functools import lru_cache
from itertools import combinations, permutations, product

from sage.all import (EllipticCurve, GF, QQ, ZZ, PolynomialRing, kronecker,
                      matrix, prime_range, prod, sqrt, vector)

R = PolynomialRing(QQ, "x")
x = R.gen()
PARAMS = [(248, 15360), (272, 14400), (656, 5184), (2576, 64),
          (-1264, 419904), (-112, 40000), (224, 16384), (-496, 64)]
CUBICS = [x*(x*x + a*x + b) for a, b in PARAMS]
CURVES = [EllipticCurve([0, a, 0, b, 0]) for a, b in PARAMS]
JS = {e.j_invariant(): i for i, e in enumerate(CURVES)}
H = (x*x - 1)*(x*x - 25)*(5*x*x + 3)
D = -2*(3*x*x + 1)*(5*x*x + 3)*(4*x*x - x + 1)*(4*x*x + x + 1)


def sf(t):
    return QQ(t).squarefree_part()


def rational(f):
    return sorted(f.roots(multiplicities=False))


@lru_cache(None)
def ap(p):
    return -sum(kronecker(ZZ(CUBICS[0](i)), p) for i in range(p))


def isogenies():
    assert len(JS) == 8 and CUBICS[0](x-120) == x*(x-120)*(x+8)
    for ell, p in zip([3, 5, 7, 11, 13, 17, 19, 37, 43, 67, 163],
                      [7, 7, 17, 13, 7, 7, 7, 19, 17, 17, 17], strict=True):
        assert p != ell and kronecker(ap(p)**2-4*p, ell) == -1
    assert [sf(f.discriminant()) for f in CUBICS] == [1, 1, 1, 5, -5, -1, -15, 15]
    for i, (f, neighbors) in enumerate(zip(
            CUBICS, [[1, 6, 7], [2, 5, 0], [3, 4, 1], [2], [2], [1], [0], [0]],
            strict=True)):
        for t, j in zip(rational(f), neighbors, strict=True):
            a, b = f(x+t)[2], f(x+t)[1]
            e = EllipticCurve([0, -2*a, 0, a*a-4*b, 0])
            assert e.is_isomorphic(CURVES[j])
    print("isogenies: 11 odd exclusions, 8 models, 14 directed edges")


def subspaces(n):
    """Build subspaces in a binary vector space, one coset at a time."""
    spaces = [(0,)]
    for u in spaces:
        for i in range(max(u)+1, 1 << n):
            coset = tuple(i ^ t for t in u)
            if min(coset) == i:
                spaces.append(u + coset)
    return spaces


def grams(g, det):
    # Diagonal entries a <= b <= c, det >= abc/4 (ab/4 in dimension 2).
    for a in range(3, 4*det+1):
        if a**g > 4*det:
            break
        for r in range(a//2+1):
            if g == 2:
                b, rem = divmod(det+r*r, a)
                if not rem and b >= a:
                    yield ((a, r), (r, b))
                continue
            for b in range(a, 4*det//(a*a)+1):
                for s in range(a//2+1):
                    for t in range(-(b//2), b//2+1):
                        c, rem = divmod(det+a*t*t+b*s*s-2*r*s*t, a*b-r*r)
                        if not rem and c >= b and 2*(r+s-t) <= a+b:
                            yield ((a, r, s), (r, b, t), (s, t, c))


def mv(m, v):
    return tuple(sum(a*b for a, b in zip(row, v)) for row in m)


def possible(m, det, spaces):
    g = len(m)
    n = 1 << g
    bits = list(product(range(2), repeat=g))
    bits = [v[::-1] for v in bits]  # coordinate zero is the low bit
    images = [mv(m, v) for v in bits]
    null = {i for i, w in enumerate(images) if all(t % 2 == 0 for t in w)}
    lift = {i for i in null if any(all((a+2*b) % 4 == 0
            for a, b in zip(images[i], w)) for w in images)}
    short = set()
    for v in product(range(-2, 3), repeat=g):
        if 0 < sum(a*b for a, b in zip(mv(m, v), v)) < 6:
            short.add(sum((t % 2) << j for j, t in enumerate(v)))
    for u in spaces:
        if not len(u) <= det <= len(u)**2:
            continue
        if any(i in u and n*i in u for i in range(1, n)):
            continue
        if any(i in u or n*i in u or (n+1)*i in u for i in short):
            continue
        if any(i % n not in null or i//n not in null for i in u):
            continue
        # Both coordinate projections of W lie in U, and lift mod 4.
        allowed = [i for i in u if i % n in u and i % n in lift and i//n in lift]
        if len(allowed)*len(u) >= det:
            yield u


def lattices():
    for g in (2, 3):
        spaces = subspaces(2*g)
        assert len(spaces) == {2: 67, 3: 2825}[g] == len(set(map(frozenset, spaces)))
        survivors = {}
        for j in range((3*g)//2 + g + 1):
            det = 2**j
            for m in grams(g, det):
                for u in possible(m, det, spaces):
                    survivors.setdefault(m, []).append(u)
        diag = lambda c: ((4, 0, 0), (0, 4, 0), (0, 0, c))
        assert {k: len(v) for k, v in survivors.items()} == (
            {} if g == 2 else {diag(4): 20, diag(8): 8})
        print("dimension", g, "remaining (Gram, U) pairs:", sum(map(len, survivors.values())))


def sextics():
    for i, f in enumerate(CUBICS):
        if i >= 3:
            l, m = PARAMS[i]
            a = -QQ(m)/l
            yield f(a + sf(a*a/f(a))*x*x)
            continue
        for j in range(i, 3):
            for beta in permutations(rational(CUBICS[j])):
                pairs = list(zip(rational(f), beta))
                mat = matrix(QQ, [[u, v, 1] for u, v in pairs])
                if not mat.det():
                    continue
                c, a, z = mat.solve_right(vector(QQ, [u*v for u, v in pairs]))
                k = z + a*c
                assert k and all((u-a)*(v-c) == k for u, v in pairs)
                b = sf(k/f(a))
                h = f(a+b*x*x)
                # The reciprocal projection must agree up to a rational square.
                w = CUBICS[j](c+k/(b*x*x))*x**6/h
                assert w in QQ and QQ(w).is_square()
                yield h


def invariants(coeffs):
    e, d, c, b, a = coeffs
    return (12*a*e - 3*b*d + c*c,
            72*a*c*e + 9*b*c*d - 27*a*d*d - 27*b*b*e - 2*c**3)


def quartic(f):
    """Return isogeny-class index and multiplier required on f, or None."""
    i, j = invariants([f[k] for k in range(5)])
    assert 4*i**3 != j**2
    idx = JS.get(6912*i**3/(4*i**3-j**2))
    if idx is None:
        return None
    c4, c6 = CURVES[idx].c_invariants()
    d = sf(2*i*c6/(j*c4))
    # Independent check at a rational branch, by sending it to infinity.
    if rational(f):
        r = rational(f)[0]
        g = sum(d*f[k]*(r*x+1)**k*x**(4-k) for k in range(5))
        assert g.degree() == 3
        assert EllipticCurve([0, g[2], 0, g[1]*g[3], g[0]*g[3]**2]).is_isomorphic(CURVES[idx])
    return idx, d


def pairs(h):
    yield from (f for f, _ in h.factor() if f.degree() == 2)
    for r, s in combinations(rational(h), 2):
        yield (x-r)*(x-s)


def swaps(q, r):
    g = q//(x-r)
    t = PolynomialRing(QQ, "t").gen()
    i, j = invariants([(g[k-1] if k else 0)-g[k]*t for k in range(5)])
    assert quartic(-g) is None  # new branch at infinity
    for target in JS:
        eq = 6912*i**3-target*(4*i**3-j**2)
        assert eq
        for s in rational(eq):
            if r != s and g(s):
                yield s, quartic(-g*(x-s))


@lru_cache(None)
def roots(f):
    """Root coordinates (d,a,b) for a+b sqrt(d), including both conjugates."""
    out = []
    for h, e in f.factor():
        assert e == 1
        if h.degree() == 1:
            out.append((1, -h[0], 0))
        else:
            assert h.degree() == 2
            d = sf(h.discriminant())
            b = QQ(sqrt(h.discriminant()/d))/2
            out.extend([(d, -h[1]/2, b), (d, -h[1]/2, -b)])
    return out


def matches(f, g):
    """Rational projectivities taking the finite root set of f to that of g."""
    al, be = roots(f), roots(g)
    if sorted(u[0] for u in al) != sorted(u[0] for u in be):
        return
    for bl in permutations(be):
        if any(u[0] != v[0] for u, v in zip(al, bl)):
            continue
        rows = []
        for (d, a, b), (_, c, e) in zip(al, bl):
            rows.extend([[a, 1, -a*c-d*b*e, -c], [b, 0, -a*e-b*c, -e]])
        ker = matrix(QQ, rows).right_kernel()
        if ker.dimension():
            assert ker.dimension() == 1
            a, b, c, d = ker.basis()[0]
            if a*d != b*c:
                yield a*x+b, c*x+d


def pull(f, a, b):
    return sum(f[i]*a**i*b**(f.degree()-i) for i in range(f.degree()+1))


@lru_cache(None)
def spectrum(f, p):
    """Trace and second elementary symmetric function from two point counts."""
    if f.denominator() % p == 0:
        return None
    h = PolynomialRing(GF(p), "x")(f)
    if h.degree() < f.degree()-1 or not h.is_squarefree():
        return None
    # Called on polynomials of even degree, possibly dropping one at p.
    assert f.degree() in (6, 8)
    a = -sum(kronecker(ZZ(h(t)), p) for t in range(p))-kronecker(ZZ(h[f.degree()]), p)
    # In F_(p^2) = F_p[w]/(w^2-n), quadratic character = character of norm.
    n = next(i for i in range(2, p) if kronecker(i, p) == -1)
    coeffs = [int(c) for c in reversed(h.list())]
    chi = [int(kronecker(i, p)) for i in range(p)]
    b = -int(h.degree() == f.degree())
    for i, j in product(range(p), repeat=2):
        u, v = 0, 0
        for c in coeffs:
            u, v = (u*i+n*v*j+c) % p, (u*j+v*i) % p
        b -= chi[(u*u-n*v*v) % p]
    assert (a*a-b) % 2 == 0
    return a, (a*a-b)//2


def genus_two_test(f, p, sign):
    data = spectrum(f, p)
    if data is None:
        return True
    a, b = data
    t = sign*ap(p)
    return b == 2*p + t*(a-t)


def candidate(f):
    # The infinity case is handled using a projective change before testing.
    if f.degree() == 5:
        r = next(i for i in range(6) if f(i))
        f = pull(f, r*x+1, x)*x
    assert f.degree() == 6 and f.is_squarefree()
    return all(any(genus_two_test(f, int(p), s) for s in (-1, 1))
               for p in prime_range(7, 60))


def small_genera(models):
    assert len(models) == 38 and all(f.degree() == 6 and f.is_squarefree() for f in models)
    good = [(h, m, quartic(h//m)) for h in models for m in pairs(h) if quartic(h//m)]
    assert len(good) == 2
    assert all(h == 25*H and t == (6, -1) for h, m, t in good)
    assert {m for h, m, t in good} == {(x-1)*(x-5), (x+1)*(x+5)}
    marks = [(h//(x-r), r) for h in models for r in rational(h)]
    assert len(marks) == 52
    for (f, r), (g, s) in product(marks, repeat=2):
        for a, b in matches(f, g):
            assert (a-s*b)(r) == 0
    q = H//((x-1)*(x-5))
    assert list(swaps(q, -1)) == [(QQ(19)/9, (6, -1))]
    assert list(swaps(q, -5)) == [(-QQ(1)/3, (6, 6))]
    first = -(H//(x+1))*(x-QQ(19)/9)
    other = 6*(H//(x+5))*(x+QQ(1)/3)
    assert spectrum(first, 31)[0] == 8 and ap(31) == 0
    assert spectrum(other, 19)[0] == -8 and ap(19) == 4
    assert candidate(first) and not candidate(other)
    print("38 sextics, 52 single marks, no five-point change, 2 quartic deletions")
    print("swaps (old, new, multiplier): (-1, 19/9, -1), (-5, -1/3, 6)")


def opposite(models):
    marks = [(h, r, s, h//((x-r)*(x-s))) for h in models
             for r, s in combinations(rational(h), 2)]
    assert len(marks) == 58
    count, retained = 0, []
    for i, (h, r, s, f) in enumerate(marks):
        for k, t, u, g in marks[i:]:
            for a, b in matches(f, g):
                v, w = a-b*t, a-b*u
                if not v(r)*v(s)*w(r)*w(s):
                    continue
                count += 1
                for j, l in [(v, w), (w, v)]:
                    # Include both mixed corners and both matchings.
                    for old, keep in [(r, s), (s, r)]:
                        if not candidate(f*(x-keep)*j):
                            continue
                        assert not candidate(f*(x-old)*l)
                        assert j.degree() == l.degree() == 1
                        d = sf(pull(k, a, b).leading_coefficient()/h.leading_coefficient())
                        retained.append((h, old, keep, -j[0]/j[1], -l[0]/l[1], d))
    print("opposite pairs:", count, "retained marked corners:", len(retained))
    h2 = -343*(x*x-QQ(4)/49)*(x*x-QQ(900)/49)*(x*x+QQ(500)/49)
    rows = [(25*H, QQ(1), QQ(-5), -QQ(19)/9, -QQ(1)/3, -6),
            (h2, QQ(2)/7, -QQ(30)/7, -QQ(110)/7, QQ(230)/77, -55)]
    assert count == 134 and len(retained) == 6
    assert {(h, r*sign, s*sign, u*sign, v*sign, d)
            for h, r, s, u, v, d in retained for sign in [1 if r > 0 else -1]} == set(rows)
    for (h, r, s, u, v, d), alpha in zip(rows, [-1, 5]):
        a, b = alpha*(x-r)*(x-u), QQ(d)/alpha*(x-s)*(x-v)
        mixed = (h//(x-r))*alpha*(x-u)
        bad = {2, 3, 5} | set(mixed.discriminant().support()) | set(mixed.denominator().prime_divisors())
        twists = [1, -1]
        for p in sorted(bad-{2}):
            twists += [p*t for t in twists]
        twists += [2*t for t in twists]
        for p in prime_range(7, 60):
            if p not in bad:
                twists = [t for t in twists if genus_two_test(mixed, int(p), kronecker(t, p))]
        assert twists == [1]
        if alpha == -1:
            for z in range(8):
                assert any(kronecker(ZZ(y.numerator()*y.denominator()), 7) == -1
                           for y in [q(z) if z < 7 else q[2] for q in (a, b)])
        else:
            assert a(2*x/7) == QQ(4)/49*5*(x-1)*(x+55)
            assert b(2*x/7) == -QQ(4)/49*(x+15)*(11*x-115)
            z = (5+55*x*x)/(5-x*x)
            assert -(z+15)*(11*z-115)*(5-x*x)**2 == 1600*(x*x+2)*(13-18*x*x)
    print("mixed multipliers forced: -1 and 5, modulo squares")


def octics():
    sixes = [(m, D//m) for m, _ in D.factor()]
    assert len(sixes) == 4
    changes = 0
    for (m, f), (n, g) in product(sixes, repeat=2):
        for a, b in matches(f, g):
            assert pull(n, a, b).monic() == m
            changes += 1
    assert changes == 24
    print("24 six-point matches, all extend to the octic")
    # Involutions on a second octic sharing six points with D.
    stable, new = set(), set()
    for m, f in sixes:
        for r, _ in f.factor():
            four = f//r
            for a, b in matches(four, four):
                if a[1]+b[0] or four.gcd(a-x*b).degree():
                    continue
                q = pull(r, a, b).monic()
                if q == m:
                    continue
                if q == r:
                    if r.gcd(a-x*b).degree():
                        continue
                    assert pull(m, a, b).monic() == m
                    assert len(rational(a-x*b)) == (a-x*b).degree()
                    stable.add((m, a, b))
                else:
                    assert q.degree() == 2 and f.gcd(q) == 1
                    new.add((m, q))
                    # An E^2 factor up to twist needs traces t,t,w on the three pairs.
                    for p in (23, 31, 37):
                        data = spectrum(f*q, p)
                        if data is None:
                            continue
                        tr, second = data
                        if all(second != 3*p+t*t+2*t*(tr-2*t) for t in [ap(p), -ap(p)]):
                            break
                    else:
                        raise AssertionError((m, q))
    assert len(stable) == len(new) == 6
    print("octic involutions: 6 stable cases, 6 changed pairs excluded")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    isogenies()
    lattices()
    models = list(sextics())
    small_genera(models)
    opposite(models)
    octics()
