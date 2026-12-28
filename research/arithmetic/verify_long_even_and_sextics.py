"""Finite steps for LT4–LT6 in LONG_TWIST_OBSTRUCTIONS.md (sage -python)."""

from collections import Counter
from itertools import permutations, product

from sage.all import (EllipticCurve, GF, QQ, ZZ, PolynomialRing, QuadraticField,
                      kronecker, prime_range)
from verify_long_twist_obstructions import (
    CUBICS, CURVES, D, H, JS, R, ap, candidate, genus_two_test, invariants, matches, pairs,
    pull, quartic, rational, sextics, sf, spectrum, x,
)

d = -2*(3*x+1)*(5*x+3)*(16*x*x+7*x+1)
assert d(x*x) == D


def free_involutions(f):
    for a, b in matches(f, f):
        if not (a[1]+b[0] or f.gcd(a-x*b).degree()):
            yield a, b


def varying_j(coeffs):
    i, j = invariants(coeffs)
    disc = 4*i**3-j**2
    for target in JS:
        eq = 6912*i**3-target*disc
        assert eq
        for z in rational(eq):
            if disc(z):
                yield z


def third_trace(h, p):
    """Count in F_p[w]/(w^3-w-n). A cubic without a root is irreducible."""
    n = next(i for i in range(1, p) if all((t**3-t-i) % p for t in range(p)))
    chi = [int(kronecker(i, p)) for i in range(p)]
    coeffs = list(map(int, reversed(h.list())))
    tr = -chi[int(h[8])]
    # Squareness is detected by the norm, the determinant of multiplication.
    for i, j, k in product(range(p), repeat=3):
        a = b = c = 0
        for t in coeffs:
            m = a*k+b*j+c*i
            l = b*k+c*j
            a, b, c = ((a*i+n*l+t) % p, (a*j+b*i+l+n*c*k) % p, (m+c*k) % p)
        norm = (a*((a+c)**2-b*(b+n*c)) - n*c*(b*(a+c)-c*(b+n*c))
                + n*b*(b*b-c*(a+c)))
        tr -= chi[norm % p]
    return tr


def no_copy(g):
    """Exclude even one E, allowing a constant twist of the octic."""
    assert g.degree() == 2 and g[0] and g.gcd(d) == 1 and g.is_squarefree()
    f = pull(x*d*g, 2*x+1, x)*x
    assert f.degree() == 8
    for p in (11, 13, 17, 19, 23, 29, 31, 37):
        data = spectrum(f, p)
        if data is None:
            continue
        t1, e2 = data
        t3 = third_trace(PolynomialRing(GF(p), 'x')(f), p)
        e3 = QQ(t3-t1**3+3*t1*e2)/3
        assert e3 in ZZ
        char = x**6-t1*x**5+e2*x**4-e3*x**3+p*e2*x*x-p*p*t1*x+p**3
        if all(char % (x*x-t*x+p) for t in (ap(p), -ap(p))):
            return
    raise AssertionError(g)


def threefold(models):
    # z=1/(u-2), including u=infinity.
    f = pull(x*d, 2*x+1, x)*x
    stable, moving = set(), set()
    for r in pairs(f):
        for a, b in free_involutions(f//r):
            q = pull(r, a, b).monic()
            assert q.degree() == 2
            phi = ((2*a+b)/a)(1/(x-2))
            if q == r:
                if not r.gcd(a-x*b).degree():
                    stable.add(phi)
            else:
                assert q.gcd(f) == 1
                moving.add((phi, pull(q, R.one(), x-2).monic()))
    assert stable == {(-3*x-1)/(5*x+3)}
    assert moving == {
        ((-5*x-3)/(15*x+5), (25*x*x+35*x+16)/25),
        (1/(5*x), (25*x*x+35*x+16)/25),
        ((-4*x-1)/(12*x+4), (x+QQ(1)/4)*(x+QQ(7)/16)),
        ((-33*x-7)/(119*x+33), (x+QQ(7)/33)*(x+QQ(33)/119)),
        (1/(16*x), (x+QQ(5)/48)*(x+QQ(3)/16)),
        ((5*x+3)/(13*x-5), (x-QQ(5)/13)*(x+QQ(1)/7)),
    }
    for g in sorted({q for _, q in moving}):
        no_copy(g)

    F = (x-1)*(x-25)*(5*x+3)
    assert pull(x*d, x-1, 5-x)*(5-x) == 16*H
    five = pull(x*F, 2*x+1, x)*x
    assert five.degree() == 5
    for h in models:
        for r in rational(h):
            assert not list(matches(five, h//(x-r)))
    w = PolynomialRing(QQ, 'w').gen()
    zlist = list(varying_j([(F[k-1] if k else 0)-F[k]*w for k in range(5)]))
    zlist.remove(0)  # fixed branch of the involution
    assert len(set(zlist)) == len(zlist) == 16
    for z in zlist:
        assert z and F(z) and quartic(F*(x-z))
        assert not candidate(x*F*(x-z))
    print("C3: 6 moving involutions, 5 pairs excluded. Stable: 0 full sextics, 16 j tests.")


def cubic_coeffs(c, poly):
    # Multiply a quadratic (ascending coefficients) by X-c.
    a, b, e = poly
    return [-a*c, a-b*c, b-e*c, e]


def surface_candidates():
    w = PolynomialRing(QQ, 'w').gen()
    X = PolynomialRing(w.parent(), 'X').gen()
    fixed = [-QQ(1)/7, -QQ(7)/17]
    assert list(free_involutions(d)) == [(x+QQ(7)/33, -QQ(119)/33*x-1)]
    for p, s in permutations(fixed):
        a, b = x-p, x-s
        r = []
        for q in pairs(d):
            h = pull(q, s*x-p, x-1)
            assert not h[1]
            r.append(-h[0]/h[2])
        for z in varying_j(cubic_coeffs(w, [r[0]*r[1], -sum(r), QQ(1)])+[0]):
            yield 'stable', a*a-z*b*b
    for shift in (0, 1):
        # z=1/(u-shift). At least one chart makes the chosen fixed point finite.
        form = pull(d, shift*x+1, x)
        for q in pairs(form):
            other = form//q
            U, V = -q[1], q[0]
            m, n = 2*w-U, U*w-2*V
            rem = pull(other, n*X-w, m*X-1)
            c, b, a = rem[0], rem[1], rem[2]
            sq = [c*c, 2*c*a-b*b, a*a]
            for z in varying_j(cubic_coeffs(1/q.discriminant(), sq)+[0]):
                assert q(z)
                v, t = x-z, m(z)*x-n(z)
                g = pull(other, n(z)*v+z*t, m(z)*v+t)
                yield 'moving', pull(g, R.one(), x-shift)*(x-shift)**(2-g.degree())


def surface(models):
    choices = {'stable': set(), 'moving': set()}
    for kind, q in surface_candidates():
        if q.degree() == 2 and q[0] and q.is_squarefree() and q.gcd(d) == 1:
            choices[kind].add(q.monic())
    assert [len(v) for v in choices.values()] == [34, 14]
    all_g = choices['stable'] | choices['moving']
    assert len(all_g) == 48
    for g in sorted(all_g):
        no_copy(g)
    full = []
    for h in models:
        for r in pairs(h):
            for a, b in matches(d, h//r):
                q, rem = pull(h, a, b).quo_rem(d)
                assert not rem
                full.append((q.monic(), sf(q.leading_coefficient())))
    assert len(full) == 4 and set(full) == {
        (x, 1), ((x+QQ(7)/33)*(x+QQ(33)/119), -3927)}
    print("C2: 34 stable and 14 moving pairs excluded for a common E. Full classes:", sorted(set(full)))


def branch_choices(f):
    """f has the five unchanged roots. Return a linear form for the sixth."""
    for s in rational(f):
        for a, b in free_involutions(f//(x-s)):
            v = b(s)*x-a(s)  # constant for the new branch at infinity
            if v(s):
                yield v.monic()


def targets(K):
    """The third target root is rational, the others as a pair have field K."""
    for j, C in enumerate(CUBICS):
        if (j < 3) != (K == QQ):
            continue
        if K != QQ and sf(C.discriminant()) != sf(K.discriminant()):
            continue
        for a, b, c in permutations(C.change_ring(K).roots(multiplicities=False)):
            if c in QQ:
                yield a, b, c


def cubic_maps(f, counts):
    for q in pairs(f):
        delta = sf(q.discriminant())
        K = QQ if delta == 1 else QuadraticField(delta, 'z')
        ratios = [(c-a)/(c-b) for a, b, c in targets(K)]
        if not ratios:
            continue
        p, t = q.change_ring(K).roots(multiplicities=False)
        w = PolynomialRing(K, 'w').gen()
        X = PolynomialRing(K, 'X').gen()
        h = f//q
        # The new point is a singleton. The triple maps to 1.
        counts['singleton'] += 1
        P = pull(h, t*X-p, X-1).monic()
        for a in rational((P[1]-w*w)**2+4*(-P[2]-2*w)*P[0]):
            k = -P[2]-2*a
            if not k:
                continue
            b = (P[1]-a*a)/(2*k)
            assert X*(X-a)**2-k*(X-b)**2 == P
            if a == b:
                continue
            for y in ratios:
                W = X*(X-a)**2-y*k*(X-b)**2
                if not W.discriminant():
                    counts['repeated'] += 1
                    (u,) = [v for v, e in W.roots() if e % 2]
                    yield R.one() if u == 1 else x-QQ((t*u-p)/(u-1))

        # New point in the triple. The remaining singleton maps to 1.
        for s in rational(h):
            counts['triple'] += 1
            m = (s-p)/(s-t)
            F = pull(h//(x-s), t*m*X-p, m*X-1).monic()
            c = (w+1)**2/4
            a = c+(1-w*w)/2
            for inv in ratios:
                y = 1/inv
                # Remainder of X(X-a)^2 - y(wX-c)^2 modulo F.
                eq1 = F[1]**2-F[0]+(2*a+y*w**2)*F[1]+a*a+2*y*w*c
                eq0 = F[0]*(F[1]+2*a+y*w*w)-y*c*c
                g = eq1.gcd(eq0)
                assert g
                for v in rational(g):
                    if v == 0 or c(v) == 0 or a(v)*v == c(v):
                        continue
                    W = X*(X-a(v))**2-y*(v*X-c(v))**2
                    assert not W % F
                    if W.is_squarefree():
                        counts['triple_root'] += 1
                        (z,) = rational(W//F)
                        u = m*z
                        yield R.one() if u == 1 else x-QQ((t*u-p)/(u-1))


def pairings(f):
    for q in pairs(f):
        h = (f//q).monic()
        if h > q:
            yield QQ, q, h
    if not rational(f):
        u, v = [m for m, _ in f.factor()]
        if sf(u.discriminant()) == sf(v.discriminant()):
            K = QuadraticField(sf(u.discriminant()), 'z')
            X = PolynomialRing(K, 'X').gen()
            a, b = u.change_ring(K).roots(multiplicities=False)
            c, e = v.change_ring(K).roots(multiplicities=False)
            yield K, (X-a)*(X-c), (X-b)*(X-e)
            yield K, (X-a)*(X-e), (X-b)*(X-c)


def quartic_maps(f, counts):
    for s in rational(f):
        for K, first, second in pairings(f//(x-s)):
            X = PolynomialRing(K, 'X').gen()
            F = pull(first, s*X+1, X).monic()
            G = pull(second, s*X+1, X).monic()
            ring = PolynomialRing(K, 'a,b', order='lex')
            a, b = ring.gens()
            for e1, e2, e3 in targets(K):
                counts['systems'] += 1
                m = (e3-e1)/(e2-e1)
                # Compare m F(X-a)^2+(1-m) G(X-b)^2 with (X^2+vX+t)^2.
                v = (m*(F[1]-2*a)+(1-m)*(G[1]-2*b))/2
                t = (m*(F[0]+a*a-2*a*F[1])+(1-m)*(G[0]+b*b-2*b*G[1])-v*v)/2
                linear = m*(a*a*F[1]-2*a*F[0])+(1-m)*(b*b*G[1]-2*b*G[0])-2*v*t
                e = m*a*a*F[0]+(1-m)*b*b*G[0]-t*t
                # Binary cubic after removing the branch at X=infinity.
                A = F[1]-2*a-G[1]+2*b
                B = F[0]+a*a-2*a*F[1]-G[0]-b*b+2*b*G[1]
                C = a*a*F[1]-2*a*F[0]-b*b*G[1]+2*b*G[0]
                J = a*a*F[0]-b*b*G[0]
                disc = B*B*C*C-4*A*C**3-4*B**3*J-27*A*A*J*J+18*A*B*C*J
                I = ring.ideal([linear, e, disc])
                basis = list(I.groebner_basis())
                if basis == [1]:
                    continue
                if basis == [a-b]:
                    counts['diagonal'] += 1
                    continue
                counts['finite'] += 1
                assert I.dimension() == 0
                sols = I.variety()
                assert len(sols) == I.vector_space_dimension() == 2
                for sol in sols:
                    poly = F*(X-sol[a])**2-G*(X-sol[b])**2
                    assert poly.degree() >= 2
                    (u,) = [v for v, e in poly.roots() if e % 2]
                    yield R.one() if not u else x-QQ(s+1/u)


def small_maps(f, old, counts):
    assert f.degree() == 5 and f.is_squarefree() and f(old)
    for n, forms in [(2, branch_choices(f)), (3, cubic_maps(f, counts)),
                     (4, quartic_maps(f, counts))]:
        for v in forms:
            if v(old) and candidate(f*v):
                yield n, v


def four_sextics(models):
    row1 = (25*H, QQ(-19)/9)
    row2 = (-343*(x*x-QQ(4)/49)*(x*x-QQ(900)/49)*(x*x+QQ(500)/49), QQ(-110)/7)
    counts, hits = Counter(), set()
    for h in models:
        for r in rational(h):
            for n, v in small_maps(h//(x-r), r, counts):
                hits.add((h, r, n, v))
    assert hits == {(h, sign*r, 2, x-sign*u) for (h, u), r in
                    [(row1, QQ(1)), (row2, QQ(2)/7)] for sign in (-1, 1)} | {
                        (row2[0], sign*QQ(30)/7, 3, x-sign*QQ(130)/553) for sign in (-1, 1)}
    assert counts == Counter(singleton=168, triple=232, repeated=46, triple_root=68,
                             systems=2104, diagonal=140, finite=4)
    print("52 marks:", counts, "6 adjacent hits")

    counts, hits = Counter(), set()
    second = -7*(x*x-1)*(x*x-225)*(x*x+125)
    rows = [(H, 1, QQ(-19)/9), (second, 1, QQ(-55)), (second, 15, QQ(65)/79)]
    for h, r, u in rows:
        mixed = h//(x-r)*(x-u)
        for s in rational(h):
            if s == r:
                continue
            for other, k, v in rows:
                if h == other and abs(s) == k:
                    assert not candidate((mixed//(x-s))*(x-v*s/k))
            for n, form in small_maps(mixed//(x-s), s, counts):
                if form(r):
                    assert not candidate((h//(x-s))*form), (h, r, u, s, n, form)
                    hits.add((u, s, n, form))
    assert counts == Counter(singleton=36, triple=54, repeated=7, triple_root=6,
                             systems=486, diagonal=10)
    assert len(hits) == 8
    for u, s, n, v in hits:
        other = u == QQ(-19)/9
        if (s, v) == ((-5, x+QQ(1)/3) if other else (-15, x-QQ(115)/11)):
            continue  # the two full opposite corners already handled in LT1
        assert n == 2
        h = H if other else second
        opp = h//((x-1)*(x-s))*(x-u)*v
        assert not list(elliptic_quotients(opp))
    print("9 further marks:", counts, "8 opposite hits before checking j and the other neighbour")


def elliptic_quotients(h):
    for a, b in free_involutions(h):
        roots = rational(a-x*b)
        assert len(roots) == 2
        for p, q in permutations(roots):
            poly = pull(h, q*x-p, x-1)
            assert all(poly[i] == 0 for i in [1, 3, 5])
            hit = quartic(R([poly[i] for i in (0, 2, 4, 6)]))
            if hit:
                yield hit


def only_trivial_twist(f):
    bad = {2, 3, 5} | set(f.discriminant().support()) | set(f.denominator().prime_divisors())
    options = [1, -1]
    for p in sorted(bad):
        options += [p*t for t in options]
    for p in prime_range(7, 60):
        if p not in bad:
            options = [t for t in options if genus_two_test(f, int(p), kronecker(t, p))]
    assert options == [1]


def local_sign(value):
    s = -2*QQ(value)
    assert s
    ans = -s.sign()
    for p, factor in [(3, 1), (5, -1)]:
        k = s.valuation(p)
        if k % 2 == 0:
            unit = s/QQ(p)**k
            ans *= factor*kronecker(unit.numerator()*unit.denominator(), p)
    return ans


def parameter_tests():
    for value in range(-40, 41):
        if value:
            assert local_sign(value) == CURVES[0].quadratic_twist(value).root_number()
    for p in (3, 5):
        for m, n in product(range(p*p), repeat=2):
            if m % p or n % p:
                s = -ZZ(pull(D, R(m), R(n))[0])/2
                assert s % (p*p) and (s % p == 0 or (p == 5 and kronecker(s, 5) == -1))

    h = -7*(x*x-1)*(x*x-225)*(x*x+125)
    a, b, c = -(x-1)*(9*x+19), 5*(x-1)*(x+55), -(x-15)*(79*x-65)
    assert list(elliptic_quotients(H*a//(x-1)**2)) == [(0, 1)]
    assert list(elliptic_quotients(h*b//(x-1)**2)) == [(0, 1)]
    f = h*c//(x-15)**2
    only_trivial_twist(f)
    u = -3600*(x+1)*(2*x+5)**2/((79*x-65)*(x*x+125))
    v = 7200*(x-35)*(11*x-25)*(2*x+5)/((79*x-65)**2*(x*x+125)**2)
    assert CUBICS[1](u) == f*v*v and u.numerator().degree() == 3
    for left, right in [(a, a(-x)), (b, b(-x)), (c, c(-x)), (b, c(-x))]:
        for i in range(8):
            assert any(kronecker(ZZ(q(i) if i < 7 else q[2]), 7) == -1 for q in (left, right))

    z = QQ(25)/11
    assert b(z) == (QQ(210)/11)**2 and c(z) == (QQ(420)/11)**2
    assert sf(h(z)) == 190 and local_sign(h(z)) == 1
    F = pull(b*c, x+1, x)
    assert F == 54880*(x-QQ(1)/14)*(x+QQ(1)/56)*(x+QQ(79)/14)
    X = (54880*x+980)/4900
    assert F*(QQ(54880)/70**3)**2 == X*(X-1)*(X+63)
    squares = {i*i % 32 for i in range(32)}
    good = set()
    for i, j in product((1, 3, 7, 21, -1, -3, -7, -21), (1, 2, -1, -2)):
        if i*j <= 0:
            continue
        for r, t in product(squares, repeat=2):
            if (r | t) % 2 and (i*r-t) % 32 in {j*k % 32 for k in squares} and (
                    i*r+63*t) % 32 in {i*j*k % 32 for k in squares}:
                good.add((i, j))
    assert good == {(1, 1), (1, 2), (-7, -1), (-7, -2)}

    # Positive sign on an infinite parameter curve, with just three sections.
    z = QQ(3)/17
    g = 15*x*(x+1)
    assert a(z) == (QQ(70)/17)**2 and g(z) == (QQ(30)/17)**2
    assert sf(H(z)) == 1799490 and local_sign(H(z)) == 1
    assert not candidate(H*g//(x+1)**2) and not candidate(H*a*g//(x*x-1)**2)
    F = pull(a*g, x+1, x)
    w = 1/(z-1)
    curve = EllipticCurve([0, F[2], 0, F[1]*F[3], F[0]*F[3]**2])
    P = curve([F[3]*w, F[3]*w*w*(QQ(70)/17)*(QQ(30)/17)])
    assert P[0] == 1020 and abs(P[1]) == 9000
    for p, order in [(11, 6), (17, 10)]:
        assert curve.discriminant().valuation(p) == 0
        assert curve.change_ring(GF(p))(P).order() == order
    print("Signs: octic classes mod 9 and 25, cubic projection, rank-zero descent, positive example")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    models = list(sextics())
    assert len(models) == 38
    threefold(models)
    surface(models)
    four_sextics(models)
    parameter_tests()
