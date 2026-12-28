"""Two new branches in Long's character squares. Run with sage -python."""
from collections import Counter
from itertools import combinations_with_replacement, product

from sage.all import (EllipticCurve, GF, QQ, ZZ, PolynomialRing, QuadraticField, matrix, vector,
                      kronecker, prime_range, prod)
from verify_long_twist_obstructions import (
    CUBICS, H, R, ap, matches, pairs, pull, rational, roots, sextics, sf, spectrum, x,
)
from verify_long_even_and_sextics import free_involutions, third_trace

J = -7*(x*x-1)*(x*x-225)*(x*x+125)
ROWS = [(H, 1, -(x-1)*(9*x+19)),
        (J, 1, 5*(x-1)*(x+55)),
        (J, 15, -(x-15)*(79*x-65))]


def labels(f, cubic, n):
    # First rational branch above infinity. The other fixed branches
    # are three rational points, then one conjugate pair.
    d = roots(f)[-1][0]
    K = QuadraticField(d, 'w')
    base = rational(f)
    assert len(base) == 4 and len(roots(f)) == 6 and d < 0
    pair = [a+b*K.gen() for e, a, b in roots(f) if e == d]
    fixed = list(map(K, base))+pair
    assert len(set(fixed)) == 6 and all(not f(t) for t in fixed)
    target = [None]+cubic.change_ring(K).roots(multiplicities=False)
    if len(target) < 4:
        assert len(target) == 2
        # Both conjugate fibres have no fixed points. In even degree
        # they would both be empty of branches, hence imprimitive.
        if n % 2 == 0:
            return
        L = QuadraticField(roots(cubic)[-1][0], 'z')
        target = [None]+cubic.change_ring(L).roots(multiplicities=False)
        assert len(target) == 4
    conj = [target.index(t.trace()-t) if t is not None else 0 for t in target]
    rat = [i for i in range(4) if conj[i] == i]
    possible = rat if target[1].parent() != K else range(4)
    for a, b, c in product(rat, repeat=3):
        for j in possible:
            at = [0, a, b, c, j, conj[j]]
            k = [at.count(i) for i in range(4)]
            for s, t in combinations_with_replacement(range(4), 2):
                if sorted((conj[s], conj[t])) != [s, t]:
                    continue
                add = [(s, t).count(i) for i in range(4)]
                counts = [k[i]+add[i] for i in range(4)]
                if any(m > n or (n-m) % 2 for m in counts) or counts.count(0) >= 2:
                    continue
                yield fixed, target, at, add


def kernel(fixed, target, at, n):
    rows = []
    for z, i in zip(fixed, at):
        powers = [z**j for j in range(n+1)]
        if i:
            a = target[i]
            a = QQ(a) if a in QQ else a
            row = powers+[-a*t for t in powers]
        else:
            row = [0]*(n+1)+powers
        for b in (0, 1):
            rows.append([t[b] if t else 0 for t in row])
    V = matrix(QQ, rows).right_kernel().basis_matrix()
    assert V.nrows() == 2*n-4 or (n == 2 and V.nrows() == 1)
    return V


def restrictions(h, r, b):
    # h is the binary residual of degree r; b odd places still to be assigned.
    if r == b:
        return []
    if r-b == 2:
        if r == 2:
            return [h[1]**2-4*h[0]*h[2]]
        if r == 3:
            a, c, d, e = (h[i] for i in range(4))
            return [c*c*d*d-4*a*d**3-4*c**3*e-27*a*a*e*e+18*a*c*d*e]
        assert r == 4
        a, c, d, e, l = (h[i] for i in range(5))
        I = 12*a*l-3*c*e+d*d
        J0 = 72*a*d*l+9*c*d*e-27*a*e**2-27*l*c*c-2*d**3
        return [4*I**3-J0**2]
    assert (r, b) == (4, 0)
    # 2 q' h - q h' = 0 for a quadratic q.
    return matrix([[((3*j-i-1)*h[i+1-j] if 0 <= i+1-j <= 4 else 0)
                    for j in range(3)] for i in range(5)]).minors(3)


def conditions(fixed, target, at, add, n, V):
    L = target[1].parent()
    T = PolynomialRing(QQ, V.nrows(), 'z')
    U = PolynomialRing(L, V.nrows(), 'z')
    X = PolynomialRing(U, 'X').gen()
    A = vector(U, U.gens())*V.change_ring(U)
    P = X.parent()(list(A[:n+1]))
    Q = X.parent()(list(A[n+1:]))
    eq = []
    for i, t in enumerate(target):
        h = P-t*Q if i else Q
        for j, k in enumerate(at):
            if k == i:
                a = fixed[j]
                if a in QQ:
                    div = X-QQ(a)
                elif L != a.parent():
                    assert at[4] == at[5]
                    if j == 5:
                        continue
                    div = X**2-QQ(a.trace())*X+QQ(a.norm())
                else:
                    div = X-a
                h, rem = h.quo_rem(div)
                assert not rem
        for g in restrictions(h, n-at.count(i), add[i]):
            for b in (0, 1):
                p = T({m:c[b] for m, c in g.dict().items()})
                if p:
                    eq.append(p/p.lc())
    I = T.ideal(eq)
    if I.dimension() <= 1:
        return I
    # Remove components with a common zero, starting with the fixed branches.
    for j in range(5):
        h = P if not at[j] else Q
        a = fixed[j]
        if a in QQ:
            terms = [h(QQ(a))]
        elif L != a.parent():
            terms = (h % (X**2-QQ(a.trace())*X+QQ(a.norm()))).list()
        else:
            terms = [h(a)]
        gens = [T({m:c[b] for m, c in g.dict().items()}) for g in terms for b in (0, 1)]
        I = I.saturation(T.ideal(gens))[0]
        if I.dimension() <= 1:
            return I
    Y = PolynomialRing(T, 'Y')
    num, den = [Y([T({m:c[0] for m,c in g.dict().items()}) for g in h]) for h in (P,Q)]
    assert max(num.degree(), den.degree()) == n
    return I.saturation(T.ideal(num.resultant(den)))[0]


def forms():
    yield H
    yield J
    for f, r, A in ROWS:
        yield (f*A)//(x-r)**2


def projective(I):
    if I.dimension() <= 0:
        return
    assert I.dimension() == 1
    T = I.ring()
    S = PolynomialRing(QQ, T.ngens(), 'v', order='lex')
    v = S.gens()
    hom = T.hom(v, S)
    eq = [hom(e) for e in I.gens()]
    for i, t in enumerate(v):
        L = S.ideal(eq+[t-1])
        eq.append(t)
        if L.dimension() == -1:
            continue
        assert L.dimension() == 0
        # Lex basis projects onto the remaining variables at each step.
        pts = [{}]
        for j in reversed(range(len(v))):
            g = next(g for g in L.groebner_basis() if g.lm() == v[j]**g.degree(v[j]))
            pts = [dict(list(pt.items())+[(v[j], a)]) for pt in pts
                   for a in rational(g.subs(pt).univariate_polynomial())]
        for pt in pts:
            if all(not e.subs(pt) for e in L.gens()):
                yield vector(QQ, [pt[u] for u in v])


def candidates(f, cubic, n, counts):
    for args in labels(f, cubic, n):
        V = kernel(*args[:3], n)
        counts['systems'] += 1
        if n == 2:
            sols = [vector(QQ, [1])] if V.nrows() else []
        else:
            I = conditions(*args, n, V)
            sols = projective(I)
        for z in sols:
            counts['rational'] += 1
            r = z*V
            P, Q = R(list(r[:n+1])), R(list(r[n+1:]))
            if max(P.degree(), Q.degree()) != n or P.gcd(Q).degree():
                continue
            h = Q*P*(P**2+cubic[2]*P*Q+cubic[1]*Q**2)
            odd = prod([a for a, e in h.factor() if e%2], R.one())
            q, rem = odd.quo_rem(f.monic())
            if rem or q.degree() not in (1, 2):
                continue
            d = sf(h.leading_coefficient()/f.leading_coefficient())
            assert (h/(d*f*q)).is_square()
            counts['maps'] += 1
            yield q, d



def multiplicity(f, p):
    # Upper bound for an arbitrary scalar twist. Skip bad residues.
    if f.degree() == 7:
        r = next(i for i in range(8) if f(i))
        f = sum(f[j]*(r*x+1)**j*x**(8-j) for j in range(8))
    assert f.degree() == 8
    f = f*f.denominator()
    data = spectrum(f, p)
    if data is None:
        return 3
    a, b = data
    t = third_trace(PolynomialRing(GF(p), 'x')(f), p)
    c = QQ(t-a**3+3*a*b)/3
    assert c in ZZ
    char = x**6-a*x**5+b*x**4-c*x**3+p*b*x*x-p*p*a*x+p**3
    return max(char.valuation(x*x-s*ap(p)*x+p) for s in (-1, 1))


def screen(f, q, m):
    for p in map(int, prime_range(7, 48)):
        if multiplicity(f*q, p) < m:
            return p
    raise AssertionError((f, q, m))


def involutions(i, f, models):
    moving = set()
    for pair in pairs(f):
        for a, b in free_involutions(f//pair):
            q = pull(pair, a, b)
            if q.gcd(f).degree() or q.degree() == 0:
                continue
            assert q.is_squarefree()
            moving.add(q.monic())
    assert len(moving) == (5, 5, 5, 5, 9)[i]
    primes = Counter(screen(f, q, 2) for q in moving)
    stable = list(free_involutions(f))
    assert len(stable) == int(i != 4)
    for a, b in stable:
        # x times its image, possibly followed by a change of chart.
        P, Q = x*a, b
        assert P.gcd(Q) == 1 and P.degree() == 2
        L = PolynomialRing(QQ, 't')
        t = L.gen()
        C = PolynomialRing(L, 'X')
        for z in range(10):
            M = Q+z*P
            if f.gcd(M).degree():
                continue
            fibre = C(P)-t*C(M)
            disc = fibre.discriminant()
            if disc.degree() == 2:
                break
        else:
            raise AssertionError(f)
        g = C(f).resultant(fibre)
        assert g.degree() == 6 and g.monic().is_square()
        h = R(g.monic().sqrt()*disc.monic())
        assert h.degree() == 5 and h.is_squarefree()
        for model in models:
            for r in rational(model):
                assert not list(matches(h, model//(x-r)))
    print('Involutions:', i, sorted(primes.items()), 'stable:', len(stable))


def examples(hits):
    for k, (h, r, A) in enumerate(ROWS):
        B = 315*x*x-10*x+175 if k == 0 else 119*x*x+3850
        u = QQ(3)/17 if k == 0 else QQ(25)/11
        idx = 2 if k == 0 else 1
        assert hits[idx][B.monic()] == (sf(B[2]), 2, 2 if k == 0 else 1)
        g = sum((A*B)[j]*(r*x+1)**j*x**(4-j) for j in range(5))
        a = g[3]
        E = EllipticCurve([0, g[2], 0, a*g[1], a*a*g[0]])
        y, z = A(u).sqrt(), B(u).sqrt()
        assert y in QQ and z in QQ and y*z and h(u)
        t = 1/(u-r)
        P = E(a*t, a*t*t*y*z)
        p, q = (11, 13) if not k else (13, 19)
        assert E.discriminant() % p and E.discriminant() % q
        orders = (P.change_ring(GF(p)).order(), P.change_ring(GF(q)).order())
        assert orders == [(6, 5), (8, 7), (8, 6)][k]
        s = sf(-2*h(u))
        sign = -s.sign()
        for prime, eps in ((3, 1), (5, -1)):
            if s % prime:
                sign *= eps*kronecker(s, prime)
        assert sign == 1 and sf(h(u)) == (1799490 if not k else 190)
        print('Positive lift:', u, y, z, sf(h(u)), P, orders)


def main():
    fs = list(forms())
    models = list(sextics())
    assert len(models) == 38
    hits = []
    for i, f in enumerate(fs):
        data = {}
        for n in (2, 3, 4):
            count = Counter()
            for l, c in enumerate(CUBICS):
                for q, d in candidates(f, c, n, count):
                    assert q not in data
                    data[q] = d, n, l
            assert count['systems'] == (168, 682, 854)[n-2]
            assert count['maps'] == [(16,0,0), (16,0,0), (17,2,0), (17,0,0), (0,0,0)][i][n-2]
            print('Form', i, 'degree', n, dict(count), flush=True)
        hits.append(data)
        involutions(i, f, models)
        # Keep a positive witness prime for the actual map as a consistency check.
        for q in data:
            assert any(multiplicity(f*q, p) == 1 for p in map(int, prime_range(7, 48)))
    for i, j in [(0, 2), (1, 3), (1, 4)]:
        assert not hits[i].keys() & hits[j].keys()
        witnesses = Counter()
        for a, b in ((i, j), (j, i)):
            for q in hits[a]:
                assert not q.gcd(fs[b]).degree()
                witnesses[screen(fs[a], q, 2), screen(fs[b], q, 1)] += 1
        print('Pair', i, j, 'tests', sum(witnesses.values()), 'primes', sorted(witnesses.items()))
    examples(hits)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
