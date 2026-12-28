"""All-degree neighbour test in LT8. Run with sage -python."""
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt

from sage.all import (QQ, ZZ, QuadraticField, RealIntervalField, identity_matrix,
                      matrix, prod, GF, PolynomialRing, prime_range)
from verify_long_twist_obstructions import (
    H, R, genus_two_test, pull, rational, roots, sextics, sf, spectrum, x,
)


def subsets(items, size=None):
    if size is None:
        for i in range(len(items)+1):
            yield from combinations(items, i)
    else:
        yield from combinations(items, size)


def short_excluded(rows, limit):
    """Check a lower bound via exact Gram determinants in a new basis."""
    basis, change = rows.LLL(transformation=True)
    assert abs(change.det()) == 1 and change*rows == basis
    gram = basis*basis.transpose()
    prev = 1
    for i in range(1, gram.nrows()+1):
        curr = gram[:i, :i].det()
        if curr <= prev*limit:
            return False
        prev = curr
    return True


def power_coefficient(g, p, k, d):
    """Coefficient of 1 (rational) or w (quadratic) after powering."""
    m = p**(2*k)
    e = 4*p*(p*p-1)*p**k
    if not d:
        return (pow(g, e, m)-1) % m
    # w^2 = a*w+b in the maximal order
    a = int(d % 4 == 1)
    b = (d-a)//4 if a else d
    u, v = g[0]-a*g[1], (a+1)*g[1]

    def reduce(c):
        return int(c.numerator())*pow(int(c.denominator()), -1, m) % m

    def mul(x, y, z, t):
        return (x*z+b*y*t) % m, (x*t+y*z+a*y*t) % m

    u, v = reduce(u), reduce(v)
    r, s = 1, 0
    while e:
        if e % 2:
            r, s = mul(r, s, u, v)
        u, v = mul(u, v, u, v)
        e //= 2
    return s


def finite_cut(p, gens, bounds, d=0, target=None):
    """Exclude beta congruent to 1 modulo p^k in the integer ring."""
    k = max(2, int(ZZ(prod(bounds)).exact_log(p)))
    while True:
        m = p**k
        columns = gens if target is None else gens+[target(k)]
        assert len(columns) == len(bounds)
        c = [power_coefficient(g, p, k, d) for g in columns]
        assert all(t % m == 0 for t in c)
        c = [t//m for t in c]
        f = gcd(m, *c)
        if f < m:
            n = m//f
            i = next(i for i, t in enumerate(c) if t//f % p)
            inv = pow(c[i]//f, -1, n)
            rows = identity_matrix(ZZ, len(c))
            for j, t in enumerate(c):
                rows[j, i] = n if i == j else (-inv*(t//f)) % n
            if short_excluded(rows, sum(t*t for t in bounds)):
                return k
        k += max(1, k//4)


def arch_cut(gens, d, h, pair=None):
    """Certify |1-beta| >= 2^-k at the chosen embedding."""
    k = 4
    while True:
        I = RealIntervalField(k+80)
        z = I(abs(d)).sqrt()
        if d < 0:
            assert all(g[0] > 0 for g in gens)
            logs = [(g[1]*z/g[0]).arctan() for g in gens] + [I.pi()/2]
        else:
            logs = [(g[0]+g[1]*z).log() for g in gens]
        if pair:
            assert d > 0
            a, b = (I(t).sqrt() for t in pair)
            logs.append(abs((a+b)/(a-b)).log())
        entries = []
        for v in logs:
            t = v*2**k
            a = ZZ(t.center().round())
            assert abs(t-a) < 1
            entries.append(a)
        rows = identity_matrix(ZZ, len(entries)).augment(matrix(ZZ, [entries]).transpose())
        if short_excluded(rows, (22*h)**2):
            return k
        k += max(1, k//4)


START = 10**150


@lru_cache(None)
def rational_units(S):
    """All rational x with x, 1-x nonzero S-units."""
    limits = dict.fromkeys(S, START)
    while True:
        improved = {}
        for p in S:
            gens = [q for q in S if q != p]
            k = finite_cut(p, gens, [limits[q] for q in gens])
            improved[p] = min(k-1, limits[p])
        if limits == improved:
            break
        limits = improved
    assert len(S) <= 5
    # The two smallest supports have sizes at most 1, 2.
    powers = {p: [p**i for i in range(1, limits[p]+1)] for p in S}
    vals = set()
    for i in range(2):
        for j in range(i, 3):
            if i+2*j > len(S):
                continue
            for A in subsets(S, i):
                for B in subsets(sorted(set(S)-set(A)), j):
                    for aa in product(*(powers[p] for p in A)):
                        for bb in product(*(powers[p] for p in B)):
                            a, b = prod(aa), prod(bb)
                            for c in (a+b, abs(a-b)):
                                if c and smooth(c, S):
                                    l, m, n = sorted([a, b, c])
                                    assert l+m == n
                                    vals.update((QQ(l)/n, QQ(m)/n, QQ(n)/l,
                                                 QQ(n)/m, -QQ(l)/m, -QQ(m)/l))
    assert all(t != 0 and t != 1 and smooth(t.numerator(), S)
               and smooth(t.denominator(), S) and smooth((1-t).numerator(), S) for t in vals)
    print("Rational units", S, limits, len(vals))
    return vals


def smooth(n, S):
    assert n
    for p in S:
        while n % p == 0:
            n //= p
    return abs(n) == 1


def generators(S, d):
    assert d in (-1, -3, -5, -15, 3, 5, 15) and smooth(d, S)
    K = QuadraticField(d, 'w')
    z = K.gen()
    G = {}
    if d > 0:
        G[1] = {3: 2+z, 5: (3+z)/2, 15: 4+z}[d]
    for p in S:
        if len(K.primes_above(p)) == 1:
            continue
        for b in range(1, 8*p+1):
            n = 4*p*p+b*b*d
            if n < 0 or isqrt(n)**2 != n:
                continue
            g = (isqrt(n)+b*z)/(2*p)
            if not g.is_integral():
                assert (p*g).is_integral() and g.norm() == 1
                assert g[0] > 0 and g[0]+4*g[1] < 8
                G[p] = g
                break
        else:
            raise AssertionError((S, d, p))
    assert abs(d) == 3 or len(G) <= 3
    return K, G


def quad_cut(S, d, G):
    h = START
    while True:
        gs = list(G.values())
        bounds = [4*h if p == 1 else h for p in G]
        m = 1
        for p in S:
            if p not in G:
                k = finite_cut(p, gs, bounds, d)
                m *= p**(2*k-1)
        k = arch_cut(gs, d, h)
        new_h = int(m).bit_length()+2*k+2
        if new_h >= h:
            return h
        h = new_h


@lru_cache(None)
def quad_units(S, d):
    """All rational y with y S-integral and y^2-d an S-unit."""
    assert abs(d) != 3
    K, G = generators(S, d)
    z = K.gen()
    torsion = [1, -1, z, -z] if d == -1 else [1, -1]
    ans = set()
    cuts = []

    def retain(beta):
        if beta != 1:
            y = QQ(z*(beta+1)/(beta-1))
            assert smooth(y.denominator(), S) and smooth((y*y-d).numerator(), S)
            ans.update([y, -y])

    for T in subsets([p for p in G if p != 1]):
        active = {p: g for p, g in G.items() if p in T or p == 1}
        h = quad_cut(S, d, active) if active else 0
        cuts.append(h)
        bound = 1 << h
        # Enumerate valuations, up to simultaneous inversion.
        ranges = []
        for i, p in enumerate(T):
            options = []
            for v in range(1, int(ZZ(bound).exact_log(p))+1):
                options.append((p**v, G[p]**v))
                if i:
                    options.append((p**v, G[p]**(-v)))
            ranges.append(options)
        for choice in product(*ranges):
            D = int(prod(pair[0] for pair in choice))
            if D > bound:
                continue
            b = prod([pair[1] for pair in choice], K.one())
            if d < 0:
                for t in torsion:
                    a = int(ZZ(2*D*(t*b)[0]))
                    m = 2*D-a
                    if m and smooth(m, S):
                        retain(t*b)
            else:
                # Trace recurrence for the two directions of the unit exponent.
                eps = G[1]
                tr = int(eps.trace())
                a = int(ZZ(2*D*b[0]))
                c = int(ZZ(2*D*(eps*b)[0]))
                for sign, v, w in [(1, a, c), (-1, tr*a-c, tr*(tr*a-c)-a)]:
                    k = int(sign < 0)
                    while v <= 2*bound or w < v:
                        for t in (1, -1):
                            m = 2*D-t*v
                            if m and smooth(m, S):
                                retain(t*b*eps**(sign*k))
                        v, w = w, tr*w-v
                        k += 1
    print("Norm-one units", S, d, "largest bit bound", max(cuts), "values", len(ans))
    # Direct control for small y, including the roots of unity.
    for q in range(1, 21):
        for a in range(-20, 21):
            y = QQ(a)/q
            ok = smooth(y.denominator(), S) and smooth((y*y-d).numerator(), S)
            assert (y in ans) == ok
    return ans


def local_target(p, a, b, d, G, k):
    """Approximate rho adjusted to a p-unit. Scale the two roots together."""
    c = int((a-b).valuation(p))
    assert min(a.valuation(p), b.valuation(p)) >= 0 and a.valuation(p) % 2 == 0
    prec = 2*k+3*c+10
    # A rational approximation to either square root of a suffices (u -> -u).
    shift = int(a.valuation(p))//2
    unit = a/p**(2*shift)
    modulus = p**(2*prec)
    value = int(unit.numerator())*pow(int(unit.denominator()), -1, modulus) % modulus
    t = next(i for i in range(1, p) if (i*i-value) % p == 0)
    # Newton lifting. The final congruence certifies the approximation also at 2.
    for _ in range((2*prec).bit_length()+2):
        if p == 2:
            t = (t-((t*t-value)//2)*pow(t, -1, modulus)) % modulus
        else:
            t = (t-(t*t-value)*pow(2*t, -1, modulus)) % modulus
    root = ZZ(t*p**shift)
    assert (root**2-a).valuation(p) >= 2*prec and root.valuation(p) < prec
    K = next(iter(G.values())).parent()
    y = (b/d).sqrt()*K.gen()
    rho = (a+b+2*root*y)/(a-b)
    candidates = []
    for j in (range(-c, c+1) if p in G else [0]):
        g = rho/G[p]**j if j else rho
        if g.minpoly().denominator() % p and g.norm().valuation(p) == 0:
            candidates.append(g)
    assert len(candidates) == 1
    return candidates[0]


def pair_bound(a, b, A, B, d):
    """Bound the first ratio using approximation of the second."""
    h = 10**300
    while True:
        other = 4*h+256
        limits = {}
        for p in A:
            if p == 1:
                assert a > 0 and b > 0
                k = arch_cut(list(B.values()), d, other, (a, b))
                limits[1] = k+40
                continue
            scale = min(int(a.valuation(p)), int(b.valuation(p)))//2
            factor = QQ(p)**(-2*scale)
            aa, bb = a*factor, b*factor
            c = int((aa-bb).valuation(p))
            V = [g for q, g in B.items() if q != p]
            bounds = [4*other if q == 1 else other for q in B if q != p]
            k = finite_cut(p, V, bounds+[1], d,
                           lambda k: local_target(p, aa, bb, d, B, k))
            limits[p] = k+c
        new_h = limits.get(1, 0)+sum(p.bit_length()*v for p, v in limits.items() if p != 1)
        if new_h >= h:
            return limits
        h = new_h


def pair_proposals(a, b, S):
    if a > 0 and b < 0:
        a, b = b, a
    da, db = int(sf(a)), int(sf(b))
    K, A = generators(S, da)
    _, B = generators(S, db)
    assert all(smooth(z.numerator(), S) and smooth(z.denominator(), S) for z in [a, b, a-b])
    assert max(abs(ZZ(z.numerator())) for z in (a, b, a-b)) < 2**16
    assert max(z.denominator() for z in (a, b, a-b)) < 2**16
    assert A and B and abs(da) != 3 and abs(db) != 3
    assert a < 0 or b > 0
    if da != db:
        generators(S, int(sf(a*b)))  # Independent units for the regulator bound.
    limits = pair_bound(a, b, A, B, db)
    print("Pair", S, a, b, limits, flush=True)
    # First ratio 1 is the point at infinity. Others recover u uniquely.
    yield None
    z = K.gen()
    alpha = (a/da).sqrt()*z
    ranges = [[K.one(), -K.one(), z, -z] if da == -1 else [K.one(), -K.one()]]
    for p, g in A.items():
        m = limits[p] if p != 1 else limits[1]+3*sum(v for q, v in limits.items() if q != 1)
        ranges.append([g**i for i in range(-m, m+1)])
    for choice in product(*ranges):
        beta = prod(choice)
        if beta == 1:
            continue
        u = QQ(alpha*(beta+1)/(beta-1))
        if smooth((u*u-b).numerator(), S):
            assert smooth((u*u-a).numerator(), S)
            yield u


def proposals(h, old, S):
    rats = sorted(set(rational(h))-{old})
    pairs = [q for q, e in h.factor() if q.degree() == 2]
    assert len(rats)+2*len(pairs) == 5 and len(rats) in (1, 3)
    assert all(q[1] == 0 for q in pairs)
    if len(rats) == 3:
        a, b, c = rats
        # t = ((u-a)/(u-c)) * (b-c)/(b-a)
        for t in rational_units(S):
            w = t*(b-a)/(b-c)
            yield (a-w*c)/(1-w) if w != 1 else None
    if len(pairs) == 2:
        a, b = [-q[0] for q in pairs]
        pts = set(pair_proposals(a, b, S))
        # Test primitive pairs directly, including denominators outside S.
        for n in range(1, 41):
            for m in range(-40, 41):
                if gcd(m, n) == 1:
                    ok = all(smooth((m*m-c*n*n).numerator(), S) for c in (a, b))
                    assert (QQ(m)/n in pts) == ok
        yield from pts
    for r, q in product(rats, pairs):
        # z = 1/(u-r), quadratic roots become a +/- b sqrt(d)
        f = pull(q, r*x+1, x).monic()
        (d, a, b), _ = roots(f)
        assert f == (x-a)**2-d*b*b
        assert smooth(a.denominator(), S) and smooth(b.numerator(), S)
        assert smooth(b.denominator(), S)
        for y in quad_units(S, int(d)):
            w = a+b*y
            yield r+1/w if w else None


@lru_cache(None)
def possible_residue(f, p, v):
    """Allow either twist sign. Use v=p for a branch at infinity."""
    g = PolynomialRing(GF(p), 'x')(f)
    if g.degree() != 5 or not g.is_squarefree() or (v != p and not g(v)):
        return True
    z = R([ZZ(c) for c in g.list()])
    if v == p:
        r = next(i for i in range(6) if z(i) % p)
        test = pull(z, r*x+1, x)*x
    else:
        test = z*(x-v)
    assert spectrum(test, p) is not None
    return any(genus_two_test(test, p, s) for s in (-1, 1))


def possible(f, u):
    for p in prime_range(7, 150):
        p = int(p)
        if f.denominator() % p == 0:
            continue
        v = p if u is None or u.denominator() % p == 0 else int(GF(p)(u))
        if not possible_residue(f, p, v):
            return False
    return True


def neighbours():
    total = marks = 0
    hits = []
    models = list(sextics())
    assert len(models) == 38
    for i, h in enumerate(models):
        if not rational(h):
            continue
        g = h(rational(h)[-1]*x).monic()
        assert g(-x) == g and g.degree() == 6 and g(0) and g.is_squarefree()
        S = tuple(sorted({2, 3, 5} | set(map(int, g.discriminant().support()))))
        assert smooth(g.denominator(), S) and len(S) <= 5 and max(S) <= 149
        for r in rational(g):
            if r < 0:
                continue
            vs = set(proposals(g, r, S))-set(rational(g))
            f = g//(x-r)
            res = [u for u in vs if possible(f, u)]
            print("Model, old root, proposals, survivors", i, r, len(vs), res, flush=True)
            total += len(vs)
            marks += 1
            hits.extend((g, r, u) for u in res)
    J = -7*(x*x-1)*(x*x-225)*(x*x+125)
    assert (total, marks, len(hits)) == (10020, 26, 3)
    assert set(hits) == {(H(5*x).monic(), QQ(1)/5, -QQ(19)/45),
                         (J(15*x).monic(), QQ(1)/15, QQ(-11)/3),
                         (J(15*x).monic(), QQ(1), QQ(13)/237)}
    print("LT8:", total, "proposals at", marks, "marks up to reflection. Three LT6 rows.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert short_excluded(identity_matrix(ZZ, 2), 0)
    assert not short_excluded(identity_matrix(ZZ, 2), 1)
    neighbours()
