"""Finite part of CM_NEWTON_CM_CENTERS.md. Run sage -python, without -O."""

from itertools import combinations
from math import gcd as int_gcd
from math import prod

from sage.all import GF, QQ, ZZ, PolynomialRing, gcd, identity_matrix, matrix, pari
from verify_cm_newton_pade_termination import equations, family, specialize, supported

# Each row gives the simultaneous upper bounds on absolute valuations.
ROUNDS = {
    13: [[413, 520, 520, 225], [33, 39, 39, 19], [28, 29, 29, 17], [25, 28, 28, 17]],
    17: [[618, 618, 203], [48, 48, 17], [37, 37, 13], [36, 36, 13]],
}
COUNTS = {
    13: [(17, 458), (23, 76), (29, 7), (43, 1)],
    17: [(13, 117), (19, 26), (43, 2), (47, 0)],
}


def cusp_data(d, K, u, f):
    """Check that the three deleted sections and both nodes stay distinct."""
    s = K.gen()
    if d == 13:
        eps, primes, bad = (3 + s) / 2, [K(2), (1 + s) / 2, (1 - s) / 2, s], {2, 3, 13}
    else:
        eps, primes, bad = 4 + s, [(3 + s) / 2, (3 - s) / 2, s], {2, 17}
    assert eps.norm() == -1
    assert [abs(a.norm()) for a in primes] == ([4, 3, 3, 13] if d == 13 else [2, 2, 17])
    L = equations(d, s, u)[0][0][3] / 4
    for a in [L, 4 - L]:
        assert supported(a.norm(), bad) and supported(a.denominator(), bad)
    assert f.is_monic() and f.degree() == 5
    assert all(supported(a.denominator(), bad) for c in f for a in c)
    for b in [K(0), K(1) / 4, 1 / L]:
        g = PolynomialRing(K, "x")([c(b) for c in f])
        roots = g.roots()
        assert sorted(m for a, m in roots) == [1, 2, 2]
        assert all(supported(a.denominator(), bad) for a, m in roots)
        assert all(
            supported((a - b).norm(), bad) for (a, _), (b, _) in combinations(roots, 2)
        )
    return L, eps, primes


def mul(a, b, h, mod):
    i, j = a
    x, y = b
    return ((i * x + h * j * y) % mod, (i * y + j * (x + y)) % mod)


def maps(d, gens, pi, m):
    # O_K=Z[w], w^2=w+h. Values modulo p^(2m).
    h = (d - 1) // 4
    q = abs(int(pi.norm()))
    p = 2 if q == 4 else q
    mod = p ** (2 * m)
    exp = 2 * (q - 1) * p ** (m + 1)

    def coords(z):
        return int(z[0] - z[1]), int(2 * z[1])

    if p != d and q != 4:
        i, j = coords(pi)
        t = (-i * j) % p
        assert abs(j) == 1
        for _ in range((2 * m).bit_length()):
            t = (t - (t * t - t - h) * pow(2 * t - 1, -1, mod)) % mod
        assert (t * t - t - h) % mod == 0 and (i + j * t) % p == 0
    cols = []
    for z in gens:
        a = coords(z)
        b = (1, 0)
        k = exp
        while k:
            if k % 2:
                b = mul(a, b, h, mod)
            a = mul(a, a, h, mod)
            k //= 2
        i, j = b
        r = [i - 1, j] if q == 4 or p == d else [(i - 1 + t * j) % mod]
        assert all(v % p**m == 0 for v in r)
        cols.append([(v // p**m) % p**m for v in r])
    return p**m, matrix(ZZ, cols)


def certify(d, eps, primes, pi, m, B):
    gs = [eps] + [a for a in primes if a != pi]
    n = len(gs)
    mod, A = maps(d, gs, pi, m)
    # impose congruences one column at a time
    T = identity_matrix(ZZ, n)
    for v in A.columns():
        H, U = matrix(ZZ, n, 1, T * v).hermite_form(transformation=True)
        assert (
            abs(U.det()) == 1
            and U * (T * v) == H.column(0)
            and all(t == 0 for t in H.column(0)[1:])
        )
        U = matrix(ZZ, U.rows())
        U.rescale_row(0, mod // gcd(mod, H[0, 0]))
        T = U * T
    assert (T * A) % mod == 0
    R = T.LLL()
    assert abs(T.det()) == abs(R.det()) and (R * A) % mod == 0
    return (R * R.transpose()).inverse().trace() * (25**2 + n - 1) * B**2 < 1


def reduce_bounds(d, eps, primes):
    B = 10**60
    for row in ROUNDS[d]:
        assert len(row) == len(primes)
        for pi, bound in zip(primes, row):
            e = 2 if abs(pi.norm()) == d else 1
            m = (bound + 1) // e
            assert e * m == bound + 1 and m >= 2
            assert certify(d, eps, primes, pi, m, B)
        B = max(row)
    return row


def solve(d, eps, primes, bounds):
    """Enumerate a representative of every orbit using at most two primes."""
    M = prod(abs(pi.norm()) ** b for pi, b in zip(primes, bounds))
    scale = 260 if d == 13 else 130
    assert (3 if d == 13 else 8) ** scale > 3 * M ** (2 if d == 13 else 3)
    start = eps ** (-scale)
    a = int(eps.trace())
    support = 78 if d == 13 else 34

    def smooth(n):
        while n > 1 and (g := int_gcd(n, support)) > 1:
            n //= g
        return n == 1

    sol = set()
    for i, j in combinations(range(len(primes)), 2):
        for e in range(-bounds[i], bounds[i] + 1):
            for f in range(-bounds[j], bounds[j] + 1):
                u = primes[i] ** e * primes[j] ** f * start
                H = int(u.denominator())
                t = int((u * H).trace()) * H
                v = int((u * H * eps).trace()) * H
                N = int((H * u).norm())
                h = H * H
                for n in range(-scale, scale + 1):
                    for sg in (-1, 1):
                        # N_{K/Q}(H(1 - sg*u*eps^(n+scale))).
                        if smooth(abs(h + N - sg * t)):
                            x = sg * u * eps ** (n + scale)
                            assert x != 1 and x != 0
                            sol.update(
                                [x, 1 - x, 1 / x, 1 / (1 - x), 1 - 1 / x, x / (x - 1)]
                            )
                    t, v, N = v, t + a * v, -N
    return sol


def frob(p, g):
    if not g.is_squarefree():
        return
    ch = [-1] * p
    for i in range(1, p):
        ch[i * i % p] = 1
    ch[0] = 0
    d = ch.index(-1)
    co = list(map(int, g))[::-1]
    a = 0
    r = 0
    for i in range(p):
        for j in range((p + 1) // 2):
            u, v = 0, 0
            for b in co:
                u, v = (u * i + d * v * j + b) % p, (u * j + v * i) % p
            if j == 0:
                a -= ch[u]
            r -= (1 if j == 0 else 2) * ch[(u * u - d * v * v) % p]
    assert (a * a - r) % 2 == 0
    c = (a * a - r) // 2
    assert list(pari(g).hyperellcharpoly()) == [p * p, -p * a, c, -a, 1]
    if c % p:
        return a, c


def sieve(d, K, f, S):
    records = dict.fromkeys(S)
    for p, count in COUNTS[d]:
        assert ZZ(p).is_prime() and p != d
        roots = GF(p)(d).sqrt(all=True)
        assert len(roots) == 2
        for s in roots:
            co = specialize(f, s)
            cache = {}
            for b in list(records):
                if b.denominator() % p == 0:
                    continue
                z = GF(p)(b[0]) + s * GF(p)(b[1])
                if z not in cache:
                    G = PolynomialRing(GF(p), "x")([c(z) for c in co])
                    cache[z] = frob(p, G)
                row = cache[z]
                if not row:
                    continue
                a, c = row
                h = QQ(a * a - 4 * (c - 2 * p)) / d
                assert h.is_square()
                t = (a + h.sqrt() * K.gen()) / 2
                delta = t * t - 4 * p
                assert delta and delta.norm() > 0 and delta.trace() < 0
                first = records[b]
                if first is None:
                    records[b] = delta
                elif (
                    not (first / delta).is_square()
                    and not (first / delta.galois_conjugate()).is_square()
                ):
                    del records[b]
        print(f"D={d} after p={p}: {len(records)}")
        assert len(records) == count
    return set(records)


def verify(d):
    K, u, _, f = family(d)
    L, eps, primes = cusp_data(d, K, u, f)
    bounds = reduce_bounds(d, eps, primes)
    sol = solve(d, eps, primes, bounds)
    S = {x / (4 * x + L - 4) for x in sol if 4 * x + L != 4}
    print(f"D={d} valuations {bounds}, {len(sol)} solutions, {len(S)} finite centers")
    assert len(S) + 1 == len(sol) == (1305 if d == 13 else 303)
    assert {b[0] for b in S if b[1] == 0} == {
        QQ(65536) / 262141 if d == 13 else QQ(32) / 127
    }
    left = sieve(d, K, f, S)
    if d == 17:
        assert not left
        return
    b = (208 - 64 * K.gen()) / 1755
    assert left == {b}
    x = PolynomialRing(K, "x").gen()
    g = x.parent()([c(b) for c in f])
    assert g.is_squarefree()
    s = K.gen()
    delta = -65 + 10 * s
    assert delta.norm() == 15**2 * 13
    assert delta * ((s - 1) / 6) ** 2 == (-65 + 15 * s) / 2
    t = 10 * x + 2
    assert 3600000 * g == 36 * t**5 - 1040 * t**3 + 1560 * t**2 + 1560 * t + 1183
    print(f"D=13 van Wamelen model at b={b}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for d in (13, 17):
        verify(d)
