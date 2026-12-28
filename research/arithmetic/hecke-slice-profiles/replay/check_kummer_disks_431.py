"""Finite steps for simultaneous approximation at 61 and 8689. Run with assertions."""
from fractions import Fraction as Q
from itertools import product
from math import gcd
from pathlib import Path

from check_kummer_diagonal_431 import (
    D, F, H, add, cubic, mod, primes, primitive, r, ratios, tables,
)
import check_kummer_zero_431 as zero

if not __debug__:
    raise RuntimeError("Enable assertions")

# Characters of U at 61. The four Selmer rows have no supplied A point.
from_pairing = {-34330774: 1, -2071126849: -1, -5419173565: -1, -191147385982: 1}


def label(v):
    i, j, h, l = v
    return min(((i*b + 16*k) % 32, j, (h*b + 8*k) % 16, l)
               for b in range(1, 32, 2) for k in (0, 1))


def span(d, points, signs):
    assert all(cubic(F, x) == d*y*y != 0 for x, y in points)
    cols = []
    for p, n, table, s in zip(primes, (32, 4304), tables, signs):
        assert (s*s*D - d) % p == 0
        cols.append([table[mod(x, p), mod(s*y, p)] for x, y in points])
        for P in points:
            try:
                primitive(P, d, F, p, n)
                break
            except (ValueError, AssertionError):
                continue
        else:
            raise AssertionError((p, d, "no primitive E step"))
    assert any(h % 269 for h, _ in cols[1])
    S = {(0, 0, 0, 0)}
    for left, right in zip(*cols):
        V = left + right
        S = {tuple((x+k*y) % m for x, y, m in zip(U, V, (32, 2, 16, 2)))
             for k in range(32) for U in S}
    return S


def sources():
    path = Path(__file__).parent.parent / "data/kummer_disks_431.txt"
    target = {(label(v), c) for v in product(range(2, 32, 2), range(2),
                                             range(0, 16, 2), range(2))
              if v[0] != 16 for c in (1, -1)}
    assert len(target) == 112
    seen = set()
    for row in path.read_text().splitlines():
        ds, *entries = row.split()
        d = int(ds)
        assert d not in seen and len(entries) % 2 == 0
        seen.add(d)
        vals = list(map(Q, entries))
        points = list(zip(vals[::2], vals[1::2]))
        signs = [next(i for i in range(1, p) if (D*i*i-d) % p == 0) for p in primes]
        if d in from_pairing:
            chi = from_pairing[d]
            # Both relative orientations must give the same claimed labels.
            S = span(d, points, signs)
            R = span(d, points, [signs[0], -signs[1]])
        else:
            u, w = B = points.pop(0)
            assert cubic(H, u) == d*w*w != 0
            B2 = add(B, B, d, H)
            B4 = add(B2, B2, d, H)
            for k, p in enumerate(primes):
                U = mod((u+r)/p, p)
                assert U and mod(w/p, p)
                primitive(B4, d, H, p, p-1)
                if mod(signs[k]*w/(u+r), p) > p//2:
                    signs[k] *= -1
                assert mod(signs[k]*w/(u+r), p)**2 % p == mod((-3*r+H[0])/D, p)
                if p == 61:
                    chi = 1 if pow(U, 30, p) == 1 else -1
                    if d == -10381:
                        assert U == 11 and pow(48*U**4, 20, p) != 1
                if d == -13231:
                    assert B == (Q(-143200327415, 88965244), Q(219373229875193851, 48261064877924))
                    x, y = points[0]
                    assert (x, y) == (Q(167, 121), Q(332, 1331))
                    i, j = tables[k][mod(x, p), mod(signs[k]*y, p)]
                    assert (signs[k] % p, U, i, j) == ((58, 33, 14, 1), (4684, 6592, 2734, 1))[k]
                    assert 2311*i % (32, 4304)[k] == 2
            S = R = span(d, points, signs)
            if d == -10381:
                assert set(product([0, 16], [0], range(0, 16, 2), range(2))) <= S
        target -= {(v, chi) for v in set(map(label, S)) & set(map(label, R))}
    assert not target, sorted(target)
    assert len(seen) == 16 and set(from_pairing) | {-10381, -13231} <= seen
    print("All 112 signed labels and both torsion starts passed.")


def units():
    for table, p in zip(tables, primes):
        assert all((3*P[0]**2-139) % p for P in table if P)
    for j in (0, 1):
        for h in range(0, 16, 2):
            ys = [P[1] for P, (a, b) in tables[1].items()
                  if a % 16 == h and b == j and a % 269]
            assert len(ys) == 268
            ratios(8689, ys, (2, 3, 181))
        for g in (2, 4):
            ys = [P[1] for P, (i, b) in tables[0].items() if gcd(i, 32) == g and b == j]
            assert all(pow(y*ys[0], 30, 61) == 1 for y in ys)
            assert sum(all(pow(y, n, 61) == pow(ys[0], n, 61) for y in ys)
                       for n in range(1, 61)) == 2

    c = Q(-19321, 2536)
    f, g, h = cubic(F, c), 3*c, 3*c*c-139
    p = 61
    for x, K, bad in [(41, 3, {8, 53}), (0, 25, {5, 56})]:
        X = x-c
        assert mod(X*X-h, p) == 0
        assert mod(634**2*f*cubic(F, x)/(p*X)**2, p) == K
        m = pow(K, -16, p) * pow(48, -8, p) % p
        assert pow(m, 15, p) == 1 and pow(m, 5, p) != 1 and pow(m, 3, p) != 1
        exceptional = set()
        for u in range(1, p):
            q = Q(p*u, 634)
            k = cubic(F, x)*cubic(H, p*u-r)/(634**3*(X*q-f)**2)
            v = k*k+(18*f-2*g*h)*k+4*139**3-27*634**2
            if mod((v*v-64*f*k**3)/p**2, p) == 0:
                exceptional.add(u)
        assert exceptional == bad
        assert not bad & {48**4*pow(u, 17, p) % p for u in bad}
    print("Even ordinate ratios, graph commutators and four exceptional units passed.")


def affine():
    p = 61
    gs, r0 = zero.models(p)
    E = zero.table(p, (-634, -139, 0, 1), D, 32, True)
    A = zero.table(p, gs[0], D, 60, False)
    for i, g in enumerate(gs):
        beta = next(y for y in range(p) if zero.cubic(gs[1], y) % p == 0)

        def key(x, y):
            if zero.F(x) % p == 0 or x not in E:
                return None
            j, b = E[x]
            u = y if not i else (-r0+(2*g[2]*beta+g[1])*pow(y-beta, -1, p)) % p
            if A[u][0] % 5 == 0:
                return None
            return gcd(j, 32), b, gcd(A[u][0], 12)

        def orbit(s, root):
            seq = zero.coord(p, i, s, root)
            return {key(x, y) for k, (x, y, z) in enumerate(seq)
                    if z and (len(seq) % p or (1+3*k) % p) and (len(seq) % 2 or k % 2 == 0)}

        target = {key(x, y) for x in E if x is not None and zero.F(x) % p
                  for y in range(p) if pow(D*zero.cubic(g, y), 30, p) == 1}
        target.discard(None)
        assert len(target) == 48
        roots = [(x, y) for x in range(p) if zero.F(x) % p == 0
                 for y in range(p) if zero.cubic(g, y) % p == 0]
        reached = set()
        for s in range(1, 31):
            for root in roots:
                reached |= orbit(s, root)
        if i:
            assert target-reached == {(8, 0, 6), (8, 0, 12)}
            assert key(36, 3) in reached and key(36, 3) is not None
            reached |= orbit(5, (36, 3))
        assert target <= reached
    for p, s, root, n in [(61, 5, (51, 32), 59), (8689, 8, (927, 3826), 8539)]:
        seq = zero.coord(p, 0, s, root)
        assert len(seq) == n
        co = zero.models(p)[0][0]
        x, y, z = seq[1]
        assert (x, y, z) == ((0, 19, 1) if p == 61 else (6463, 8563, 1))
        assert zero.F(x) % p and (3*x*x-139) % p and (co[1]+2*co[2]*y+3*y*y) % p
    assert len(zero.coord(61, 0, 11, (13, 11))) == 77
    assert zero.tangent(61, 0, 11, (13, 11)) == (32, 17, 40, 54)
    print("Both exits and 96 affine types passed.")


sources()
units()
affine()
