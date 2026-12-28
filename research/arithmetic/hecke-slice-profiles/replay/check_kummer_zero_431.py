"""Cubic disks and elliptic residue coverage at 61 and 8689. Python 3."""

from math import gcd, lcm

if not __debug__:
    raise RuntimeError("Enable assertions")

# t=p^(2i)*s, number of points, initial root pair (None for infinity).
ROWS = {
    (61, 0): [(11, 77, None), (5, 59, (13, 11))],
    (61, 1): [(11, 77, (13, 50)), (17, 59, (13, 50)), (23, 62, (13, 50))],
    (8689, 0): [(8, 8539, None)],
    (8689, 1): [(8, 8527, (927, 281)), (9, 8677, (927, 281))],
}


def models(p):
    r = -75313433 * pow(10144, -1, p**7) % p**7
    h = [a * pow(4, -1, p**7) % p**7 for a in [-1122817707359, -28558046, 5]]

    def H(u):
        return ((u + h[2]) * u + h[1]) * u + h[0]

    k = h[2] - 3 * r
    B = 3 * r * r - 2 * r * h[2] + h[1]
    assert B % p**2 == H(-r) % p**4 == 0
    return [
        tuple(x % p for x in h) + (1,),
        (H(-r) // p**4 % p, B // p**2 % p, k % p, 0),
    ], r % p


def F(x):
    return x**3 - 139 * x - 634


def cubic(co, x):
    d, c, b, a = co
    return ((a * x + b) * x + c) * x + d


def triple(p, i, s):
    """Return the orbit by adding B_X. All points here are projective."""
    d, c, b, a = models(p)[0][i]
    t = s * s % p

    def form(X):
        x, u, z = X
        return (
            a * u**3
            + b * u * u * z
            + c * u * z * z
            + d * z**3
            - t * (x**3 - 139 * x * z * z - 634 * z**3)
        ) % p

    def grad(X):
        x, u, z = X
        return (
            -t * (3 * x * x - 139 * z * z),
            3 * a * u * u + 2 * b * u * z + c * z * z,
            b * u * u
            + 2 * c * u * z
            + 3 * d * z * z
            + t * (278 * x * z + 1902 * z * z),
        )

    def norm(X):
        scale = pow(next(v for v in reversed(X) if v % p), -1, p)
        return tuple(v * scale % p for v in X)

    def third(X, Y):
        dx = grad(X)
        if X == Y:
            x, u, z = dx
            Y = (u, -x, 0) if x % p or u % p else (1, 0, 0)
            if norm(Y) == X:
                Y = (z, 0, -x) if x % p else (0, z, -u)
            a = form(Y)
            b = -sum(l * r for l, r in zip(grad(Y), X))
        else:
            a = sum(l * r for l, r in zip(grad(Y), X))
            b = -sum(l * r for l, r in zip(dx, Y))
        Z = norm(tuple(a * v + b * w for v, w in zip(X, Y)))
        assert not form(Z)
        return Z

    def seq(X):
        X = norm(X)
        assert form(X) == 0
        W = third(X, X)
        Y = X
        out = []
        while True:
            out.append(Y)
            Y = third(third(Y, X), W)  # L-(L-Y-X)-W=Y+X-W=Y+B_X
            if Y == X:
                return out
            assert len(out) < 2 * p

    return seq


def coord(p, i, s, root):
    if root is None:
        z = next(z for z in range(p) if (z**3 - s * s) % p == 0)
        return triple(p, i, s)((1, z, 0))
    else:
        return triple(p, i, s)((root[0], root[1], 1))


def tangent(p, i, s, root):
    """Differentiate the residual tangent output with respect to s.
    Only residues of fixed coefficients and of the constant root pair matter."""

    g = models(p)[0][i]
    d, c, b, a = g

    def point(s):
        m = p * p
        t = s * s % m
        if root is None:
            z = next(z for z in range(p) if (z**3 - s * s) % p == 0)
            z = (z - (z**3 - t) * pow(3 * z * z, -1, m)) % m
            h = -b * pow(3, -1, m) % m
            x = (
                -(h**3 + b * h * h + c * h + d + 634 * t)
                * pow((3 * h * h + 2 * b * h + c) * z + 139 * t, -1, m)
                % m
            )
            return x, (z * x + h) % m
        x, y = root
        l = t * (3 * x * x - 139) * pow(3 * a * y * y + 2 * b * y + c, -1, m) % m
        X = x - ((3 * a * y + b) * l * l - 3 * t * x) * pow(a * l**3 - t, -1, m)
        return X % m, (y + l * (X - x)) % m

    x, y = point(s)
    u, v = point(s + p)
    assert (x - u) % p == (y - v) % p == 0
    return x % p, y % p, (u - x) // p % p, (v - y) // p % p


def audit(p, i):
    g = models(p)[0][i]
    freq = [0] * p
    for x in range(p):
        freq[cubic(g, x) % p] += 1
    crit = [
        cubic(g, x) % p
        for x in range(p)
        if (g[1] + 2 * g[2] * x + 3 * g[3] * x * x) % p == 0
    ]
    assert len(crit) == 2 - i
    for s, n, root in ROWS[p, i]:
        assert 0 < s < p and all(
            (4 * 139**3 - 27 * (634 + h * pow(s * s, -1, p)) ** 2) % p for h in crit
        )
        assert n == sum(freq[F(x) * s * s % p] for x in range(p)) + (
            1 if i else sum((x**3 - s * s) % p == 0 for x in range(p))
        )
        assert gcd(n, (8539 if p == 61 else lcm(*range(1, 78))) * p) == 1
        if root:
            assert F(root[0]) % p == cubic(g, root[1]) % p == 0
        orbit = coord(p, i, s, root)
        assert len(set(orbit)) == len(orbit) == n
        x, y, u, v = tangent(p, i, s, root)
        assert (x, y, 1) == orbit[-1] and u * v * F(x) % p
        if s != 23:
            assert n % 2
        print(p, i, s, n, orbit[0], x, y, u, v)


def table(p, g, tw, n, full):
    """Generate the cyclic part, then add an independent root on the good curve."""
    d, c, b, a = g
    points = {}
    for x in range(p):
        h = cubic(g, x) % p
        if h == 0 or pow(h * tw, p // 2, p) != 1:
            continue
        X = x
        Y = 1
        coord = []
        for j in range(1, n):
            coord.append(X)
            if (X, Y) == (x, p - 1):
                break
            m = (
                (3 * x * x + 2 * b * x + c) * pow(2 * h, -1, p)
                if j == 1
                else (Y - 1) * pow(X - x, -1, p)
            )
            X = (h * m * m - b - X - x) % p
            Y = (m * (x - X) - 1) % p
        if len(coord) == n - 1 and (X, Y) == (x, p - 1):
            break
    else:
        raise ValueError((p, g, tw, n))
    for j, u in enumerate([None] + coord):
        if u in points:
            continue
        points[u] = (j, 0)
    assert len(coord) == n - 1 and (X, Y) == (x, p - 1)
    assert len(points) == n // 2 + 1
    if full:
        L = next(x for x in range(p) if cubic(g, x) % p == 0 and x not in points)
        for u, (j, _) in list(points.items()):
            v = (
                L
                if u is None
                else (L + (3 * L * L + 2 * b * L + c) * pow(u - L, -1, p)) % p
            )
            assert v not in points
            points[v] = (j, 1)
    assert len(points) == (n + 2) // 2 if not full else len(points) == n + 2
    expected = {None} | {
        x
        for x in range(p)
        if pow(tw * cubic(g, x), p // 2, p) != p - 1
        and (full or (3 * x * x + 2 * b * x + c) % p or cubic(g, x) % p)
    }
    assert set(points) == expected
    return points


def check(p):
    gs, r = models(p)
    assert pow(-101, p // 2, p) == pow(gs[1][2], p // 2, p) == p - 1
    assert sum(cubic(gs[1], y) % p == 0 for y in range(p)) == 2
    assert p != 61 or pow(139 * pow(3, -1, p), p // 2, p) == p - 1
    y0 = next(y for y in range(p) if cubic(gs[1], y) % p == 0)
    nE = [p + 1 - (32 if p == 61 else 4304), 32 if p == 61 else 4304]
    E = [table(p, (-634, -139, 0, 1), t, n, True) for t, n in zip([1, -101], nE)]
    A = [table(p, gs[0], t, p + (1 if t == 1 else -1), False) for t in (1, -101)]
    for i in [0, 1]:
        P = gs[i]
        audit(p, i)
        vals = {}
        for y in range(p):
            vals.setdefault(cubic(P, y) % p, []).append(y)
        for t in (0, 1):
            n, m = nE[t], p + 1 - 2 * t
            # Cyclic-coordinate gcd and independent bit. For comp. 2 use the
            # abscissa after adding the chosen close root.
            target = {
                (g, b, h)
                for g in range(1, n + 1)
                if n % g == 0
                for b in (0, 1)
                for h in range(1, m + 1)
                if m % h == 0
            }
            if p == 61 and t:
                target = {z for z in target if z[0] < 16 or z[1] == 0}
            avoid = 2 * 3 * 5 * 31 * 61 if p == 8689 else (2 if not t else 1)
            need = len(target)
            for s, _, _ in ROWS[p, i]:
                sources = set()
                for x, (j, b) in E[t].items():
                    if x is None or F(x) % p == 0:
                        continue
                    for y in vals.get(s * s * F(x) % p, []):
                        u = (
                            y
                            if not i
                            else (-r + (2 * P[2] * y0 + P[1]) * pow(y - y0, -1, p)) % p
                        )
                        sources.add((gcd(j, n), b, gcd(A[t][u][0], m)))
                for g, b, h in sources:
                    target = {
                        (G, B, H)
                        for G, B, H in target
                        if not (
                            reachable(n, g, b, G, B, avoid)
                            and reachable(m, h, i, H, i, avoid)
                        )
                    }
                if not target:
                    break
            assert not target, sorted(target)[:6]
            if p == 61 and t == 0:
                assert s == 11
            print(p, i, t, need, "residue types reached")


def reachable(n, g, b, G, B, avoid):
    """Solve a scalar congruence, including parity of its action on the bit."""
    if G % g or gcd(G // g, gcd(n // g, avoid)) != 1:
        return False
    if not b:
        return B == 0
    if (n // g) % 2 == 0:
        return B == (G // g) % 2
    return B == 1 or avoid % 2 != 0


if __name__ == "__main__":
    for p in (61, 8689):
        check(p)
