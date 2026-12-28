"""Isolate permutations on the Kummer core at five primes. Python 3, no dependencies."""

from math import gcd, isqrt
from itertools import product
from fractions import Fraction

if not __debug__:
    raise RuntimeError("Enable assertions")

# E+, E-, A+, A-, degree after dividing by the sign, intersecting scalars,
# successive scalars preserving the component of the translated directions.
DATA = {
    19: ((13, 27, 17, 23), 200, (2, 1), [(1, 16), (1, 20), (2, 1)]),
    53: ((67, 41, 43, 65), 1359, (1, 6), [(1, 6), (1, 7), (1, 8), (2, 1)]),
    59: ((71, 49, 55, 65), 1742, (1, 4), [(1, 4), (1, 6), (1, 8), (2, 1)]),
    227: ((245, 211, 253, 203), 26090, (1, 6), [(1, 6), (1, 8), (1, 9), (2, 1)]),
    503: ((501, 507, 497, 511), 126766, (1, 5), [(1, 2), (1, 5), (2, 1)]),
}


def F(x):
    return x**3 - 139 * x - 634


class Nonunit(Exception):
    pass


def ring(prime, depth=1):
    """Translation by the three matched pairs minus a line, in the cubic ring."""
    p = prime**depth
    c = -19321 * pow(2536, -1, p) % p
    a = -139 % p
    b = -634 % p
    offset = 5 * pow(12, -1, p) % p
    f = (-14279023 * pow(2, -1, p) - 3 * offset**2) % p
    g = (
        -1122817707359 * pow(4, -1, p)
        + 14279023 * pow(2, -1, p) * offset
        + 2 * offset**3
    ) % p

    def mul(x, y):
        i, j, k = x
        u, v, w = y
        r = j * w + k * v
        s = k * w
        return (
            (i * u - b * r) % p,
            (i * v + j * u - a * r - b * s) % p,
            (i * w + j * v + k * u - a * s) % p,
        )

    class K:
        def __init__(self, x):
            self.v = x if type(x) == tuple else (x % p, 0, 0)

        def __add__(x, y):
            return K(
                tuple(
                    (i + j) % p
                    for i, j in zip(x.v, y.v if isinstance(y, K) else (y, 0, 0))
                )
            )

        __radd__ = __add__

        def __neg__(x):
            return K(tuple(-i % p for i in x.v))

        def __sub__(x, y):
            return x + -y

        def __rsub__(x, y):
            return -x + y

        def __mul__(x, y):
            return K(
                mul(x.v, y.v) if isinstance(y, K) else tuple(i * y % p for i in x.v)
            )

        __rmul__ = __mul__

        def __pow__(x, n):
            if n < 0:
                assert n == -1
                if not any(i % prime for i in x.v):
                    raise Nonunit
                n = (prime**3 - 1) * prime ** (depth - 1) - 1
            z = (1, 0, 0)
            u = x.v
            while n:
                if n % 2:
                    z = mul(z, u)
                u = mul(u, u)
                n //= 2
            return K(z)

        def __truediv__(x, y):
            return x * y ** (-1)

        def __rtruediv__(x, y):
            return y * x ** (-1)

        def __int__(x):
            assert x.v[1:] == (0, 0)
            return x.v[0]

    alpha = K((0, 1, 0))
    beta = 634 * F(c) / (alpha - c) + 75313433 * pow(10144, -1, p) + offset
    assert not any((beta**3 + f * beta + g).v)

    # The first chord joins the other two matches. The second joins
    # (alpha,beta) to the input. Take the third point of the residual chord.
    def translate(s):
        if isinstance(s, int):
            z = pow(s, -2, p)
            t = z**3 % p
        else:
            X, Y = s
            t = (Y**3 + f * Y + g) * pow(F(X), -1, p) % p
        m = 634 * (alpha - c)
        h = (m * alpha - beta) * pow(2, -1, p)
        u = -3 * m * m * h / (m**3 - t) + alpha
        v = m * u + h
        if isinstance(s, int):
            h = beta - z * alpha
            x = -(3 * h * h * z + f * z - a * t) / (3 * h * z * z) - alpha
            y = z * x + h
        else:
            m = (beta - Y) / (alpha - X)
            h = Y - m * X
            x = -3 * m * m * h / (m**3 - t) - alpha - X
            y = m * x + h
        m = (y - v) / (x - u)
        h = v - m * u
        if not any((m**3 - t).v):
            return (None, int(m))
        X = -3 * m * m * h / (m**3 - t) - x - u
        V = m * X + h
        X, V = int(X), int(V)
        assert (V**3 + f * V + g - t * F(X)) % p == 0
        return X, V

    return a, b, f, g, translate


def coordinates(p, a, b, ns):
    """Check both cyclic groups and tabulate abscissae of unit multiples."""
    data = {}
    for n, sign in zip(ns, [1, p - 1]):
        points = {x for x in range(p) if pow(x**3 + a * x + b, p // 2, p) == sign}
        assert 2 * len(points) + 1 == n
        for x in sorted(points):
            h = (x**3 + a * x + b) % p
            # On h*y^2=x^3+a*x+b, start at (x,1).
            X = x
            Y = 1
            row = [None]
            while len(row) <= n:
                row.append(X)
                if (X, Y) == (x, p - 1):
                    break
                m = (
                    (3 * x * x + a) * pow(2 * h, -1, p)
                    if len(row) == 2
                    else (Y - 1) * pow(X - x, -1, p)
                )
                X = (h * m * m - X - x) % p
                Y = (m * (x - X) - 1) % p
            if len(row) == n:
                break
        assert len(row) == n and (X, Y) == (x, p - 1)
        assert set(row[1:]) == points
        for j, u in enumerate(row[1:], 1):
            assert row[-j] == u
            data[u] = (sign, n // gcd(j, n), j, row)
    assert len(data) == p
    return data


def check(p):
    orders, size, one, gens = DATA[p]
    assert p > 3 and all(p % q for q in range(2, isqrt(p) + 1))
    assert (431 * 530029 * 634) % p
    assert all(n % 2 and all(n % q for q in DATA) for n in orders)
    assert all(F(x) % p for x in range(p))
    a, b, c, d, T = ring(p)
    assert a * b * c * d % p
    # Critical values have mean b or d, and squared deviations -4a^3/27, -4c^3/27.
    for t in range(1, p):
        assert (
            (d - t * t * b) ** 2 * 27 + 4 * c**3 + 4 * t**4 * a**3
        ) ** 2 % p != 64 * c**3 * t**4 * a**3 % p
    E = coordinates(p, a, b, orders[:2])
    A = coordinates(p, c, d, orders[2:])

    def act(i, j, t):
        assert (
            gcd(i, p * orders[0] * orders[1]) == gcd(j, p * orders[2] * orders[3]) == 1
        )
        x, v = t
        if x is None:
            return (None, v * i * i * pow(j, -2, p) % p)
        return tuple(
            B[u][3][k * B[u][2] % len(B[u][3])] for B, u, k in [(E, x, i), (A, v, j)]
        )

    D = {T(s) for s in range(1, (p + 1) // 2)}
    assert len(D) == (p - 1) // 2 and len(D & {act(*one, z) for z in D}) == 1
    # Enlarge a block only after an intersection forces its stability.
    seen = set(D)
    for k, (i, j) in enumerate(gens, 1):
        assert any(act(i, j, z) in seen for z in D)
        todo = list(seen)
        for z in todo:
            for m, n in gens[:k]:
                w = act(m, n, z)
                if w not in seen:
                    seen.add(w)
                    todo.append(w)

    def key(x, v):
        assert E[x][0] == A[v][0]
        return E[x][:2], A[v][:2]

    rows = {}
    for x, v in product(range(p), repeat=2):
        if E[x][0] == A[v][0]:
            rows.setdefault(key(x, v), []).append((x, v))
    assert sum(map(len, rows.values())) + len(D) == size
    types = {key(*t) for t in D if t[0] is not None}
    assert all(z in seen for h in types for z in rows[h])

    def connects(t):
        try:
            z = T(t)
        except Nonunit:
            return False
        return z in seen

    assert any(connects(z) for z in sorted(t for t in D if t[0] is not None))
    assert all(
        any(connects(z) for z in row) for h, row in rows.items() if h not in types
    )
    # A translated direction with both derivatives nonzero.
    lift = ring(p, 2)[-1]
    for s in range(1, p):
        if T(s)[0] is None:
            continue
        x, v = lift(s)
        u, w = lift(s + p)
        assert (x % p, v % p) == (u % p, w % p) == T(s)
        if u != x and v != w:
            break
    else:
        raise AssertionError("no transverse lift")
    print(
        p,
        size,
        len(seen),
        len(rows) - len(types),
        s,
        (u - x) // p % p,
        (w - v) // p % p,
    )


def entry_and_exit():
    # The seed file checks all coordinates by substitution and all old labels.
    from check_kummer_diagonal_431 import seeds

    chars = 19 * 53 * 59 * 227 * 503
    all_old = 61 * 8689 * 60 * 64 * 8772 * 8608 * 4 * 62 * 60 * 8690 * 8688
    assert gcd(chars, all_old) == 1
    assert all(
        gcd(8608 * 61 * 8689, n) == 1
        for orders, *_ in DATA.values()
        for n in orders[:2]
    )
    for line in seeds.splitlines():
        d, u, w, x, y, *_ = map(Fraction, line.split())
        assert gcd(int(d) * x.denominator * y.denominator, chars) == 1
        g = gcd(u.denominator * w.denominator, chars)
        assert g == (59 if d == -177661 else 1)
        if g == 59:
            assert u.denominator % 59 == 0 and x == Fraction(-135, 11)
            for p, (orders, *_) in DATA.items():
                a, b, *_ = ring(p)
                sign, order, *_ = coordinates(p, a, b, orders[:2])[
                    (-135 * pow(11, -1, p)) % p
                ]
                assert sign == pow(int(d), p // 2, p)
                assert order == {19: 27, 53: 41, 59: 49, 227: 211, 503: 501}[p]
    kills = {
        19: (13, 3, 17, 23),
        53: (67, 41, 43, 13),
        59: (71, 7, 11, 13),
        227: (5, 211, 23, 29),
        503: (167, 13, 71, 73),
    }
    for p, row in kills.items():
        for i, k in enumerate(row):
            assert (
                DATA[p][0][i] % k == 0
                and k > 1
                and all(k % r for r in range(2, isqrt(k) + 1))
            )
            assert gcd(k, chars * 61 * 8689 * (8608 if i < 2 else 173760)) == 1
    # 0..3 select a side and twist. 4 means no one-origin boundary.
    for pattern in product(range(5), repeat=5):
        labels = {p: i for p, i in zip(kills, pattern) if i < 4}
        while labels:
            blocked = {
                q
                for p, i in labels.items()
                for q, j in labels.items()
                if i // 2 != j // 2
                and DATA[q][0][2 * (i // 2) + j % 2] % kills[p][i] == 0
            }
            assert labels.keys() - blocked
            for q in labels.keys() - blocked:
                del labels[q]
    for p in (53, 227, 503):
        for i, k in enumerate(kills[p]):
            if p == 227 and i == 0:
                k = 7
            assert (
                DATA[p][0][i] % k == 0
                and gcd(
                    k,
                    61
                    * 8689
                    * (60 * 64 * 8772 * 8608 if i < 2 else 4 * 62 * 60 * 8690 * 8688),
                )
                == 1
            )
            assert all(
                gcd(k, n) == 1
                for q in (53, 227, 503)
                if q != p
                for n in DATA[q][0][2 * (i // 2) : 2 * (i // 2) + 2]
            )
    print("Entry, 3125 precedence patterns and three zero-region exits passed.")


if __name__ == "__main__":
    for p in DATA:
        check(p)
    entry_and_exit()
