"""Split periods and coefficient comparisons. CPython 3.12.3, standard library."""

from math import comb, factorial, gcd, isqrt

from check_maeda_twist_nonvanishing import Q, power_sums, sigma
from check_maeda_twist_three import (
    I,
    R,
    S,
    TRIANGLE,
    edges,
    hecke,
    phi,
    rank,
    require,
    transform,
)


def tangents():
    """Solve both forced systems over F_3 with common matrix and check all rows."""
    forms = [(a, b, (1 + b * b) * pow(a, -1, 27) % 27) for a in range(1, 27, 3) for b in range(27)]
    index = {q: i for i, q in enumerate(forms)}
    n = len(index)
    require(n == 243)

    def column(q):
        s = 1 if q[0] % 3 == 1 else -1
        return index[tuple(s * x % 27 for x in q)], s

    rows = []
    for t, terms in enumerate(([(I, 1), (S, 1)], TRIANGLE, [(I, 1), (R, -1)], hecke(2), hecke(7))):
        for q in forms:
            row = [0] * (n + 2)
            for g, w in terms:
                j, s = column(transform(q, g))
                row[j] += w * s
            if t >= 3:
                row[n + t - 3] = -phi(q[1])
            rows.append(row)
    anchor = transform((19, 19 * 14, -19), (1, 1, 0, 1))
    require(anchor == (19, 15, 19) and phi(15) == 2)
    require(rank(rows, n + 2) == n - 1)
    row = [0] * (n + 2)
    j, s = column(anchor)
    row[j] = s
    rows.append(row)

    pivots = {}
    for original in rows:
        row = [x % 3 for x in original]
        for j in range(n):
            t = row[j]
            if t:
                if j not in pivots:
                    pivots[j] = [(i, t * x % 3) for i, x in enumerate(row) if x]
                    break
                for i, x in pivots[j]:
                    row[i] = (row[i] - t * x) % 3
        else:
            require(not any(row))
    require(len(pivots) == n)
    cols = []
    for t in range(2):
        v = [0] * n + [-int(t == i) for i in range(2)]
        for j in reversed(range(n)):
            v[j] = -sum(v[i] * x for i, x in pivots[j] if i != j) % 3
        require(all(sum(a * b for a, b in zip(row, v)) % 3 == 0 for row in rows))
        cols.append(v)

    def value(q):
        j, s = column(q)
        return tuple(v[j] * s % 3 for v in cols)

    return value


def equivalent(q, r):
    # Return true only upon exhibiting a determinant-one substitution.
    a, b, c = q
    A, B, C = r
    for j in range(1001):
        m = 4 * a * A + (b * b - 4 * a * c) * j * j
        if m < 0 or isqrt(m) ** 2 != m:
            continue
        for z in {isqrt(m), -isqrt(m)}:
            i, e = divmod(z - b * j, 2 * a)
            x, f = divmod(i * B - b * i - 2 * c * j, 2 * A)
            y, g = divmod(j * B + 2 * a * i + b * j, 2 * A)
            if e or f or g or i * y - x * j != 1:
                continue
            require(
                a * i * i + b * i * j + c * j * j == A and a * x * x + b * x * y + c * y * y == C
            )
            require(2 * a * i * x + b * (i * y + x * j) + 2 * c * j * y == B)
            return True
    return False


def genus(q):
    a, _, c = q
    n = a if a % 5 else c
    require(n % 5)
    return 1 if n * n % 5 == 1 else -1


def cycles(value):
    # D, Pell u, second representative (a,B), two forced traces, h(-3D).
    for D, u, a, b, pair, h in (
        (13, 32, -2, 1, (1, 2), 4),
        (37, 1360, 2, -1, (2, 0), 8),
        (73, 19, 5, 5, (1, 0), 4),
        (85, 13936, 2, 1, (0, 2), 12),
        (97, 88, 5, 5, (1, 2), 4),
        (193, 31, 5, 5, (2, 2), 8),
    ):
        d = 5 * D
        reps = [(1, 1, (1 - d) // 4), (a, b, (b * b - d) // (4 * a))]
        require([genus(q) for q in reps] == [1, -1])
        for r in range(1, isqrt(d) // 2 + 1):
            for B in range(1 - r, r + 1):
                c, rem = divmod(B * B - d, 4 * r)
                if rem or gcd(r, B, c) > 1:
                    continue
                for s in (1, -1):
                    q = s * r, s * B, s * c
                    require(equivalent(q, reps[int(genus(q) < 0)]), D, q)
        t = isqrt(d * u * u + 4)
        require(
            t * t == d * u * u + 4
            and all(isqrt(d * i * i + 4) ** 2 != d * i * i + 4 for i in range(1, u))
        )
        scale = next(x for x in range(1, 27, 3) if (x * x * d + 4) % 27 == 0)
        total = [0, 0, 0]
        for q in reps:
            A, B, C = q
            require(B * B - 4 * A * C == d)
            for g in edges((t - B * u) // 2, A * u):
                z = transform((scale * A, 14 * scale * B, scale * C), g)
                for i, v in enumerate((*value(z), phi(z[1]))):
                    total[i] += genus(q) * v
        require(tuple(x % 3 for x in total) == (*pair, 0), D, total)
        require(-power_sums(-3 * D)[1] == 3 * D * h and h % 3 == pair[0], D)


def reference():
    for a, scale, c5, c13 in ((4, 240, 120, -1320), (8, 480, 360, 266760)):
        for D, c in ((5, c5), (13, c13)):
            u = sum(
                scale * sigma(r, a - 1) * (Q(x * x, 2) - Q(r, a))
                for x in range(-isqrt(D), isqrt(D) + 1)
                if (D - x * x) % 4 == 0
                for r in [(D - x * x) // 4]
            )
            require(u == c)
        require(c13 % c5 == 0 and c13 // c5 == (-11 if a == 4 else 741))


def symbol(d, n):
    # Kronecker symbols for d=13,37 via quadratic reciprocity
    a = pow(n, (d - 1) // 2, d)
    return -1 if a == d - 1 else a


def determinant(A):
    A = [row[:] for row in A]
    sign = prev = 1
    for i in range(len(A) - 1):
        p = next((j for j in range(i, len(A)) if A[j][i]), None)
        if p is None:
            return 0
        if p != i:
            A[i], A[p] = A[p], A[i]
            sign = -sign
        for j in range(i + 1, len(A)):
            for h in range(i + 1, len(A)):
                t = A[i][i] * A[j][h] - A[j][i] * A[i][h]
                A[j][h], r = divmod(t, prev)
                require(r == 0)
        prev = A[i][i]
    return sign * A[-1][-1]


def v3(n):
    require(n)
    s = 0
    while n % 3 == 0:
        s += 1
        n //= 3
    return s


def witness():
    k = 200
    w, d = k // 2, k // 12
    N = 37 * d * d // 4
    mats = {D: [] for D in (13, 37)}
    for r in range(1, d + 1):
        a = w - 2 * r
        # r! 2^r [G_a(4z),theta]_r, G_a=-B_a/(2a)+sum sigma_{a-1}
        B = [factorial(r) * 2**r * comb(a + r - 1, r)]
        for i in range(1, r + 1):
            # (-1)^i r! 2^r binom(a+r-1,r-i) binom(r-1/2,i)
            b = factorial(r) // factorial(i) * 2 ** (r - i) * comb(a + r - 1, r - i)
            for u in range(i):
                b *= 2 * r - 1 - 2 * u
            B.append((-1) ** i * b)
        sigma = [0] * (N + 1)
        for t in range(1, N + 1):
            c = t ** (a - 1)
            for j in range(t, N + 1, t):
                sigma[j] += c

        def coeff(n):
            # Only nonsquare n, so the G_a constant term never enters.
            require(isqrt(n) ** 2 != n)
            out = 0
            for v in range(-isqrt(n), isqrt(n) + 1):
                u = n - v * v
                if u % 4 == 0:
                    out += sigma[u // 4] * sum(
                        c * u**i * v ** (2 * (r - i)) for i, c in enumerate(B)
                    )
            return out

        for D, M in mats.items():
            C = [0] + [coeff(D * n * n) for n in range(1, d + 1)]
            M.append(
                [
                    sum(
                        symbol(D, b) * b ** (w - 1) * C[n // b]
                        for b in range(1, n + 1)
                        if n % b == 0
                    )
                    for n in range(1, d + 1)
                ]
            )
    U, V = mats[13], mats[37]
    # Leading and next coefficient in det(zU−V), by multilinearity in rows.
    leading = determinant(U)
    second = -sum(determinant(U[:j] + [V[j]] + U[j + 1 :]) for j in range(d))
    require((v3(leading), v3(second)) == (401, 399))


if __name__ == "__main__":
    cycles(tangents())
    reference()
    witness()
    print("M80 passed. Two normalized tangent solutions and six twisted traces.")
    print("Weight 12 and 20 brackets passed. Weight 200 determinant valuations 401, 399.")
