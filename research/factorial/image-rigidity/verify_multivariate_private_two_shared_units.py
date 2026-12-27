"""Rigorous disk certificates for MULTIVARIATE_PRIVATE_TWO_SHARED_UNITS.md."""

from argparse import ArgumentParser
from functools import lru_cache
from itertools import pairwise
from math import comb, factorial
from multiprocessing import Pool

from flint import arb, arb_mat, arb_poly, ctx, fmpq, fmpq_poly

FIRST = 512
BINS = 256
DEG = 72
CAP = 10


def data(h, k, e):
    scalar = type(e)
    if k:
        H = scalar(h)
        K = scalar(k)
        i, j = h, k
        a, b = H + 1 + 2 * e, K + 1 + 2 * e
        m = (H + 1) * (K + 1)
    else:
        H = K = scalar(h) / 2
        i, j = (h + 1) // 2, h // 2
        a, b = H + 1 + 3 * e / 2, K + 1 + 2 * e
        m = (H + 1 - e / 2) * (K + 1)
    return i, j, a, b, m, (H + 1) * (K + 1)


def opposite(h, k, e):
    scalar = type(e)
    poly = arb_poly if scalar is arb else fmpq_poly
    i, j, A, B, M, _ = data(h, k, e)
    s = poly([0, 1 / M])
    L = 1 + e
    out = []
    for t in (1, 0):
        p = poly()
        d = poly([1 - t])
        for f, g in [(A + l * e, B + j * e) for l in reversed(range(i))] + [
            (B + l * e, A) for l in reversed(range(j))
        ]:
            d = (L * p + f * s * (d - g * (p - t))) * (f / (f - L))
            p += d * (1 / f)
        out.append(p)
    return (out[1], 1 - out[0])


def aligned(h, k, e):
    scalar = type(e)
    poly = arb_poly if scalar is arb else fmpq_poly
    i, j, A, B, _, M = data(h, k, e)
    w = poly([0, M])
    L = 1 + e
    out = []
    for g, o in [(0, 0), (1, 0), (0, 1)]:
        p = poly([L * g + o])
        r = poly()
        s = -w * L
        for a, b in [(B + l * e, A) for l in range(j)] + [
            (A + l * e, B + j * e) for l in range(i)
        ]:
            r1 = r - s * (1 / a)
            p, r, s, o = (
                p - r * (1 / a),
                r1,
                b * r1 - w * (p - o) * (1 / a),
                o * (1 - L / a),
            )
        out.append(p)
    a = out[0]
    b = out[1] - a
    return (a - b * (scalar(1) / 6), b, out[2] - a)


@lru_cache(None)
def tables(m, n):
    R = arb_mat(
        [[arb(comb(i, j)) / comb(m, j) for j in range(m + 1)] for i in range(m + 1)]
    )
    P = [arb_poly([1]), arb_poly([-2, 4])]
    for j in range(2, n + 1):
        P.append(P[1] * P[j - 1] - P[j - 2])
    A = arb_mat(
        [
            [
                sum(arb(comb(i, j)) * p[j] / comb(n, j) for j in range(p.length()))
                for p in P
            ]
            for i in range(n + 1)
        ]
    )
    return R, A.transpose()


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def norm(p):
    return sum(abs(x) for x in p.coeffs())


def weight(p):
    return sum((1 + i) * abs(x) for i, x in enumerate(p.coeffs()))


def polar(y, z, err):
    # Bernstein in radius and (1+cos theta)/2 for Im(y conj(z)) / Im(v).
    m, n = 2 * CAP + 2, CAP
    R, A = tables(m, n)
    q = arb_mat(m + 1, n + 1)
    t = err * (err + weight(y) + weight(z))
    t += norm(y.derivative().right_shift(CAP)) * norm(z) + norm(
        z.derivative().right_shift(CAP)
    ) * norm(y)
    for j in range(1, CAP + 1):
        for k in range(j):
            q[j + k - 1, j - k - 1] = y[j] * z[k] - y[k] * z[j]
    return all(a > t for a in (R * q * A).entries())


def finite(K, e, d=DEG):
    scalar = type(e)
    poly = arb_poly if scalar is arb else fmpq_poly
    # One shared height is 1. Preserve only coefficients through d.
    L = 1 + e
    A = 2 * L
    B = K + 1 + 2 * e
    M = 2 * (K + 1)
    v = poly([0, 1])
    oa = []
    for c in [1, 0]:
        pi = scalar(1)
        P = v * ((B + K * e) / (K + 1) if c else scalar(1))
        Q = poly([2 * L * c])
        for i in range(K):
            b = B + (K - 1 - i) * e
            pi *= 1 - L / b
            R = Q.left_shift(1).truncate(d + 1)
            P += R * (scalar(1) / M)
            Q = 2 * L * pi * c - L * P + R * ((b - L) / M)
        oa.append(P)
    opp = [oa[1], pi - oa[0]]
    ali = []
    for col in range(3):
        P = poly([[-L / 6, L, scalar(1)][col]])
        X = P - (v * (scalar(K + 1) / B) if col == 0 else poly())
        pi = scalar(1)
        prev = P
        for i in range(1, K):
            b = B + i * e
            f = A / b
            X, P, prev = (
                X
                - (prev - (pi if col == 2 else 0)).left_shift(1).truncate(d + 1)
                * (M / (A * b * (b - e))),
                (1 - f) * P + f * X,
                P,
            )
            pi *= 1 - L / (b - e)
        ali.append(X)
    return opp, ali


def bounds(e, n=FIRST, m=BINS, d=DEG):
    # All K >= n, closed cells in i/K.
    t = arb(1, 1) / (2 * n)
    h = arb(1) / m
    L = 1 + e
    J = arb(0)
    pi = [arb(1)]
    gamma = [arb(1)]
    sigma = [arb(1)]
    alpha = []
    beta = []
    u = []
    for j in range(m):
        r = arb(2 * j + 1, 1) / (2 * m)
        x = (r - 2 * t).max(0).union(r)
        b = 1 + t * (1 + 2 * e) + e * x
        c = 1 + (1 + e) * t + e * (1 - x)
        alpha.append((c - L * t) / (2 * (1 + t)))
        beta.append((1 + t) / (L * b * (b + e * t)))
        u.append(2 * L / (b + e * t))
        for col, b0, f in [(pi, c, L), (gamma, b, L), (sigma, b + e * t, 2 * L)]:
            col.append(col[-1] * ((-f / (b0 - f * t)).union(-f / b0) * h).exp())

    # Enclose the products at grid times via the interpolated logarithm.
    def grid(v):
        return [a.union(b) for a, b in pairwise(v)]

    gpi = grid(pi)
    gga = grid(gamma)
    gs = grid(sigma)

    def prev(v, j):
        return v[j] if j == 0 else v[j].union(v[j - 1])

    def integrate(base, row):
        z = [base]
        for x in row:
            z.append(z[-1] + x * h)
        return z[-1], grid(z)

    # Backwards from the upper zero.
    opp = []
    for c in (1, 0):
        R = [J] * m
        V = []
        for k in range(d + 1):
            endpoint, P = integrate(
                (L + e * t / (1 + t) if c else arb(1)) if k == 1 else J,
                [q / (2 * (1 + t)) for q in R],
            )
            V.append(endpoint)
            S = []
            for j in range(m):
                q = (
                    (2 * L * prev(gpi, j) * c if k == 0 else J)
                    - L * prev(P, j)
                    + alpha[j] * prev(R, j)
                )
                if j == 0 and k > 0:
                    q = q.union(0)
                S.append(q)
            R = S
        opp.append(arb_poly(V))
    # U, D
    opp = [opp[1], pi[-1] - opp[0]]
    # Forwards from the lower zero.
    ali = []
    for col in range(3):
        P = [J] * m
        V = []
        for k in range(d + 1):
            if k == 0:
                q = [-L / 6, L, arb(1)][col]
                P = [q] * m
                V.append(q)
                continue
            base = -(1 + t) / (1 + t + 2 * t * e) if k == 1 and col == 0 else J
            _, X = integrate(
                base,
                [
                    -beta[j]
                    * (prev(P, j) - (prev(gga, j) if col == 2 and k == 1 else J))
                    for j in range(m)
                ],
            )
            V.append(X[-1])
            _, Y = integrate(
                J,
                [
                    u[j] * prev(X, j) / gs[j].union(sigma[min(j + 2, m)])
                    for j in range(m)
                ],
            )
            P = [gs[j] * Y[j] for j in range(m)]
        ali.append(arb_poly(V))
    return opp, ali


def outer(u, d, err):
    # On 1/2 <= |v| <= 1, use the lower bound on |D| at the two endpoints.
    r = norm(d.right_shift(2))
    l = min(
        (abs(d[1]) * x - abs(d[0]) - r * x**2 - err).lower()
        for x in (arb(1) / 2, arb(1))
    )
    a = norm(u.derivative()) + err
    b = norm(d.derivative()) + err
    return l > 0 and 13 * (a * l + b * (norm(u) + err)) < 10 * (FIRST + 1) * l * l


def certify(o, a, long, label):
    u, d = o
    y, b, c = a
    err = arb(1) / 10**6
    v = arb_poly([0, 1])
    if long:
        require(outer(u, d, err), ("outer", label))
        u, d = u(v * arb("0.5")), d(v * arb("0.5"))
    for i, (p, q) in enumerate([(u, d), (c, b), (c, y), (y, v * c)]):
        require(polar(p, q, err), (label, i))


def exact_checks():
    """Supplementary checks against the unstripped factorial polynomials."""
    V = fmpq_poly([0, 1])
    count = 0
    cases = [
        (1, 2),
        (1, 3),
        (1, 13),
        (1, 59),
        (2, 2),
        (2, 3),
        (2, 4),
        (3, 0),
        (4, 0),
        (5, 0),
    ]
    for h, k in cases:
        for n in (2, 3, 7, 14, 17):
            N = n + 1
            e = fmpq(1, n)
            i, j, A, B, M, T = data(h, k, e)
            L = 1 + e
            o = opposite(h, k, e)
            aa = aligned(h, k, e)
            factors = [A + l * e for l in range(i)] + [B + l * e for l in range(j)]
            chi = fmpq(1)
            for f in factors:
                chi *= 1 - L / f
            oppscale = chi / (1 - L / A)
            if h == 1:
                (u, d), other = finite(k, e)
                require(
                    u == o[0] * (k + 1) * oppscale
                    and d == o[1] * oppscale
                    and other == list(aa),
                    ("specialization", h, k, n),
                )
            for same in (False, True):
                arg = 1 / ((n**3 * T if same else n * M) * (1 if k else 4))
                polys = []
                for m in (n, N):
                    row = []
                    for r in range(m + 1):
                        main = (
                            factorial(m * h + r) * factorial(m * k + r)
                            if k
                            else factorial(m * h + 2 * r)
                        )
                        row.append(
                            comb(m, r) * main * factorial(r if same else m - r) * arg**r
                        )
                    polys.append(
                        fmpq_poly([c / row[0] for c in (row[::-1] if same else row)])
                    )
                P, Q = polys
                if same:
                    y, b, c = aa
                    p = n * P - V * P.derivative()
                    s = n * p - V * p.derivative()
                    diff = (
                        y * p
                        + b * (e * (s + (n * (A + B) - 2 * N) * p) + p * fmpq(1, 6))
                        + c * (n * T) * V**N
                        - n * T * chi * Q
                    )
                    rem = diff % P
                else:
                    u, d = o
                    r = e * (N * Q - V * Q.derivative())
                    rem = (u * r - d * Q[N] * V**N - P * (1 / chi)) % Q
                require(
                    not rem and P.gcd(Q).degree() == 0, ("factorial", h, k, n, same)
                )
                count += 1
    return count


def pieces(n):
    for i in range(n):
        yield arb(2 * i + 1, 1) / (28 * n)


def run(args):
    i, bits = args
    ctx.prec = bits
    if i == 0:
        for h, k in [(2, 2), (2, 3), (2, 4), (3, 0), (4, 0), (5, 0)]:
            for e in pieces(128):
                certify(opposite(h, k, e), aligned(h, k, e), False, (h, k, e))
    elif i == FIRST:
        for e in pieces(32):
            certify(*bounds(e), True, ("long", e))
    else:
        for e in pieces(12):
            certify(*finite(i, e), False, (i, e))
    return i


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--bits", type=int, default=128)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    require(1000 * (DEG + 3) * 2 ** (DEG + 1) * 10**6 < 3 ** (DEG + 1), "tails")
    require(FIRST == 512 and 2 * BINS <= FIRST, "mesh")
    print(exact_checks(), "exact comparisons", flush=True)
    tasks = [0, FIRST] + list(range(2, FIRST))
    with Pool(args.jobs) as pool:
        for j, i in enumerate(pool.imap(run, [(i, args.bits) for i in tasks])):
            if i in (0, FIRST) or j % 100 == 0:
                print("verified", i, flush=True)
    print("PASS for both orientations")
