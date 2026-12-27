"""Rigorous disk test for MULTIVARIATE_MIXED_GAMMA_DUAL.md (python-flint 0.9)."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from math import comb, factorial
from multiprocessing import Pool

from flint import arb, arb_mat, arb_poly, ctx, fmpq, fmpq_poly

LAST = 64
NODES = 84
KEEP = 12
DEG = 8
CASES = [(0, 1), (1, 1), (1, 2), (2, 2), (2, 3)] + [(h, 0) for h in range(1, 6)]


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def initial(h, k, t, e):
    field, poly = (arb, arb_poly) if isinstance(t, arb) else (fmpq, fmpq_poly)
    if k == 0:  # gap two
        H = K = field(h) / 2
        i, j = (h + 1) // 2, h // 2
        A, B = H + 1 + 3 * e / 2, K + 1 + 2 * e
    else:
        H, K = field(h), field(k)
        i, j = h, k
        A, B = H + 1 + 2 * e, K + 1 + 2 * e
    L = 1 + e
    U = 1 + e * t
    v = (H + 1) / (1 + t)
    M = (K + 1) * (H.max(v) if field is arb else max(H, v))
    X = poly([0, M])
    x, y, z = -t * t * X * L, t * t * X - t * (A + B - e) - U, poly([t])
    # Alternating pairs contribute one exact factor of the disk variable each.
    for first in (
        [True, False] * min(i, j) + [True] * max(i - j, 0) + [False] * max(j - i, 0)
    ):
        a, b = (A, B) if first else (B, A)
        g = x + a * (y + a * z)
        x, y, z = (
            X * ((t * (a - L) + U) * x + U * L * (y + a * z)),
            (t * X - b) * g - X * (t * a + U) * (a - L) * z,
            g,
        )
        if first:
            A += e
        else:
            B += e
    return tuple(poly(p.coeffs()[min(i, j) :]) for p in (x, y, z)), X, A, B, L


def newton(h, k, t, e, N):
    """Return the partial sum and its last three summands, newest first."""
    d, X, A, B, L = initial(h, k, t, e)
    s = d
    S = A + B
    W = L * X
    T = S - t * X
    p = q = (type(X)(),) * 3
    for j in range(N):
        f = 1 - j * t
        u = 1 + (j + 1) * e * t
        v = u - e * t
        al = (1 - (j - 1) * t) * e if j else type(e)(0)
        be = (1 - (j - 2) * t) * al * e if j >= 2 else type(e)(0)
        x, y, z = d
        x1, y1, z1 = [u * r + al * r1 for r, r1 in zip(d, p)]
        z2 = u * z1 + al * v * p[2] + be * q[2]
        c = f / ((j + 1) * u**2)
        a = (u + v) * j * e
        b = al * (j - 1) * e
        xd = (
            S * x1 + t * (A * B * x + W * (y1 - t * x)) - W * z2 - a * x - b * p[0]
        ) * c
        yd = (-t * T * x - x1 + T * y1 + A * B * z1 + X * z2 - a * y - b * p[1]) * c
        zd = (t * x - y1 - a * z - b * p[2]) * c
        q, p, d = p, d, (xd, yd, zd)
        s = tuple(r + h1 for r, h1 in zip(s, d))
    return s, (d, p, q)


def majorants():
    # Rational bounds in the complex ellipses and on the positive real tail.
    b = [0, 0, Fraction(1)]
    for j in range(LAST):
        b.append(
            Fraction(7, 4000 * (j + 1))
            * ((22000 + 270 * j) * b[-1] + (4000 + 22 * j) * b[-2] + 100 * b[-3])
        )
    require(sum(b) < 10**24, "ellipse")
    require(
        71 * 4 * (1 + 2 * NODES) * 10**39 * 10**5 * 4 < 3 * 4**NODES, "Chebyshev error"
    )
    j = LAST
    lhs = 4 * (22000 + 160 * j) + 6 * (1600 + 6 * j) + 9 * 16
    require(
        3 * lhs < 8000 * (j + 1) and 3 * (4 * 160 + 6 * 6) < 8000, "tail contraction"
    )


def check_tail(h, k):
    # weighted coefficient l1 error beyond LAST
    b = arb(0)
    for i in range(4):
        for j in range(4):
            _, last = newton(
                h, k, arb(2 * i + 1, 1) / (8 * LAST), arb(2 * j + 1, 1) / (8 * 14), LAST
            )
            for d in last:
                for scale, r in zip((1, 1, 5), d):
                    b = b.max(scale * sum(abs(v) for v in r.coeffs()))
    return b * 148


@lru_cache(None)
def cheb(j):
    if j == 0:
        return arb_poly([1])
    if j == 1:
        return arb_poly([-2, 4])
    return arb_poly([-2, 4]) * cheb(j - 1) - cheb(j - 2)


@lru_cache(None)
def tables(m, n):
    R = arb_mat(
        [[arb(comb(i, j)) / comb(m, j) for j in range(m + 1)] for i in range(m + 1)]
    )
    P = [cheb(j) for j in range(n + 1)]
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


def polar(row, err):
    # Bernstein bounds on radius and (1+cos(arg))/2, with a weighted l1 error.
    m, n = 24, 7
    y, z = row[: KEEP + 1], row[KEEP + 1 :]
    q = arb_mat(m + 1, n + 1)
    t = err * (err + sum((j + 1) * (abs(y[j]) + abs(z[j])) for j in range(KEEP + 1)))
    for j in range(1, KEEP + 1):
        for k in range(j):
            v = y[j] * z[k] - y[k] * z[j]
            if j <= DEG:
                q[j + k - 1, j - k - 1] = v
            else:
                t += (j - k) * abs(v)
    R, A = tables(m, n)
    C = R * q * A
    return all(v > t for v in C.entries())


@lru_cache(None)
def nodes():
    return [arb(2 * j + 1) / (2 * NODES) for j in range(NODES)]


@lru_cache(None)
def transform():
    return arb_mat(
        [
            [(1 if k == 0 else 2) * (w * k).cos_pi() / NODES for w in nodes()]
            for k in range(NODES)
        ]
    )


@lru_cache(None)
def weights(size):
    return arb_mat(
        [
            [(arb(2 * i + 1, 1) * k / (2 * size)).cos_pi() for k in range(NODES)]
            for i in range(size)
        ]
    )


def rearrange(data, rows):
    # m x (n*c) to n x (m*c)
    c = 2 * (KEEP + 1)
    m = data.nrows()
    return arb_mat(
        rows,
        m * c,
        [data[i, j * c + l] for j in range(rows) for i in range(m) for l in range(c)],
    )


def verify(h, k, J, b):
    """J=0 selects all J >= LAST on the reciprocal-height interval."""
    long = J == 0
    ts = [(1 + w.cos_pi()) / (2 * LAST) for w in nodes()] if long else [arb(1) / J]
    es = [(1 + w.cos_pi()) / 28 for w in nodes()]
    tail = arb(0)
    raw = []
    for e in es:
        line = []
        for t in ts:
            (_, y, z), _ = newton(h, k, t, e, J or LAST)
            for r in (y, z):
                line.extend(r[i] for i in range(KEEP + 1))
                tail = tail.max(
                    sum((i + 1) * abs(r[i]) for i in range(KEEP + 1, r.length()))
                )
        raw.append(line)
    err = arb(1) / 10**5 + (2 * NODES if long else 13) * tail + (b if long else 0)
    B = transform() * arb_mat(raw)
    if long:
        B = transform() * rearrange(B, NODES)
    for size in [4, 8, 16, 32, 64, 128, 256]:
        values = weights(size) * B
        if long:
            values = weights(size) * rearrange(values, NODES)
        if not long and all(polar(row, err) for row in values.table()):
            return size
        if long:
            c = 2 * (KEEP + 1)
            if all(
                polar(row[j * c : j * c + c], err)
                for row in values.table()
                for j in range(size)
            ):
                return size
    raise ArithmeticError((h, k, J, err))


def direct_checks():
    """Supplementary exact tests using the unnormalized factorial polynomials."""
    count = 0
    for h, k in CASES:
        for n in (2, 5, 14, 17):
            for J in (1, 2, 7, 21):
                H, K = (fmpq(h), fmpq(k)) if k else (fmpq(h, 2), fmpq(h, 2))
                t, e = fmpq(1, J), fmpq(1, n)
                M = (K + 1) * max(H, (H + 1) / (1 + t))
                (x, y, z), _ = newton(h, k, t, e, J)
                scale = fmpq(J, n) / M / (1 if k else 4)

                def direct(m, h=h, k=k, J=J, scale=scale):
                    return fmpq_poly(
                        [
                            comb(m, r)
                            * factorial(m * J + r)
                            * scale ** (m - r)
                            * (
                                factorial(m * h + (m - r)) * factorial(m * k + (m - r))
                                if k
                                else factorial(m * h + 2 * (m - r))
                            )
                            for r in range(m + 1)
                        ]
                    )

                P, Q = direct(n), direct(n + 1)
                R = fmpq_poly([0, 1]) * Q.derivative() * e
                S = fmpq_poly([0, 1]) * R.derivative() * e
                require(
                    not (x * Q + y * R + z * S) % P and P.gcd(Q).degree() == 0,
                    (h, k, J, n),
                )
                count += 1
    return count


def run(args):
    h, k, bits = args
    ctx.prec = bits
    b = check_tail(h, k)
    sizes = [verify(h, k, J, b) for J in range(1, LAST)]
    long = verify(h, k, 0, b)
    return h, k, max(sizes), long


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--bits", type=int, default=128)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    majorants()
    print(direct_checks(), "exact checks", flush=True)
    print("H K (K=0 marks gap two) | max short grid | long grid", flush=True)
    with Pool(args.jobs) as pool:
        for row in pool.imap(run, [(h, k, args.bits) for h, k in CASES]):
            print(*row, flush=True)
    print("PASS")
