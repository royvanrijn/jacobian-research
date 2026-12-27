"""Rigorous edge certificates for LINKED_BETA_ALL_ORDERS.md.

The exact polynomial ring variables are (e, z) or (e, z, t), with
e = 1/n, z = X - l and t = 1/K. The edge variables are w = 14 e and v.
All inequalities must hold for the full balls. No floating-point cutoffs.
"""

from argparse import ArgumentParser
from functools import lru_cache
from math import comb, factorial
from multiprocessing import Pool

from flint import acb, acb_mat, arb, arb_mat, ctx, fmpz_mpoly_ctx

LAST = 64  # last Newton term
CAP = 38  # total degree retained in e,z
NODES = 64
I = acb(0, 1)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def direct(h, k):
    """Clear the denominators of the two shape transitions."""
    e, z = fmpz_mpoly_ctx.get(("e", "z")).gens()
    s = k + h
    l = ((h - 1) * s + 2 * h) * k // (s * s)
    x = z + l
    p, q = k + 0 * x, x
    for j in range(k):
        b = k + (j + 1) * e
        p, q = (
            k * (b * p + (1 + e) * q),
            x * b * p + (k * (b + h + 1 + 2 * e) - x * (b + h + e)) * q,
        )
    for i in range(h):
        a = h + (i + 1) * e
        b = k + (k + 1) * e
        p, q = (k * ((a + 1 + e) * p - (1 + e) * q), x * ((a + b) * q - b * p))
    return p, k ** (2 * k + h + 1) * (h + 1) ** h, l


def newton(h, m):
    """Numerators after j! times the first j denominator factors."""
    e, z, t = fmpz_mpoly_ctx.get(("e", "z", "t")).gens()
    x = z + h
    p, q = 1 + 0 * x, x * t
    prev_p = prev_q = 0
    u, v = p, q
    for j in range(m):
        y = 1 + e * (j + 1) * t
        b = j * (1 + e * j * t)
        f = 1 - j * t
        p, q, prev_p, prev_q = (
            f * ((1 + e) * q - e * j * p),
            f
            * (
                x * (y * p + e * (f + t) * b * prev_p)
                + (h + 1 + 2 * e - x * (y + (h + e) * t) - e * j) * q
                - e * x * (f + t) * b * prev_q
            ),
            p,
            q,
        )
        u, v = u * ((j + 1) * y) + p, v * ((j + 1) * y) + q
    for i in range(h):
        a = h + (i + 1) * e
        b = 1 + e + e * t
        u, v = (a + 1 + e) * u - (1 + e) * v, x * ((t * a + b) * v - b * u)
    return u, factorial(m) * (h + 1) ** h


def corner(h, t):
    s = 1 + h * t
    c = acb(((h - 1) * s + 2 * h * t) / s**2, 2 * (h * (s + t)).sqrt() / s**2)
    d = 2 * (1 - h * t) * (s + t) / (s * s * (s + 2 * t))
    return c, d


def shift(h, t):
    """A fixed displacement q for the whole interval of t."""
    s = 1 + h * t
    e = arb(1, 1) / 28
    alpha = (
        (1 - h * t)
        * ((s + 2 * t) * (3 * s + 4 * e * t) - s**2)
        / (s**2 * (s + 2 * e * t) * (s + 4 * e * t))
    )
    y = (
        2
        * ((1 - e) * (h + 2 * e) * (1 + 2 * e * t) * (s + t + 3 * e * t)).sqrt()
        / ((s + 4 * e * t) * ((s + 4 * e * t) ** 2 - (e * t) ** 2).sqrt())
    )
    beta = y * (
        -1 / (2 * (1 - e))
        + 1 / (h + 2 * e)
        + t / (1 + 2 * e * t)
        + 3 * t / (2 * (s + t + 3 * e * t))
        - 4 * t / (s + 4 * e * t)
        - t * (4 * (s + 4 * e * t) - e * t) / ((s + 4 * e * t) ** 2 - (e * t) ** 2)
    )
    q = acb(alpha.lower(), beta.upper()) / 14
    require(q.real > 0 and abs(q) < 1, "displacement")
    return q


def height(c, q):
    # The upper endpoint is used to cover the bottom edge even for q.imag>0.
    return c.imag + max(arb(0), q.imag.upper())


def powers(x, n):
    a = [arb(1)]
    for _ in range(n):
        a.append(a[-1] * x)
    return a


@lru_cache(None)
def bernstein(n):
    return acb_mat(
        [[arb(comb(i, j)) / comb(n, j) for j in range(n + 1)] for i in range(n + 1)]
    )


def edge(F, l, m, a, b, q):
    """Tensor Bernstein coefficients of Re F + Im F / 4 on X=a+b*v+q*w."""
    z = powers(a - l, m)
    M = acb_mat(
        [
            [comb(j, k) * z[j - k] if j >= k else 0 for k in range(m + 1)]
            for j in range(m + 1)
        ]
    )
    A = F * M  # row i, column j multiplies w^i (q*w+b*v)^j
    B = acb_mat(m + 1, m + 1)
    t = powers(q, m)
    u = powers(b, m)
    for d in range(m + 1):
        p = [A[d - j, j] for j in range(d + 1)]
        for k in range(d + 1):
            B[d - k, k] = u[k] * sum(
                comb(j, k) * t[j - k] * p[j] for j in range(k, d + 1)
            )
    T = bernstein(m)
    R = T * B * T.transpose()
    return [r.real + r.imag / 4 for r in R.entries()]


def coefficients(h, t, F, l, m, q):
    """Omit only the two copies of the anchored corner, handled analytically."""
    c, d = corner(h, t)
    y = height(c, q)
    return (
        edge(F, l, m, c, d, q)[1:]
        + edge(F, l, m, c, -I * y, q)[1:]
        + edge(F, l, m, c + d, -I * y, q)
        + edge(F, l, m, c - I * y, d, q)
    )


def bounded(h, k):
    p, den, l = direct(h, k)
    t = arb(1) / k
    c, d = corner(h, t)
    q = shift(h, t)
    y = height(c, q)
    r = (
        ((abs(c.real - l) + d + abs(q.real)) ** 2 + (y + abs(q.imag)) ** 2)
        .sqrt()
        .upper()
    )
    require(
        d > 0 and c.imag + q.imag > 0 and r > abs(q) and r >= y and r >= d,
        "bounded rectangle",
    )
    m = min(CAP, 2 * (h + k))
    F = acb_mat(m + 1, m + 1)
    err = arb(0)
    for (i, j), val in p.terms():
        v = arb(val) / (den * 14**i)
        if i + j <= m:
            F[i, j] = v
        else:
            err += (1 + i + 2 * j) * abs(v) * r**j
    require(err < arb(1) / 50000, ("omitted powers", h, k, err))
    values = coefficients(h, t, F, l, m, q)
    require(all(v > arb(1) / 10000 for v in values), ("bounded edge", h, k))
    return len(values)


def tail_geometry(h, q):
    # Uniform input bounds for the complex neighbourhood and the power cutoff.
    for j in range(32):
        t = arb(2 * j + 1, 1) / (180 * 32)
        c, d = corner(h, t)
        y = height(c, q)
        w = arb(1, 1) / 2
        v = arb(1, 1) / 2
        x = c + q * w + d * v - I * y * arb(1, 1) / 2
        require(
            d > 0 and c.imag + q.imag > 0 and d < 7 and y < 7 and abs(x - h) < 7,
            ("long rectangle", h, j),
        )
        require(
            abs(x) + arb(1) / 1000 < 12
            and abs(x - h - 1) + arb(1) / 1000 < arb(69) / 10
            and abs(x) + arb(1) / 1000 < arb(8) * (h + 1) / 5,
            ("tail norm", h, j),
        )


def long_coefficients(h):
    p, den = newton(h, LAST)
    deg = p.degrees()
    err = arb(0)
    mag = arb(0)
    u = arb_mat((CAP + 1) ** 2, deg[2] + 1)
    weights = [arb(1) / (den * 14**i) for i in range(deg[0] + 1)]
    magrad = powers(arb(48), CAP)
    magt = powers(arb(1) / 55, deg[2])
    tr = powers(arb(1) / 90, deg[2])
    for (i, j, k), v in p.terms():
        w = v * weights[i]
        if i + j <= CAP:
            u[i * (CAP + 1) + j, k] = w
            mag += abs(w) * magrad[j] * magt[k]
        else:
            err += (1 + i + 2 * j) * abs(w) * 7**j * tr[k]
    require(err < arb(1) / 50000, ("long omitted powers", h, err))
    require(mag < 10**26, ("ellipse norm", h, mag))
    return u


def unbounded(h):
    """The Chebyshev transform is in 180*t-1 on the whole interval."""
    q = shift(h, arb(1, 1) / 180)
    tail_geometry(h, q)
    u = long_coefficients(h)
    angles = [arb(2 * j + 1) / (2 * NODES) for j in range(NODES)]
    ts = [(1 + w.cos_pi()) / 180 for w in angles]
    cols = arb_mat([powers(t, u.ncols() - 1) for t in ts])
    R = cols * u.transpose()
    table = []
    for i, t in enumerate(ts):
        F = acb_mat(CAP + 1, CAP + 1, [R[i, j] for j in range((CAP + 1) ** 2)])
        table.append(coefficients(h, t, F, h, CAP, q))
    M = arb_mat(
        [
            [(1 if k == 0 else 2) * (w * k).cos_pi() / NODES for w in angles]
            for k in range(NODES)
        ]
    )
    A = M * arb_mat(table)
    # Cover theta/pi in [0,1], keeping the signs of the low harmonics.
    W = arb_mat(
        [
            [(arb(2 * j + 1, 1) * k / 64).cos_pi() for k in range(NODES)]
            for j in range(32)
        ]
    )
    lo = W * A
    require(
        all(v > arb(1) / 10000 for v in lo.entries()),
        ("Chebyshev edge", h, min(v.lower() for v in lo.entries())),
    )
    return len(table[0])


def work(pair):
    h, k = pair
    return bounded(h, k) if k else unbounded(h)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--bits", type=int, default=128)
    args = parser.parse_args()
    ctx.prec = args.bits
    for h in range(1, 10):
        tail_geometry(h, shift(h, arb(1, 1) / 180))
    small = [
        (h, k)
        for h in range(1, 18)
        for k in range(h + 1, 90)
        if 9 * (h + k + 1) > h * (k + 1)
    ]
    require(len(small) == 928, "coverage")
    large = [(h, 0) for h in range(9, 0, -1)]
    with Pool(args.jobs, initializer=precision, initargs=(args.bits,)) as pool:
        counts = list(pool.imap(work, large + small, chunksize=1))
    print(
        len(small),
        "bounded pairs,",
        len(large),
        "infinite ranges,",
        sum(counts),
        "edge bounds",
    )


def precision(bits):
    ctx.prec = bits


if __name__ == "__main__":
    main()
