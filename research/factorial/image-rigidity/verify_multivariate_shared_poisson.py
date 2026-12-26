"""Shared binomials at curvature 7, 27/4 and 13/2. python-flint 0.9.0."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from math import comb

from flint import arb, arb_series, ctx
from verify_multivariate_private_one_root_flow import require
from verify_multivariate_shared_log_halves import low
from verify_multivariate_weighted_curvature_ten import correction, geometric, moments

START = 800
J = 108
W = 380
SHIFT = 125
BETA = 375


def cost():
    # The average Poisson excess cost increases with the endpoint.
    cells = 2048
    s = arb(0)
    for k in range(1, cells + 1):
        v = arb(k) / (2 * cells)
        p = (-6 * v).exp()
        c = p
        for j in range(1, 7):
            p = p * 6 * v / j
            c += p
        s += 2 * (v * (1 - c + p) - (1 - c)) / (1 - v)
    require(s / cells < arb(".005"))
    # Upper sums for the rows with positive gap. l <= t <= r.
    b = arb(W) / 1000 * (1 + arb(SHIFT) / 1000)
    a = b - arb(W) / 1000
    h = arb(1) / START
    count = 320
    steps = 256
    for j in range(count):
        l, r = arb(8 * j) / count, arb(8 * (j + 1)) / count

        def integral(end, l=l, r=r, j=j):
            out = arb(0)
            for k in range(1, steps + 1):
                v = end * k / steps
                f = v * (1 + r) / (1 + l * v) ** 2
                if j:
                    f = f.min((1 + l) * v.sqrt() / (2 * l * (1 + l * v)))
                out += 2 * v * f / ((1 - v) * arb("6.5"))
            return end * out / steps

        for k, chi in [(3, 80), (4, 65), (5, 30)]:
            v = arb(k) / 10
            require(
                integral(v)
                < (1 - arb(chi) / 100)
                * v
                * (1 - v)
                / 2
                * (2 - v - arb(3) / 50)
                / (3 + (1 + v) * r)
            )
        I = (
            sum((1 - arb(k) / steps) ** 2 / (1 + l * k / steps) for k in range(steps))
            / steps
        )
        for k in range(10, 43):
            u, v = arb(k) / 100, arb(k + 1) / 100
            require(
                integral(v) + I / 25
                < u * (1 - v) / 2 * (2 - v - arb(3) / 50) / (3 + (1 + v) * r)
            )
        lo = b - arb(W) / 1000 / (J + 1)
        require(
            integral(b) + a * I
            < lo * (1 - b) / 2 * (2 - b - 3 * h) / (3 + (1 + b + 3 * h) * r)
        )
    print("Poisson and row costs", cells, count, steps, flush=True)


def boxes(level):
    x = level
    while x < 80000:
        y = min(80000, x + (100 if x < 9000 else 300 if x < 13000 else x // 10))
        yield arb(x) / 1000, arb(y) / 1000
        x = y


def signed(n, K, x, y, s):
    # Bound coefficients of G by retaining the subtraction through 6.
    h = arb(1) / n
    _, dt = low(n, K, x, y, s)
    u = (-(1 - h) / 2 * (s + (x - s) * (2 - 4 * h) / (3 + (1 + h) * x.sqrt()))).exp()
    p = [arb(1)]
    for j in range(1, 6):
        p.append(p[-1] * (y + j - 1) / (j * (1 - h)))
    model = [arb(1)]
    for j in range(K):
        v = j * h
        factor = ((1 - h) / (1 - (j + 1) * h)) ** y - v * sum(
            w * v**i for i, w in enumerate(p)
        )
        model.append(model[-1] * u * n * factor / (j + 1))
    o = arb_series(model).log()
    require(o.prec == K + 1)
    return [h * o[j] for j in range(K + 1)], dt


def envelope(m, R, s, x):
    def coeff(j):
        w = arb(j) / m
        chi = arb(80 if 10 * j <= 3 * m else 65 if 5 * j <= 2 * m else 30) / 100
        return (
            comb(m, j)
            * (
                R
                * (
                    -(
                        s
                        + chi
                        * (x - s)
                        * (2 - w - arb(3) / m)
                        / (3 + (1 + w) * x.sqrt())
                    )
                    * (1 - w)
                    / 2
                    + arb(".005")
                ).exp()
            )
            ** j
        )

    return [coeff(j) for j in range(m // 2 + 1)]


def remainder(m, K, P, tr, F, G):
    L = m // 2
    tail = moments([arb(0)] * (K + 1) + [2 * v for v in P[K + 1 :]])
    # Euler recurrence at the first crossing of the midpoint.
    prefix = arb(0)
    V = arb(0)
    for i in range(1, K + 1):
        prefix += P[L - i + 1]
        V += m * i * tr[i] * prefix
    require(m * F < L + 1)
    a = V / (L + 1 - m * F)
    b = m * F * a + V
    c = m * (G * a + F * b) + (L + K) * V
    return [u + v for u, v in zip(tail, (a, b, c))]


def finite(job):
    n, extra = job
    ctx.prec = 240 + 2 * n + extra
    level, rad = (7000, 1050) if n < 90 else (6750, 1054) if n < 240 else (6500, 1061)
    s, R = arb(level) / 1000, arb(rad) / 1000
    N = n + 1
    K = (37 * n + 50) // 100
    require(K >= 6 and 2 * K < n)
    count = 0
    bounds = [arb(0)] * 5

    # Use the same mesh shifted by floor(m/25) for large j.
    def shifted(m):
        i = m // 25

        def coeff(j):
            if (i + j) * 10 < m or j == 0:
                return None
            require(100 * (i + j) <= 43 * m)
            f = arb(comb(m, i + j)) / comb(m, i) * (i + j) / (m * j)
            return (
                f
                * R**j
                * (-s * j * (1 - arb(2 * i + j) / m) / 2 + arb(".005") * (i + j)).exp()
            )

        return [coeff(j) for j in range(K + 1)]

    lt, rt = shifted(n), shifted(N)
    for x, y in boxes(level):
        count += 1
        t, d = signed(n, K, x, y, s)
        a, b = [envelope(m, R, s, x) for m in (n, N)]
        for j in range(1, K + 1):
            l, v = a[j] / n, b[j] / N
            if lt[j] is not None:
                l = l.min(lt[j])
            if rt[j] is not None:
                v = v.min(rt[j])
            t[j] = (t[j] * R**j).min(l.max(v))
            d[j] = (d[j] * R**j).min(2 * N * t[j])
        H, F, G = moments(t)
        A, D, _ = moments(d)
        p, q, r = [
            u.max(v)
            for u, v in zip(remainder(n, K, a, t, F, G), remainder(N, K, b, t, F, G))
        ]
        e, f, g = correction(
            [
                (N * H).exp() * v
                for v in (
                    p,
                    q + N * F * p,
                    r + 2 * N * F * q + (N * G + (N * F) ** 2) * p,
                )
            ]
        )
        vals = [
            H - t[1] + e / n,
            F + f / n,
            G + g / n,
            A + (2 + arb(1) / n) * e,
            D + (2 + arb(1) / n) * f,
        ]
        bounds = [u.max(v) for u, v in zip(bounds, vals)]
    first = R * (-s * (1 - arb(1) / n) / 2).exp()
    mass, slope, second, drift, delta = [2 * z for z in bounds]
    require(slope < 1)
    result = slope + delta + second * drift / (1 - slope)
    if not (mass + first < R.log() and result < 1):
        raise ArithmeticError(n, (mass + first).str(6), R.log().str(6), result.str(6))
    return count


def uniform(extra):
    ctx.prec = 1024 + extra
    s = arb(13) / 2
    R = arb("1.060")
    R1 = arb("1.062")
    P = arb("1.40")
    a = START
    h = arb(1) / a
    w = arb(W) / 1000
    beta = arb(BETA) / 1000
    z = w * SHIFT / 1000
    require(75 * W >= 76 * BETA and J < beta * a - 1 and w + z < arb(".43"))

    def entropy(t):
        return -t * t.log() - (1 - t) * (1 - t).log()

    def rate(t):
        return (entropy(t + w) - entropy(t)) / w - s * ((1 - w) / 2 - t - 3 * h)

    logq = (
        rate(z).max(rate(z - w / (J + 1)))
        + arb(".005") * (1 + arb(SHIFT) / 1000)
        - (1 - w - z).log() / (2 * (J + 1))
        + 800 * h * h
    )
    q = logq.exp()

    def high(r):
        u, v, _ = geometric(q * r, J + 1)
        return [(w + z) * x for x in (u / J, u, v)]

    tail = high(R)

    def phi(v):
        return entropy(v) + v * (R1.log() + arb(".005") - s * (1 - v) / 2)

    lo = beta / (1 + h)
    require(lo > arb(".37"))
    alpha = phi(lo).max(phi(arb(1) / 2))
    bounds = [arb(0)] * 5
    count = 0
    for x, y in boxes(6500):
        count += 1
        t, d = signed(a, J, x, y, s)

        def val(r, t=t):
            return sum(c * r**k for k, c in enumerate(t)) + high(r)[0]

        u, v = val(R1), val(P)
        H, F, G = [
            v1 + v2
            for v1, v2 in zip(moments([c * R**k for k, c in enumerate(t)]), tail)
        ]
        slope = moments([c * R**k for k, c in enumerate(d)])
        A, D = [
            slope[k] + 75 * tail[k] + (11 * y / 10 + 2250) * h * tail[k + 1]
            for k in (0, 1)
        ]
        # Tail up to the middle, Cauchy bound for the rest.
        p = u + alpha
        l = u + v + (R1 / P).log() / 2
        require(a * p < -1 and l < 0)
        err = a * (a * p).exp() + (a * l).exp()
        require(err < 1)
        e = err / (1 - err)
        C = 1 / (arb(1).exp() * (R1 / R).log())
        f, g = e * C, 4 * e * C * C
        vals = [
            H - t[1] * R + h * e,
            F + h * f,
            G + h * g,
            A + (2 + h) * e,
            D + (2 + h) * f,
        ]
        bounds = [v1.max(v2) for v1, v2 in zip(bounds, vals)]
    first = R * (-s * (1 - h) / 2).exp()
    mass, slope, second, drift, delta = [2 * z for z in bounds]
    require(slope < 1)
    result = slope + delta + second * drift / (1 - slope)
    if not (mass + first < R.log() and result < 1):
        raise ArithmeticError(a, (mass + first).str(6), R.log().str(6), result.str(6))
    print("Uniform starting order", a, "directed intervals", count, flush=True)


def verify(workers, extra):
    ctx.prec = 192 + extra
    cost()
    uniform(extra)
    jobs = [(n, extra) for n in range(START - 1, 49, -1)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        count = sum(pool.map(finite, jobs))
    print("Finite orders", len(jobs), "directed intervals", count, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    parser = ArgumentParser()
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--extra-bits", type=int, default=0)
    args = parser.parse_args()
    require(args.extra_bits >= 0)
    verify(args.workers, args.extra_bits)
