"""Graph bounds and adjacent phases for one private unit. python-flint 0.9.0."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from math import factorial

from flint import arb, arb_series, ctx
from verify_multivariate_private_one_root_flow import require
from verify_multivariate_private_two import spill
from verify_multivariate_weighted_curvature_ten import (
    correction,
    geometric,
    moments,
    stirling,
)


def boxes(s):
    # Fractions of 1/1000. The directed shared sum is at most 48.
    l = s
    while l < 48000:
        u = min(48000, l + l // 20)
        yield arb(l) / 1000, arb(u) / 1000
        l = u


def graph(n, K, y):
    # The normalized probability of connectivity and the mean excess
    # edge count times its indicator, at the dominating law.
    ctx.cap = K + 1
    Y = y * n / (n - 1)
    prod = [arb(1)]
    marked = [arb(0)]
    score = arb(0)
    for i in range(K):
        prod.append(prod[-1] * (1 - arb(i) / n) ** (-Y) / (i + 1))
        score += Y * i / (n - i)
        marked.append(score * prod[-1])
    series = arb_series(prod)
    z = series.log()
    u = arb_series(marked) / series
    require(z.prec == u.prec == K + 1)
    return [
        (z[j] / prod[j], (u[j] - (j - 1) * z[j]) / prod[j]) for j in range(1, K + 1)
    ]


def bounds(n, K, level):
    N = n + 1
    M = n - K
    require(2 * K >= n and K < n and 2 * M <= n)
    t = [arb(0)] * (K + 1)
    a, d, pos = t[:], t[:], t[:]
    b = [arb(0)] * (M + 1)
    db, e, de = b[:], b[:], b[:]
    s = arb(level) / 1000
    priv = [arb(factorial(m)).root(m) for m in (n, N)]

    def raw(m, j, x):
        w = arb(j) / m
        # The directed chord bound extends beyond 1/2 for increasing
        # rows. For decreasing rows use just the baseline there.
        loss = s + (x - s) * (2 - w - arb(3) / m) / (3 + (1 + w) * x.sqrt())
        return (-(1 - w) * loss * j / 2).exp()

    left = [priv[0] ** j / factorial(j) / n for j in range(K + 1)]
    right = [
        [priv[m - n] ** (m - j) / factorial(m - j) for j in range(M + 1)]
        for m in (n, N)
    ]
    count = 0
    for x, y in boxes(level):
        count += 1
        L = 1 + arb(N).log() / 2 + 11 * y / 10
        for j, (prob, excess) in enumerate(graph(n, K, y), 1):
            v = left[j] * raw(n, j, x)
            u = prob * v
            r = excess * v
            up = N * ((y.sqrt() * (j - 1) / (n * N)).exp() - 1) * u
            c = j * L / n + arb(N) * (j - 1) / (n * (n - 1))
            extra = N * r / n + N * r / (n * (n - 1))
            down = c * u + extra
            t[j] = t[j].max(u + up / N)
            a[j] = a[j].max(up.max(down.min(N * u)))
            pos[j] = pos[j].max(u + up)
            d[j] = d[j].max((u + up).max(((c - 1).max(0) * u + extra).min(n * u)))
        for j in range(1, M + 1):
            w = arb(j) / n
            v = (right[0][j] * raw(n, j, x)).max(right[1][j] * raw(N, j, x))
            p = j * (1 + arb(N).log() / 2) + j * (j - 1) / (2 * (1 - w))
            q = y * (j * j / (1 - w) + j) / 2
            diff = (p.max(q) / (n * N)).min(1)
            f = 1 - (-arb(j - 1) / n * (y / (1 - w) - 1)).exp()
            g = (j - 1) * (y / (1 - w) ** 2 + 1 / (1 - w)) / (n * N)
            b[j] = b[j].max(v)
            db[j] = db[j].max(diff * v)
            e[j] = e[j].max(f * v)
            de[j] = de[j].max(f.min(diff * f + g) * v)
    return t, a, d, pos, b, db, e, de, count


def tails(n, t, b, e, de):
    M = len(b) - 1
    ctx.cap = n + 2
    exps = [arb_series([m * c for c in t]).exp() for m in (n, n + 1)]
    require(all(p.prec == n + 2 for p in exps))
    hi = [exps[0][n - j].max(exps[1][n + 1 - j]) for j in range(M + 1)]
    err = [arb(0)]
    delta = [arb(0)]
    for j in range(1, M + 1):
        # Coefficients of (1-lambda_m/z)L_m-1 at -j.
        neg = (b[1] * b[j - 1]).min(hi[j]) if j > 1 else hi[j]
        pos = b[j].min(e[j] + b[1] * hi[j - 1])
        err.append(neg.max(pos))
        delta.append((pos + neg).min(de[j] + hi[j] + b[1] * hi[j - 1]))
    err.append(b[1] * b[M])
    delta.append(err[-1])
    return err, delta


def phase(n, bounds, err, delta, near):
    t, adj, d, pos, b, db, _, _, _ = bounds
    R = r = arb(1)
    for _ in range(22):
        mass, slope, second = moments([v * R**j for j, v in enumerate(t)])
        inner = sum(v * r**j for j, v in enumerate(t))
        outer = mass
        if near:
            inner -= t[1] * r
        else:
            outer -= t[1] * R / 2
        q = b[1] / r
        require(q < 1)
        p0, p1, p2 = (x + y for x, y in zip(spill(n, t, R), spill(n + 1, t, R)))
        tail = (p0 * (1 + q), p1 + q * (p0 + p1), p2 + q * (p0 + 2 * p1 + p2))

        def add(z, r=r, tail=tail):
            return [
                x + y
                for x, y in zip(moments([v / r**j for j, v in enumerate(z)]), tail)
            ]

        v0, v1, v2 = add(err)
        require(v0 < 1)
        u = 1 / (1 - v0)
        g0 = u.log() - (1 - q).log()
        g1 = v1 * u + q / (1 - q)
        g2 = v2 * u + (v1 * u) ** 2 + q / (1 - q) ** 2
        if outer + g0 / n < R.log() and inner + g0 / n < -r.log():
            break
        R = (outer + g0 / n + arb(".0003")).exp().upper()
        r = (-inner - g0 / n - arb(".0003")).exp().lower()
    else:
        raise ArithmeticError("radii", n)
    f = slope + g1 / n
    require(f < 1)
    g = second + g2 / n
    w0, w1, _ = add(delta)
    x = w0 * u + db[1] / (r * (1 - q))
    y = w1 * u + w0 * v1 * u * u + db[1] / (r * (1 - q) ** 2)
    drift = (sum(v * R**j for j, v in enumerate(adj)) + x + g0 / n) / (1 - f)
    mass = sum(v * R**j for j, v in enumerate(d))
    cost = mass + x + f * drift
    if near:
        one_sided = sum(j * p.max(v / 4) * R**j for j, (p, v) in enumerate(zip(pos, d)))
        cost = cost.max(one_sided + y + g * drift)
    else:
        cost *= 3 / arb.pi()
    if not cost < 1:
        raise ArithmeticError(n, near, cost.str(6))


def finite(job):
    n, extra = job
    ctx.prec = 300 + 6 * n + extra
    s = 4000 if n < 80 else 3500 if n < 150 else 3250
    K = (55 * n + 50) // 100
    data = bounds(n, K, s)
    t, _, _, _, b, _, e, de, count = data
    err, delta = tails(n, t, b, e, de)
    for near in (True, False):
        phase(n, data, err, delta, near)
    return count


def low(a, J, x, y, s, q, cap):
    """Bound the decreasing slopes by q, including the shift of the denominators."""
    h = arb(1) / a
    assert (J + 1) * h < 1 and x >= s
    ctx.cap = J + 1
    loss = (1 - h) / 2 * (s + (x - s) * (2 - 4 * h) / (3 + (1 + h) * x.sqrt()))
    U = (stirling(a) - 1 - loss).exp()
    model, derivative = [arb(1)], [arb(0)]
    change = arb(0)
    t = y.min(cap)
    for j in range(J):
        change += (
            t * ((j + 1) * h / (1 - (j + 1) * q * h) - h / (1 - q * h))
            + (y - t) * j * h
        )
        factor = ((1 - q * h) / (1 - (j + 1) * q * h)) ** (t / q) * (
            (y - t) * j * h
        ).exp()
        model.append(model[-1] * U * a * factor / (j + 1))
        derivative.append(change * model[-1])
    series = arb_series(model)
    log = series.log()
    diff = arb_series(derivative) / series
    assert log.prec == diff.prec == J + 1
    rate = (3 + arb(a + 1).log() + 11 * y / 10) * h
    assert rate * a > 8
    t = [h * log[j] for j in range(J + 1)]
    dt = [h * diff[j] + (rate * j - (j - 1)) * t[j] for j in range(J + 1)]
    return t, dt


def shifted(a, J, s, w, i, R):
    h = arb(1) / a
    z = w * i
    require(w + z < 1)

    # Account for rounding down the shift by less than one grid step.
    def prim(u):
        return (arb(9) / 64 * ((1 + 8 * u) * (1 + 8 * u).log() - 8 * u) - u * u / 2) / 8

    require(prim(arb(1)) - (prim(z + w) - prim(z)) / w > 0)
    k = i - arb(1) / (J + 1)

    def eta(r):
        loss = ((1 - w) / 2 - w * r) / (1 + h) - 3 * h
        require(loss > 0)
        return stirling(a) - w.log() - (1 + r) * (1 + r).log() + r * r.log() - s * loss

    v, d, _ = geometric(R * eta(i).max(eta(k)).exp(), J + 1)
    return v / J, v, d


def endpoint(a, s, beta, L, r):
    h = arb(1) / a
    q = (1 - s * (1 - h) / 2).exp() / r
    require(
        q < 1
        and L + 1 <= 13 * a // 100
        and 1 - beta + h > arb(".34")
        and L + 1 < a * (1 - beta)
    )
    common = [-(1 - q).log(), q / (1 - q), q / (1 - q) ** 2]
    # finite j <=L use Y bound, also common first
    terms = []
    for j in range(1, L + 1):
        v = j * h
        step = (1 - s / 2 + h / 2 + (s - 1) * v / 2).exp() / r
        # extra factor via directed loss
        extra = j * (1 - v) / 2 * (2 - v - 3 * h) / (3 + (1 + v) * arb(48).sqrt())
        t = (j - 1) * h / (1 - v)
        terms.append(step**j * (100 * h * h + t * (s + 1 / (arb(1).exp() * extra))))
    e = moments([0, *terms])

    def rate(v):
        return (1 - s / 2 + h / 2 + (s - 1) * v / 2 - (v - h) ** 2 / 6).exp() / r

    for v, start in [
        (arb(".13"), L),
        (arb(".25"), 13 * a // 100),
        (arb(".34"), a // 4),
        (1 - beta + h, 34 * a // 100),
    ]:
        u, v, w = geometric(rate(v), start)
        e = [x + y for x, y in zip(e, (2 * u, 2 * v + u, 2 * w + 2 * v + u))]
    return common, e


def uniform(job):
    level, a, J, L, width, shift, split, R, r, extra = job
    ctx.prec = 256 + 5 * J + extra
    s = arb(level) / 1000
    h = arb(1) / a
    R, r = arb(R) / 1000, arb(r) / 1000
    assert 20 * width >= 21 * split
    w, i, beta = arb(width) / 100, arb(shift) / 1000, arb(split) / 100
    tail = shifted(a, J, s, w, i, R)
    common, light = endpoint(a, arb(s), beta, L, r)
    assert beta * a >= J + 1
    q, cap = (
        (arb(1), 4)
        if level == 3250
        else ((arb(4) / 5, arb(13) / 4) if level == 3000 else (arb(3) / 4, 3))
    )
    for j in range(level, 24000, 50):
        t, dt = low(
            a, J, (arb(j) / 1000).lower(), arb(j + 50) / 1000, s.lower(), q, cap
        )
        head = moments([v * R**k for k, v in enumerate(t)])
        H, F, G = [v + d for v, d in zip(head, tail)]
        inner = sum(v * r**k for k, v in enumerate(t)) + tail[0]
        slope = moments([v * R**k for k, v in enumerate(dt)])
        rate = (3 + arb(a + 1).log() + 11 * arb(j + 50) / 10000) * h
        adj = [slope[k] + 10 * tail[k] + rate * tail[k + 1] for k in (0, 1)]
        gap = R.log() - H
        assert a * gap > 2
        spill = 2 * (R / r) ** L * (-a * gap).exp()
        error = [
            v + spill * d
            for v, d in zip(light, (1, a * (1 + F) + 1, a * G + (a * (1 + F) + 1) ** 2))
        ]
        e = correction(error)
        f = F + (e[1] + common[1]) / a
        g = G + (e[2] + common[2]) / a
        A, B = [u + v / a + (2 + h) * d for u, v, d in zip(adj, common, e)]
        assert inner + (common[0] + e[0]) * h < -r.log()
        assert H + (common[0] + e[0]) * h < R.log()
        assert f < 1 and f + B + g * A / (1 - f) < 1, (a, j)
    return (24000 - level) // 50


CONFIG = [
    (3250, 500, 80, 30, 64, 108, 60, 1150, 915),
    (3000, 1000, 140, 38, 68, 101, 64, 1150, 910),
    (2900, 1500, 200, 60, 68, 101, 64, 1160, 907),
    (2850, 3000, 290, 60, 70, 90, 66, 1150, 900),
]


def verify(workers, extra):
    jobs = [(n, extra) for n in range(499, 30, -1)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        unbounded = list(pool.map(uniform, [(*c, extra) for c in CONFIG]))
        print(
            "Uniform starting orders",
            [(c[1], v) for c, v in zip(CONFIG, unbounded)],
            flush=True,
        )
        count = sum(pool.map(finite, jobs))
    print("Finite orders", len(jobs), "directed intervals", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    parser = ArgumentParser()
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--extra-bits", type=int, default=0)
    args = parser.parse_args()
    require(args.extra_bits >= 0)
    verify(args.workers, args.extra_bits)
