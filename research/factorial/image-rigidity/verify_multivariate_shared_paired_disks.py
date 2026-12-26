"""Fully shared paired disks, 7 <= S <= 8. Use python-flint 0.9.0."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import lru_cache
from itertools import pairwise
from math import comb, factorial

from flint import acb, acb_mat, arb, arb_poly, ctx
from verify_multivariate_private_one_paired_disks import Refine, ball, grid, scalars
from verify_multivariate_private_one_root_flow import require


def cores():
    rows = []
    for d in range(3, 13):
        for a in range(1, (d + 1) // 2):
            if Q(d * d, a + d) <= 8:
                rows.extend([(a, a + d), (a + d, a)])

    def build(start, core, total):
        if sorted(core) <= sorted((b, a) for a, b in core):
            yield core, total
        for i in range(start, len(rows)):
            a, b = rows[i]
            w = total + Q((a - b) ** 2, max(a, b))
            if w <= 8:
                yield from build(i, core + ((a, b),), w)

    yield from build(0, (), Q(0))


@lru_cache(2)
def base(m, core):
    coeff = [arb(comb(m, i)) for i in range(m + 1)]
    for x, y in core:
        p = factorial(m * x)
        step = (arb(factorial(m * y)) / p).root(m)
        coeff = [
            v * factorial(m * x + (y - x) * k) / p / step**k
            for k, v in enumerate(coeff)
        ]
    return coeff


def family(n, m, core, a, b, da, db, p):
    c, E, U, terms = [], [], [], []
    shift = arb("1.5") * p / (2 * n * (n + 1)) if m > n else arb(0)
    for v, (w, x, r, tail) in zip(base(m, core), grid(m)):
        c.append(v * (-w * (a + b * x + p * sum(r[::2]) + shift)).exp())
        row = [da * w, db * w * x] + [p * w * h for h in r]
        u = w * (shift + p * tail)
        U.append(u)
        E.append(u + sum(abs(x) for x in row))
        terms.extend(row)
    poly = arb_poly(c)
    points = [z.mid() for z in poly.complex_roots(tol=1e-14) if z.imag > 0]
    if len(points) != m // 2:
        raise Refine
    powers = []
    for z in points:
        r = acb(1)
        for v in c:
            powers.append(r * v)
            r *= z
    v = acb_mat(len(points), m + 1, powers)
    d = [abs(arb(k) - arb(m) / 2) for k in range(m + 1)]
    sizes = acb_mat(len(points), m + 1, [abs(x) for x in powers])
    lin = v * acb_mat(
        m + 1, 9, [x for k in range(m + 1) for x in [1, k, *terms[7 * k : 7 * k + 7]]]
    )
    err = sizes * acb_mat(
        m + 1, 4, [t for u, e, x in zip(U, E, d) for t in (u, e**2, 2 * e * x, x * x)]
    )
    emax = arb(0)
    for x in E:
        emax = emax.max(x)
    results = []
    for j, z in enumerate(points):
        der = lin[j, 1] - m * lin[j, 0] / 2
        g = [lin[j, i] / der for i in range(2, 9)]
        h = sum(abs(w) for w in g)
        f, a2, b2, c2 = [err[j, i].real / abs(der) for i in range(4)]
        f += abs(lin[j, 0] / der)
        # Try radii from the quadratic bound for the nonlinear terms.
        r = (h + f) * arb("1.05")
        for _ in range(9):
            bound = emax + m * r / 2
            if not bound < 4:
                raise Refine
            loss = f + (a2 + b2 * r + c2 * r * r) * (bound.exp() - 1 - bound) / (
                bound * bound
            )
            if loss + h < r:
                break
            r = (loss + h) * arb("1.05")
        else:
            raise Refine
        if not (z.imag > 0 and r < 1):
            raise Refine
        results.append((z.arg(), m, loss, [w.imag for w in g]))
    return sorted(results, key=lambda row: float(row[0]))


def disk(n, core, x, y, l, u, limit):
    a, b, da, db, p = map(
        ball, ((x + y) / 2, (l + u) / 2, (y - x) / 2, (u - l) / 2, limit)
    )
    lower = family(n, n, core, a, b, da, db, p)
    upper = family(n, n + 1, core, a, b, da, db, p)
    data = [(arb(0), n, 0, [0] * 7)]
    data.extend((upper if j % 2 == 0 else lower)[j // 2] for j in range(n))
    data.append((arb.pi(), 0, 0, [0] * 7))
    for (t, _, e, g), (v, _, f, z) in pairwise(data):
        if not t + e + f + sum(abs(i - j) for i, j in zip(g, z)) < v:
            raise Refine


def task(job):
    n, core, cost, extra = job
    ctx.prec = 128 + extra
    base.cache_clear()
    grid.cache_clear()
    left = 8 - cost
    s = max(Q(0), 7 - cost)

    def tile(x, y, l, u, depth):
        limit = min(left / 2, (y - s / 2) / Q(44, 100), y / Q(144, 100))
        if l > limit * Q(29, 100) or u < -limit * Q(29, 100):
            return 0
        try:
            disk(n, core, x, y, l, u, limit)
        except (Refine, ValueError, ZeroDivisionError) as err:
            if depth > 25:
                raise ArithmeticError(
                    n, core, float(x), float(y), float(l), float(u)
                ) from err
            if y - x > u - l:
                z = (x + y) / 2
                return tile(x, z, l, u, depth + 1) + tile(z, y, l, u, depth + 1)
            z = (l + u) / 2
            return tile(x, y, l, z, depth + 1) + tile(x, y, z, u, depth + 1)
        return 1

    return tile(s / 2, left * Q(82, 100), -left * Q(29, 200), left * Q(29, 200), 0)


def verify(workers, extra):
    ctx.prec = 128 + extra
    scalars()
    jobs = [(n, c, s, extra) for n in range(49, 13, -1) for c, s in cores()]
    require(len(jobs) == 1872)

    with ProcessPoolExecutor(max_workers=workers) as pool:
        count = sum(pool.map(task, jobs))
    print("Paired disks", len(jobs), "order and core pairs,", count, "rectangles")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--extra-bits", type=int, default=0)
    args = parser.parse_args()
    require(args.extra_bits >= 0)
    verify(args.workers, args.extra_bits)
