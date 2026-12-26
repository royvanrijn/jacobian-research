"""Short one-private-unit comparisons. CPython 3.12.3, python-flint 0.9.0."""

import cmath
import math
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor

from flint import acb, acb_poly, arb, ctx
from verify_multivariate_private_one_core_gaps import pairs
from verify_multivariate_private_one_factor_laws import Bound, inv
from verify_multivariate_private_one_finite_velocity import (
    circle,
    intervals,
    rotation,
    tail,
)
from verify_multivariate_private_one_root_flow import require


class Short(Bound):
    """Stop the power comparison at J, where the direct bound covers every power."""

    def __init__(self, H, p, u, J, lam, last, B):
        super().__init__(H, p, u, J, (J - 1) * H, False, lam)
        self.d[J], self.di[J] = arb(0), arb(1)
        self.last = last
        self.B = B

    def reference(self, y, zu, t):
        cost = arb(0)
        a = self.B
        for j in range(1, self.last):
            cost += a * zu[j] / (j + 1)
            a *= self.B * t
        return cost

    def solve(self, f, r, end=0):
        L, p, H, C = self.J - 1, self.p, self.H, self.C
        M, P, Q = [[arb(0)] * (L + 1) for _ in range(3)]
        rat = [(1 - arb(j) / self.last).max(arb(".6")) for j in range(L + 1)]
        cut = self.d[L].min(arb(".9"))
        M[L] = (1 - p * cut) * self.di[L] * inv(1 - p)
        Q[L] = p * end * self.di[L] * inv(1 - p)
        for j in reversed(range(L)):
            v = inv(1 - p * self.d[j] - p * C * M[j + 1])
            P[j] = p * (P[j + 1] + H * M[j + 1]) * v
            M[j] = v * (1 + p * M[j + 1] * self.D) + P[j]
            P[j] *= rat[j]
            Q[j] = p * (Q[j + 1] + M[j + 1] * f[j + 1]) * v
        y = [f[0]]
        b = arb(0)
        for j in range(L):
            src = f[j + 1] + (C * M[j] + self.D) * y[j] + C * (P[j] * b + Q[j])
            b = rat[j] * b + y[j]
            y.append(src + H * b)
            require(y[j + 1] > (1 - self.d[j]) * y[j] and y[j + 1] > 0)
        y.append((1 - cut) * y[-1] + end)
        return y

    def majorant(self, T):
        f = [arb(1)] + [
            (1 - self.u - self.H * j).max(0) + arb("1e-8") for j in range(self.J)
        ]

        def trial(end):
            y = self.solve(f, self.r, end)
            return y, 1 + self.lam * self.u * self.p * self.res(y, self.r)[0]

        y, cap = trial(0)
        if not (y[-1] > T * cap):
            y, cap = trial(2 * T * cap)
        require(y[-1] > T * cap)
        return y, cap


def scale(n):
    return arb(
        ".54"
        if n < 16
        else ".57"
        if n < 18
        else ".60"
        if n < 30
        else ".65"
        if n < 44
        else ".70"
        if n < 64
        else ".74"
    )


def box(n, last, case, left, t, cfg):
    d = int(case) if case in ("9", "10", "11") else int(case[0])
    inc, dec = case.endswith("+"), case.endswith("-")
    anchor = case in ("3", "3i", "4", "4i", "5", "9", "10", "11")
    fixed = 1 if anchor and d <= 5 else 2 if anchor else 0
    omit = dec or case in ("3", "4")
    H = arb(1) / n
    x = arb(1) / d
    if case == "5free":
        x = arb(2) / 9
    if fixed == 2:
        x = arb(2) / d
    if d < 5 and not anchor:
        xs = [x, arb(1) / 2 - x]
    elif d == 3:
        xs = [x, arb(1) / 7, arb(1) / 42]
    elif d == 4:
        xs = [x, arb(1) / 5, arb(1) / 20]
    else:
        xs = [x, x, arb(1) / 2 - 2 * x]
    bs = [a / (1 - a) for a in xs]
    B = arb(".70") if d == 3 else sum(a / (1 - (1 + H) * a) for a in xs)
    U = (-scale(n) / arb(last).sqrt()).exp()
    probs = [t * a / (1 - (1 - t + H) * a) for a in xs]
    for i in range(fixed):
        probs[i] = x if d < 5 else x / (1 - H * x)
    if dec:
        probs[0] = t * x
    if inc:
        probs[0] = t / (d - 1 + t)
    g = arb(1)
    for v in probs:
        g *= 1 - v
    a = 1 - g
    one = sum(probs)
    if inc or case.endswith("i"):
        one += probs[0] ** 2 / (1 - probs[0])
    p = 1 - g * one / a
    require(0 < p < a and sum(probs) < 1)
    mark = (1 if anchor else t) * sum(v * v for v in bs[omit:])
    anchor_bound = (
        bs[0] if anchor and d < 5 else sum(a / (1 - (1 + H) * a) for a in xs[:fixed])
    )
    q = t * B + (1 - t) * anchor_bound
    low = 0
    data = []
    for radius, cutoff in intervals(n, False, U, False):
        r = U if radius is None else arb(radius)
        J = last if not low else min(n - 1, max(2, (cutoff * cfg + 50) // 100))
        if radius is None and n in (21, 25):
            J += 1
        require(r > low and 2 <= J <= last and (not low or J < n))
        T = tail(n, last, J, low, q)
        A = Short(H, p, r, J, a / p, last, bs[0])
        y, cap = A.majorant(T)
        data.append((A, y, T, cap))
        low = r
    vel = mesh = turn = arb(0)
    if case == "3-":
        require(all(A.J > 8 for A, *_ in data))
        coef, peak = rotation(H, U, left, t, True)
    for i, (A, y, T, _) in enumerate(data):
        yy = y[:]
        cap = arb(0)
        for _, w, _, v in data[i:]:
            cap = cap.max(v)
            require(len(yy) >= len(w))
            yy = [a.max(b) for a, b in zip(yy, w + [w[-1]] * (len(yy) - len(w)))]
        zu, zh = A.changes(yy, mark, 2 * T * cap * last * (last - 1), bs[omit])
        mode = "inc" if inc else "dec" if dec else None
        yy, zu, zh = [z + [z[-1]] * (last - len(z)) for z in (yy, zu, zh)]
        w, h = A.velocity(yy, zu, zh, xs[fixed:], t, last - 1, mode)
        if inc:
            # First two corrections in the alternating coefficient for i>=1.
            Bx = bs[0]
            prod = Bx / (1 + Bx * (1 + t) * H)
            for j in range(1, 13):
                prod *= left * Bx / (1 + Bx * (1 + t * (j + 1)) * H)
                save = (
                    prod
                    * (1 - (j + 1) * H)
                    * (1 - t * Bx * (j + 2) / (j + 3))
                    / (j + 2)
                )
                w -= save * zu[j]
                h -= save * (zh[j] - int(j == 1))
        vel, mesh = vel.max(w), mesh.max(h)
        if case == "3-":
            gain = sum(c * A.u**j for j, c in enumerate(coef))
            bound = ((U + A.u) * w / 2).min(U * (w - gain) + peak)
            turn = turn.max(bound)
    return U * vel, mesh, turn if case == "3-" else U * vel


def motion(job):
    n, last, case, cfg, steps, extra = job
    ctx.prec = 256 + extra
    L = R = M = left = arb(0)
    for i in range(1, steps + 1):
        right = arb(1) if i == steps else arb(i) / steps
        v, h, turn = box(n, last, case, left, right, cfg)
        L += v / steps
        R += turn / steps
        M += L.exp() * h / steps
        left = right
    require(0 < L < 1 and 0 < R < 1)
    if n >= 128:
        if not (
            R.sin() < arb(".61" if n < 160 else ".62") and M + arb(".01") < arb("5.4")
        ):
            raise ArithmeticError(job, R.sin().str(7), M.str(7))
        return None

    def upward(z):
        i = int(float(z) * 10**6) + 2
        require(z < arb(i) / 10**6)
        return i

    return upward(R.sin()), upward(M + arb(".01"))


def radius(job):
    m, extra = job
    ctx.prec = 100 + extra
    c = scale(m)
    total = arb(".50")

    def check(p, q, b, d, depth):
        b = b.max(-q / 2)
        d = d.min(q / 3 - arb(5) / 3 * (p - total).max(0) / (1 + arb(1) / m))
        if b > d:
            return 0
        if circle(m, c, p, q, b, d):
            return 1
        require(depth < 19)
        if (q - p) * 3 > d - b:
            a = (p + q) / 2
            return check(p, a, b, d, depth + 1) + check(a, q, b, d, depth + 1)
        a = (b + d) / 2
        return check(p, q, b, a, depth + 1) + check(p, q, a, d, depth + 1)

    require(circle(m, c, *[arb(0)] * 4))
    return check(arb(0), arb(".70"), arb(-1), arb(1), 0)


def blocks():
    for a, b, width, percent in [
        (14, 32, 1, 100),
        (32, 48, 2, 106),
        (48, 80, 4, 100),
        (80, 128, 8, 92),
        (128, 160, 4, 87),
        (160, 192, 8, 85),
        (192, 256, 8, 80),
        (256, 320, 16, 76),
        (320, 384, 16, 74),
        (384, 512, 16, 72),
    ]:
        for n in range(a, b, width):
            cfg = 114 if n in (15, 16, 17) else 110 if 18 <= n < 32 else percent
            if n in (18, 21, 22, 25):
                cfg = 100
            if n == 34:
                cfg = 110
            for case in (
                ["3", "3i", "4", "4i", "5", "6", "9", "10", "11"]
                if a < 128
                else ["3-", "3+", "4-", "4+", "5free"]
            ):
                yield (
                    n,
                    n + width,
                    case,
                    cfg,
                    (24 if case in ("3+", "3-") or n < 32 else 16),
                )


def anchor_roots(m, rows, extra):
    ctx.prec = 3 * m + 128 + extra
    coeff = [arb(1)]
    for j in range(m):
        v = arb(m) / (j + 1)
        for larger, gap, sign in rows:
            for i in range(gap):
                v *= (
                    ((larger - gap) * m + i + 1 + gap * j) / arb(larger * m + i + 1)
                    if sign > 0
                    else ((larger - gap) * m - i) / arb(larger * m - i - gap * j)
                )
        coeff.append(coeff[-1] * v)
    rs = acb_poly(coeff).roots(1e-10)
    require(len(rs) == m)
    return [(abs(u).log(), u / abs(u)) for u in rs]


def anchors():
    for s in (-1, 1):
        for d in (3, 4, 5, 9, 10, 11):
            gap = 1 if d <= 5 else 2
            yield str(d) + ("i" if s > 0 and d < 5 else ""), [(d, gap, s)]
        yield "exact", [(8, 2, s)]
        for t in (-1, 1):
            yield "exact", [(3, 1, s), (6, 1, t)]
            if s <= t:
                yield "exact", [(4, 1, s), (4, 1, t)]


def predict(n, prev):
    """Approximate upper half-plane zeros. No test relies on prediction accuracy."""

    def series(z):
        t = s = 1
        for j in range(1, 4 * n + 100):
            t = t * (n * z) / (n + 1 + j)
            s += t
            if abs(t) < 1e-17:
                break
        return s

    f = (n + 1) * math.log(n) - math.lgamma(n + 2)
    out = []
    for a in prev:
        z = a * cmath.exp(-(cmath.log(a) + 1 - a) / ((1 - a) * n))
        for _ in range(10):
            R = cmath.exp(f + (n + 1) * cmath.log(z) - n * z)
            d = (R * series(z) - 1) * z / (R * (n + 1))
            z -= d
            if abs(d) < 1e-13:
                break
        out.append(z)
    if n % 2 == 1:
        u, v = 0.0, 2.0
        for _ in range(55):
            z = (u + v) / 2
            if f + (n + 1) * math.log(z) + n * z + math.log(series(-z)) < 0:
                u = z
            else:
                v = z
        out.append(complex(-z, 0))
    return out


def certified(n, points, extra):
    """One zero per disk by the normalized residual and the derivative of J."""
    ctx.prec = 2 * n + 128 + extra
    rad = arb(2) ** (-32)
    require(128 <= n <= 512 and len(points) == (n + 1) // 2)
    require((5 * n * rad).exp() < arb("1.5"))
    roots = []
    angle = arb(0)
    for i, c in enumerate(points):
        z = acb(c.real, c.imag)
        require(abs(z) > arb(1) / 4)
        q = 1 / (n * z)
        v = acb(1)
        for j in range(1, n + 1):
            v = 1 + j * q * v
        require(2 * abs(v) < n * rad)
        box = z + acb(arb(0, rad), arb(0, rad))
        if i < n // 2:
            require(box.imag > 0 and box.arg() > angle)
            angle = box.arg()
        else:
            require(z.imag.is_zero() and box.real < 0)
            box = acb(box.real)
        roots.append((abs(box).log(), box / abs(box)))
    return roots


def section_block(job):
    start, points, extra = job
    prev = certified(start, points[0], extra)
    count = 0
    for n, seeds in enumerate(points[1:], start):
        curr = certified(n + 1, seeds, extra)
        ctx.prec = 128 + extra
        k = arb(".61" if n < 160 else ".62")
        count += pairs(prev, curr, n, k, arb("5.4"))
        prev = curr
    return count


def section_jobs(extra):
    points = []
    data = []
    for n in range(1, 513):
        points = predict(n, points)
        if n >= 128:
            data.append(points)
    for i in range(0, 384, 8):
        yield 128 + i, data[i : i + 9], extra


def anchor_block(job):
    case, rows, a, b, costs, extra = job
    lower = anchor_roots(a, rows, extra)
    count = 0
    for n in range(a, b):
        upper = anchor_roots(n + 1, rows, extra)
        if case == "exact":
            k, shift = arb(0), arb(".01")
        else:
            k, shift = (arb(i) / 10**6 for i in costs[n, case])
        count += pairs(lower, upper, n, k, shift)
        lower = upper
    return count


def verify(workers, extra):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        sections = sum(pool.map(section_block, reversed(list(section_jobs(extra)))))
        require(
            sections == sum(((i + 1) // 2) * ((i + 2) // 2) for i in range(128, 512))
        )
        print("Section pairs up to reflection", sections, flush=True)
        disks = sum(pool.map(radius, [(i, extra) for i in range(14, 513)]))
        print("Radius boxes", disks, flush=True)
        jobs = list(reversed(list(blocks())))
        costs = {}
        for job, cost in zip(
            jobs, pool.map(motion, [(*j, extra) for j in jobs]), strict=True
        ):
            a, b, case, _, _ = job
            for n in range(a, b):
                require((n, case) not in costs)
                costs[n, case] = cost
        for n in range(14, 512):
            expected = (
                {"3", "3i", "4", "4i", "5", "6", "9", "10", "11"}
                if n < 128
                else {"3+", "3-", "4+", "4-", "5free"}
            )
            require({c for m, c in costs if m == n} == expected)
        print(
            "Velocity blocks and time boxes",
            len(jobs),
            sum(j[-1] for j in jobs),
            flush=True,
        )
        cases = list(anchors()) + [("6", [])]
        require(len(cases) == 22)
        checks = [
            (
                case,
                rows,
                a,
                min(128, a + 8),
                {
                    (n, case): costs[n, case]
                    for n in range(a, min(128, a + 8))
                    if case != "exact"
                },
                extra,
            )
            for a in reversed(range(14, 128, 8))
            for case, rows in cases
        ]
        count = sum(pool.map(anchor_block, checks))
        require(count == 22 * sum(n * (n + 1) for n in range(14, 128)))
        print("Starting pairs below order 128", count, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--extra-bits", type=int, default=0)
    args = parser.parse_args()
    require(args.extra_bits >= 0)
    verify(args.workers, args.extra_bits)
