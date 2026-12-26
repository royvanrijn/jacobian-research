"""One-private-unit finite velocities. CPython 3.12.3, python-flint 0.9.0."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from math import isqrt

from flint import acb, acb_poly, arb, ctx
from verify_multivariate_private_one_core_gaps import pairs
from verify_multivariate_private_one_mixed_velocity import Comparison
from verify_multivariate_private_one_root_flow import require


def section_gap():
    """Scalar tests for both starting gaps on the unbounded ranges."""
    a = arb
    b = a("1.81")
    require(a("1.55") ** 2 * 256 > a("1.54") ** 2 * 257)
    for w, length, cutoff in [(a(".54"), 300, a("1.39")), (a(".56"), 110, a(".73"))]:
        f = (1 + w * w).sqrt()
        for k, shift in [(a(".465"), a("2.7")), (a(".37"), a(5))]:
            require(k * f + shift / length < w)
        require(length * f / 256 < cutoff)
        if length == 300:
            d = a("1.54") / 16
            cost = a(".36")
        else:
            d = a(".226")
            require(a(".5").sin() / a("2.06") - a(".006") > d)
            cost = a(".27")
        require((1 - w * w - a(".29") * f * f) / (1 - a(".29") ** 2) > cost)
        require(b * d < w)
        rate = (1 - b * w + d * b * b / 2) / a("1.29")
        require(a("2.7") * f * (a(257) / 256).sqrt() < 16 * rate.min(cost) * cutoff)
    e = a(".006").exp()
    require(a("1.39") / 256 < a(".006") and a("1.39") * e < a("1.41"))
    require(a(".73") * e < a(".75"))
    rate = a(".996")
    X, Y = a("1.75"), a(".38")
    require(a(256) / 257 > rate and Y + 256 * Y * Y / (2 * (257 - X) ** 2) < a(".39"))
    require((1 - (-rate * X).exp()) / rate + Y * (a(".39") - rate * X).exp() < 1)
    for size, cross, exponent, log_bound, err, r, final in [
        ("2.41", "1.41", ".566", "1.54", "7", ".60", "8"),
        ("1.75", ".38", ".38", ".59", "1.53", ".36", "1.62"),
        ("1.30", ".17", ".17", ".53", ".83", ".75", ".86"),
    ]:
        s, c, z, l, w, radius, C = map(
            a, (size, cross, exponent, log_bound, err, r, final)
        )
        require((1 + c * c) / 2 + s * s / 514 + s**3 / (3 * (257 - s)) < l)
        require(s * l * (z + l / 257).exp() < w)
        require(w / (1 - 2 * w / (256 * radius)) < C)
    for radius, theta, dist, cost, cut in [
        (".60", ".5", ".56", "8", ".70"),
        (".75", ".25", ".36", "1.62", ".30"),
    ]:
        r, th, d, C, v = map(a, (radius, theta, dist, cost, cut))
        require((1 - r) ** 2 + r * th * th < d * d and th < d)
        require(d / (2 * (1 - d)) + C / (256 * r) < v)
    for k, shift in [(a(".465"), a("2.7")), (a(".37"), a(5))]:
        p, q = k + a(".01"), shift + a(".05")
        require(k * e**2 < p and shift * e < q)
        for X, Y in [("1.41", ".70"), (".75", ".38"), (".30", ".17")]:
            require(p * a(X) + q / 256 < a(Y))
        for lower, upper, radius, frac, err in [
            ("1.2", a.pi() / 2, ".36", ".60", "1.62"),
            (".8", a("1.2"), ".36", ".58", "1.62"),
            (".5", a(".8"), ".45", ".64", "1.62"),
            (".25", a(".5"), ".60", ".67", "1.62"),
            ("0", a(".25"), ".75", ".68", ".86"),
        ]:
            r, c = a(radius), a(frac)
            if r > a(".36"):
                require((1 - r) ** 2 > r * upper**2)
            theta = a(lower) if lower != "0" else a("2.15") / 16
            ratio = (1 + r) / (2 * r.sqrt() * (upper / 2).cos())
            if lower == "1.2":
                ratio = ((1 - r * r) / (2 * r * theta.sin())).max(1)
            require(c * c * (1 + ratio * ratio) < 1)
            require(128 * (1 - p / c) * theta > (1 + p) * a(err) / r + q)


def circle(m, scale, p, q, b, d):
    """Exclude the whole circle for a rectangle of two signed power sums."""
    h = arb(1) / m
    r = (scale / arb(m).sqrt()).exp()
    s = 1 - arb(".45") / arb(m).sqrt()
    lower = upper = arb(1)
    coeff = [arb(1)]
    error = arb(0)
    for i in range(1, m + 2):
        x = i * h
        base = (1 - (i - 1) * h) * r
        lo = base * (p * x + b * x * x / 2).exp()
        hi = base * (q * x + d * x * x / 2 + q * x**3 / (12 * (1 - x / 3))).exp()
        value = lower.union(upper) * (lo.union(hi) - s)
        coeff.append(value.mid())
        error += value.rad()
        lower *= lo
        upper *= hi
    length = 1 << max((32 * (isqrt(m) + 1)).bit_length(), (m + 1).bit_length())
    step = arb.pi() / length
    slope = sum(j * abs(z) for j, z in enumerate(coeff)) * step
    bend = sum(j * j * abs(z) for j, z in enumerate(coeff)) * step**2 / 2
    data = acb.dft(coeff + [0] * (length - len(coeff)))
    bound = (bend + error) ** 2 + slope**2
    if not all(abs(z) ** 2 > bound for z in data[: length // 2 + 1]):
        return False
    if q.is_zero():
        winding = sum((v / u).arg() for u, v in zip(data, data[1:] + data[:1]))
        require(abs(winding) < arb.pi())
    return True


def radius(job):
    m, extra = job
    ctx.prec = 100 + extra
    scale = arb(".55" if m <= 255 else ".74")

    def check(p, q, b, d, depth):
        b = b.max(-q / 2)
        d = d.min(q / 3)
        if b > d:
            return 0
        if circle(m, scale, p, q, b, d):
            return 1
        require(depth < 16)
        if (q - p) * 3 > d - b:
            a = (p + q) / 2
            return check(p, a, b, d, depth + 1) + check(a, q, b, d, depth + 1)
        a = (b + d) / 2
        return check(p, q, b, a, depth + 1) + check(p, q, a, d, depth + 1)

    require(circle(m, scale, *[arb(0)] * 4))
    return check(arb(0), arb(".605"), arb(-1), arb(1), 0)


def anchor(job):
    sign, extra = job

    def roots(m):
        ctx.prec = 3 * m + 128 + extra
        coeff = [arb(1)]
        for j in range(m):
            v = arb(m) / (j + 1)
            for i in range(2):
                v *= (
                    (8 * m + i + 1 + 2 * j) / arb(10 * m + i + 1)
                    if sign > 0
                    else (8 * m - i) / arb(10 * m - i - 2 * j)
                )
            coeff.append(coeff[-1] * v)
        rs = acb_poly(coeff).roots(1e-10)
        require(len(rs) == m)
        return [(abs(u).log(), u / abs(u)) for u in rs]

    lower = roots(14)
    count = 0
    for n in range(14, 80):
        upper = roots(n + 1)
        count += pairs(lower, upper, n, arb(".32"), arb("4.2"))
        lower = upper
    return count


def tail(n, last, k, low, q):
    """Boundary for all n <= starting order < last."""
    if not low:
        return arb(0)
    term = arb(1)
    for i in range(1, k):
        term *= (last - i) / arb(last)
    total = arb(0)
    for i in range(1, last - k + 1):
        term *= (last - k - i + 1) / (low * (last - q * i))
        total += i * term
    return total / (n * low)


def uniform_tail(n, c, low, q):
    if not low:
        return arb(0)
    a = c * n / (n + 1)
    rate = 1 / (1 - a) - q / (1 - q / n)
    ratio = (1 - a) / (low * (1 - q / n))
    exponent = (a * a - (ratio.log() + rate / (2 * n)).max(0) ** 2 / rate) / 2
    r = arb("1.30")
    require(rate > 0 and n * (exponent + c * r.log()) > 3)
    pref = a / 2 - (c * n - 24) * r.log()
    value = (n + 1) / low * (pref - exponent * n - exponent.min(0)).exp()
    if ratio < 1:
        require(n * (a * a / 2 + c * r.log()) > 1)
        value = value.min(
            ratio / (1 - ratio) ** 2 / (n * low) * (pref - a * a * n / 2).exp()
        )
    return value


def intervals(n, uniform, upper):
    if uniform:
        if n == 512:
            return [
                (".275", 100),
                (".4", 70),
                (".55", 56),
                (".68", 44),
                (".77", 32),
                (".85", 22),
                (".91", 15),
                (".95", 10),
                (".98", 8),
                (None, 6),
            ]
        return [
            (".275", 100),
            (".4", 70),
            (".55", 56),
            (".68", 44),
            (".77", 32),
            (".85", 22),
            (".91", 15),
            (".95", 12),
            (None, 10),
        ]
    grid = [
        (".30", 100),
        (".46", 68),
        (".59", 56),
        (".69", 46),
        (".76", 38),
        (".82", 32),
        (".87", 26),
        (".91", 21),
        (".94", 17),
        (".96", 13),
        (".976", 10),
        (None, 8),
    ]
    out = []
    for z, percent in grid:
        k = (n * percent + 55) // 100 + int(n < 27 and percent < 42)
        if z is None or not arb(z) < upper:
            return out + [(None, k)]
        out.append((z, k))
    raise ArithmeticError("missing final interval")


def box(n, last, case, t):
    uniform = last is None
    d = int(case[0])
    inc, dec = case == "3+", case == "3-"
    anchored = not uniform and n < 256 and d < 6 and case != "5free"
    H = arb(1) / n
    x = arb(2) / 11 if case == "5eleven" else arb(1) / d
    total = arb(17) / 40
    xs = [x, x, total - 2 * x] if d >= 5 else [x, total - x]
    bs = [a / (1 - a) for a in xs]
    B = sum(bs) if d == 3 else sum(a / (1 - (1 + H) * a) for a in xs)
    U = (
        (B * H).exp()
        if uniform
        else (-arb(".55" if n < 256 else ".74") / arb(last).sqrt()).exp()
    )
    top = arb(1) if anchored else t
    probs = [t * a / (1 - (1 - t + H) * a) for a in xs]
    if anchored:
        probs[0] = x / (1 - H * x) if d == 5 else x
    pair = case in ("5ten", "5eleven")
    if pair:
        probs[1] = probs[0]
    if dec:
        probs[0] = t / 3
    if inc:
        probs[0] = t / (2 + t)
    g = arb(1)
    for v in probs:
        g *= 1 - v
    a = 1 - g
    p = a / 2 if inc else 1 - g * sum(probs) / a
    require(0 < p and p < a and sum(probs) < 1 and (not inc or p > probs[1]))
    lam = a / p
    mark = top * sum(v * v for v in (bs[1:] if dec else bs))
    low = 0
    data = []
    for radius, cutoff in intervals(n, uniform, U):
        r = U if radius is None else arb(radius)
        require(r > low)
        if uniform:
            J = 24
            c = arb(cutoff) / 100
            require(c * n > J)
            T = uniform_tail(n, c, low, top * B)
        else:
            J = last if not low else cutoff
            c = (J - 1) * H
            require(2 <= J <= last and (not low or J < n))
            T = tail(n, last, J, low, top * B)
        A = Comparison(H, p, r, J, c, uniform, lam)
        if uniform:
            A.r, A.R = arb("1.30"), arb("1.36")
        y, cap = A.majorant(T)
        data.append((A, y, T, cap))
        low = r
    vel = mesh = arb(0)
    for i, (A, y, T, _) in enumerate(data):
        yy = y[:]
        cap = arb(0)
        for _, w, _, v in data[i:]:
            cap = cap.max(v)
            yy = [a.max(b) for a, b in zip(yy, w + [w[-1]] * (len(yy) - len(w)))]
        pairs_bound = n * (n + 1) if uniform else last * (last - 1)
        zu, zh = A.changes(yy, mark, 2 * T * cap * pairs_bound, bs[dec])
        if t == 1:
            # At the right endpoint these comparisons also cover the
            # translated-mean interpolation, including its mesh changes.
            full = sum(v * v for v in bs)
            _, linked = A.changes(yy, full, 2 * T * cap * pairs_bound, bs[0])
            for seq, limit in [(yy, 16), (zu, 16), (linked, 700)]:
                require(all(z < limit * arb("1.4") ** j for j, z in enumerate(seq)))
        mode = "inc" if inc else "dec" if dec else None
        if uniform:
            _, h = A.velocity(yy, zu, zh, xs, t, n, mode)
            w = A.error(yy, zu, mark, bs[dec], U, xs, t, mode)
        else:
            yy, zu, zh = [z + [z[-1]] * (last - len(z)) for z in (yy, zu, zh)]
            w, h = A.velocity(
                yy, zu, zh, xs[1 + pair :] if anchored else xs, t, last - 1, mode
            )
        vel, mesh = vel.max(w), mesh.max(h)
    mu = t / (2 + t) + t * bs[1] if inc else t * sum(bs)
    require(mu < arb(2) / 3)
    return U * vel, mesh, -(1 - mu).log() / 2 if uniform else arb(0)


def motion(job):
    n, last, case, steps, extra = job
    ctx.prec = 640 + extra
    L = M = arb(0)
    for i in range(1, steps + 1):
        right = arb(1) if i == steps else arb(i) / steps
        v, h, main = box(n, last, case, right)
        L += v / steps
        M += (main + L).exp() * h / steps
    L += main
    if n >= 256:
        k, b = (".37", "5") if case == "3+" else (".465", "2.7")
    elif case in ("6", "5free"):
        k, b = (".5", "3.1")
    else:
        k, b = (".32", "4.2")
    if not (L < 1 and L.sin() < arb(k) and M + arb(".01") < arb(b)):
        raise ArithmeticError(job, L.sin().str(7), M.str(7))
    return steps


def jobs(extra):
    yield 512, None, "3-", 64, extra
    for case in ("3+", "4"):
        yield 256, None, case, 64, extra
    for n in range(256, 512, 8):
        yield n, n + 8, "3-", 16, extra
    for n in range(255, 13, -1):
        for case in (
            ["3", "4", "5", "5ten", "5eleven", "6"] if n < 80 else ["3", "4", "5free"]
        ):
            yield n, n + 1, case, 12 if n < 80 else 8, extra


def verify(workers, extra):
    ctx.prec = 640 + extra
    section_gap()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        count = sum(pool.map(anchor, [(sign, extra) for sign in (-1, 1)]))
        require(count == 2 * sum(i * (i + 1) for i in range(14, 80)))
        print("Gap-two anchor pairs", count, flush=True)
        disks = sum(pool.map(radius, [(i, extra) for i in range(14, 513)]))
        print("Radius boxes for orders 14 through 512", disks, flush=True)
        count = sum(pool.map(motion, jobs(extra)))
        print("Velocity boxes", count, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--extra-bits", type=int, default=0)
    args = parser.parse_args()
    require(args.extra_bits >= 0)
    verify(args.workers, args.extra_bits)
