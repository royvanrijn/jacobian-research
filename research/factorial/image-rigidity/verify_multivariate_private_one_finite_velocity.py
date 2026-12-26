"""One-private-unit finite velocities. CPython 3.12.3, python-flint 0.9.0."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from math import comb, factorial, isqrt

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


def scaled_integral(a, b, s):
    """I_0 and an absolute error from the moment of degree twelve."""
    w = acb(a, -b)
    z = 1 - s * w
    v = arb(0)
    error = factorial(12) * arb("4.5").exp() / (a + 3)**13
    for k in reversed(range(12)):
        den = w + (k + 1) * (s + z * v)
        if not abs(den) > 0:
            return None
        v = 1 / den
        error *= abs(v)
    return v, error


def root_sector(a, q, s):
    b = a * q
    if a * (q - arb("1.1")) < arb(".80") - 4 * s:
        return True
    r = ((1 - a * s)**2 + (b * s)**2).sqrt().min(1)
    u = b / (1 - s * a)
    phase = u * (a + s) - (1 + s*s) * s * u**3 / (3 * (1 + s*s*u*u)) + q.atan()
    if phase < 2 * arb.pi():
        return True
    A, B = a*a * (q*q - 1), a*a * (1 + q*q)
    F = A / 2 + B * a * s / 3
    F += (A * a * s / 3 + B * a*a * s*s / 4) * (2 - (1 + q*q) * a * s).max(0)
    if F > (B.sqrt() * arb("2.6") / (r * arb(".71"))).log():
        return True
    data = scaled_integral(a, b, s)
    if data is None:
        return False
    v, e = data
    return abs(v) > e and F > (arb("2.6") / (r * (abs(v) - e))).log()


def radial_rate(a, q, s):
    if a * (q - arb("1.1")) > arb(".81") - 4 * s:
        return True
    t = arb("2.45") * s * (1 - s * a * q*q / 2)
    if (1 - arb(".74") * q) / arb("1.29") > t:
        return True
    data = scaled_integral(a, a * q, s)
    if data is None:
        return False
    v, e = data
    if not abs(v) > e:
        return False
    inv = 1 / v
    err = e / (abs(v) * (abs(v) - e))
    return inv.real + arb(".74") * inv.imag - err * arb("1.25") > t * a


def split_boxes(test, box, depth=0):
    if test(*box):
        return 1
    require(depth < 42)
    i = max(range(3), key=lambda j: float(box[j].rad()) * (1, 4, 10)[j])
    z = box[i]
    return sum(
        split_boxes(test, box[:i] + [e.union(z.mid())] + box[i+1:], depth + 1)
        for e in (z.lower(), z.upper())
    )


def strong_gap():
    a = arb
    for test, end in [(root_sector, 8), (radial_rate, 10)]:
        box = [a("1.54").union(end), a("1.1").union(a("1.81")), a(0).union(a(".045"))]
        print(test.__name__, split_boxes(test, box), flush=True)
    n = a(512)
    w, p, q = map(a, (".74", ".585", "5.05"))
    f = (1 + w*w).sqrt()
    require(f < a("1.25") and a(".58") * f + 5 / a(290) < w)
    require(a("1.55")**2 * n > a("1.54")**2 * (n + 1))
    require(a(".045")**2 * n > 1)
    require(a(".105") * 8**2 > (a("2.6") * a("2.06") * 8 / (a(".71") * a(".27"))).log())
    require(a(".8") * ((n+1)/n).sqrt() < a(".81"))
    require((1 - w * a("1.1")) / a("1.29") > a("2.45") * a(".045"))
    require((1 - w * a("1.181")) / a("1.29") >
            a("2.45") * a(".045") * (1 - 5 * a("1.1")**2 * a(".045")))
    g = a("2.7") * f * ((n+1)/n).sqrt()
    require(g / a("2.45") < a("1.38") and 290 * f / n < a(".73"))
    e = a(".003").exp()
    require(a("1.38") / n < a(".003") and a("1.38") * e < a("1.41"))
    require(a(".58") * e**2 < p and 5 * e < q)
    require(n * (a(".70").log() + 1 - a(".70") * a(".49").cos()) >
            (a("5.2") * n.sqrt() / (a(".71") * a(".70"))).log())
    require(a(".70") / a(".51").sqrt() < a(".981"))
    require((1 - w * a(".981")) / a("1.29") > a(".21"))
    require(g / (a(".21") * n.sqrt()) < a(".73") and a(".73") * e < a(".75"))
    for d, y in [("1.41", ".84"), (".75", ".45"), (".31", ".20")]:
        require(p * a(d) + q / n < a(y))
    rate, X, Y = map(a, (".996", "1.75", ".45"))
    require(Y + n*Y*Y / (2 * (n+1-X)**2) < a(".46"))
    require((1 - (-rate * X).exp()) / rate + Y * (a(".46") - rate * X).exp() < 1)
    for size, cross, exponent, log_bound, err, r, final in [
        ("2.41", "1.41", ".637", "1.54", "7.1", ".60", "8"),
        ("1.75", ".45", ".45", ".62", "1.72", ".36", "1.9"),
        ("1.31", ".20", ".20", ".53", ".86", ".74", ".9"),
    ]:
        z, b, x, l, err, r, C = map(a, (size, cross, exponent, log_bound, err, r, final))
        require((1 + b*b)/2 + z*z/1026 + z**3/(3*(513-z)) < l)
        require(z * l * (x + l/513).exp() < err)
        require(err / (1 - 2*err/(512*r)) < C)
    for r, th, d, C, cut in [
        (".6", ".5", ".56", "8", ".75"),
        (".74", ".30", ".367", "1.9", ".31"),
    ]:
        r, th, d, C, cut = map(a, (r, th, d, C, cut))
        require((-th).exp() > r and (1-r)**2 + r*th**2 < d*d and th < d)
        require(d/(2*(1-d)) + C/(512*r) < cut)
    require(a(".41") * a(".56") + a(".84") * a(".48") < a(".637"))
    require(a(4)**4 * 2 * (-a(4) + a(1)/48).exp() / 24 < a(".40"))
    require(a("1.55")**2 + a(".74") * a("2.15")**2 * a(".99") > a("2.39")**2)
    require((a("2.39") / (a(".4") * a("1.29"))).log() > a("1.5"))
    for th, ratio in [(".30", "1.032"), (".50", "1.09")]:
        require(a(th).sinh() / a(th).sin() < a(ratio))
    require(a(1).sinh() < a("1.176"))
    for th, ratio, r in [(".30", "1.09", ".60"), (".50", "1.176", ".45"),
                         (".80", "1.176", ".36")]:
        require(256 * a(th) * (1 - p * (1 + a(ratio)**2).sqrt()) >
                (1+p) * a("1.9") / a(r) + q)
    require((1 - a(".45"))**2 > a(".45") * a(".8")**2)
    c = 1 + a("1.032")**2
    require(a(".15").tan() < a(".16"))
    require(n/(n+1) * n.sqrt() * a("2.15") / 2 * (1 - p*(1+a(".16")**2).sqrt()) >
            (1+p) * a(".9") / a(".74") + q)
    require(n/(n+1) * n.sqrt() / 2 * (3*(1/c - p*p)).sqrt() >
            (1+p) * a(".9") / a(".74") + q)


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
    length = 1 << max((64 * (isqrt(m) + 1)).bit_length(), (m + 1).bit_length())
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


def disk_scale(m):
    return arb(".78" if 64 <= m <= 256 else ".70" if 40 <= m < 64 else ".60")


def radius(job):
    m, extra, wide = job
    ctx.prec = 100 + extra
    scale = arb(".65") if wide else disk_scale(m)
    total = arb(".50" if wide else ".45")

    def check(p, q, b, d, depth):
        b = b.max(-q / 2)
        d = d.min(q / 3 - arb(5) / 3 * (p - total).max(0) / (1 + arb(1) / m))
        if b > d:
            return 0
        if circle(m, scale, p, q, b, d):
            return 1
        require(depth < 19)
        if (q - p) * 3 > d - b:
            a = (p + q) / 2
            return check(p, a, b, d, depth + 1) + check(a, q, b, d, depth + 1)
        a = (b + d) / 2
        return check(p, q, b, a, depth + 1) + check(p, q, a, d, depth + 1)

    require(circle(m, scale, *[arb(0)] * 4))
    return check(arb(0), arb(".70" if wide else ".633"), arb(-1), arb(1), 0)


def anchor(job):
    d, sign, extra = job
    gap = 1 if d < 9 else 2
    stop = 32 if gap == 1 else 64

    def roots(m):
        ctx.prec = 3 * m + 128 + extra
        coeff = [arb(1)]
        for j in range(m):
            v = arb(m) / (j + 1)
            for i in range(gap):
                v *= (
                    ((d - gap) * m + i + 1 + gap * j) / arb(d * m + i + 1)
                    if sign > 0
                    else ((d - gap) * m - i) / arb(d * m - i - gap * j)
                )
            coeff.append(coeff[-1] * v)
        rs = acb_poly(coeff).roots(1e-10)
        require(len(rs) == m)
        return [(abs(u).log(), u / abs(u)) for u in rs]

    lower = roots(14)
    count = 0
    for n in range(14, stop):
        upper = roots(n + 1)
        k, b = initial(n, str(d))
        count += pairs(lower, upper, n, k, b)
        lower = upper
    return count


def initial(n, case):
    if n >= 256:
        k, b = (".37", "5") if case == "3+" else (".465", "2.7")
    elif case in ("6", "5free"):
        k, b = ".5", "3.1"
    elif case in ("9", "5nine"):
        k, b = ".1", "1"
    elif n in (29, 30) and case == "3":
        k, b = ".25", "4.6"
    elif case in ("3", "4", "5") and n < 30:
        k, b = (".38", "3.55") if n <= 20 else (".36", "4")
    else:
        k, b = ".32", "4.2"
    return arb(k), arb(b)


def tail(n, last, k, low, q):
    """Boundary for all n <= starting order < last."""
    if not low:
        return arb(0)
    term = arb(1)
    for i in range(1, k):
        term *= (last - i) / arb(last)
    total = arb(0)
    for i in range(1, last - k + 1):
        term *= (last - k - i + 1) / (low * last) * (q * i / last).exp()
        total += i * term
    return total / (n * low)


def uniform_tail(n, c, low, q, J, r):
    if not low:
        return arb(0)
    a = c * n / (n + 1)
    rate = 1 / (1 - a) - q / (1 - q / n)
    ratio = (1 - a) / (low * (1 - q / n))
    exponent = (a * a - (ratio.log() + rate / (2 * n)).max(0) ** 2 / rate) / 2
    require(rate > 0 and n * (exponent + c * r.log()) > 3)
    pref = a / 2 - (c * n - J) * r.log()
    value = (n + 1) / low * (pref - exponent * n - exponent.min(0)).exp()
    if ratio < 1:
        require(n * (a * a / 2 + c * r.log()) > 1)
        value = value.min(
            ratio / (1 - ratio) ** 2 / (n * low) * (pref - a * a * n / 2).exp()
        )
    return value


def intervals(n, uniform, upper, wide):
    if uniform and wide:
        first = [(".245", 100), (".39", 72), (".55", 53), (".68", 40),
                 (".77", 29), (".85", 20)]
        if n == 512:
            return first + [(".91", 14), (".95", 10), (".967", "7.4"), (None, "6.7")]
        first += [(".91", 12), (".95", 8)]
        if n == 768:
            return first + [(".966", "6.4"), (".977", "5.4"), (None, "4.6")]
        require(n == 1536)
        return first + [(".974", "5.3"), (".989", "3.6"), (None, "2.7")]
    if uniform:
        if n == 768:
            return [
                (".275", 100),
                (".4", 70),
                (".55", 56),
                (".68", 44),
                (".77", 32),
                (".85", 22),
                (".91", 15),
                (".95", 10),
                (".98", 7),
                (None, "4.5"),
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
        (".26" if wide else ".30", 100),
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
        if wide:
            k = (3*k + 2) // 4
        if z is None or not arb(z) < upper:
            return out + [(None, k)]
        out.append((z, k))
    raise ArithmeticError("missing final interval")


@lru_cache(None)
def sine_grid(prec):
    size = 128
    return [
        [
            (arb.pi() * j * (2 * i + 1) / (2 * size)).sin() + arb.pi() * j / (2 * size)
            for j in range(1, 9)
        ]
        for i in range(2 * size)
    ]


def rotation(H, U, left, right, wide):
    """Eight terms common to both meshes of the decreasing (3,2) factor."""
    a = left / 3
    g = (1 - right / 3) * (1 - right * (arb(1)/5 if wide else arb(7)/53))
    coef = []
    for k in range(1, 9):
        v = arb(0)
        for i in range(1, k + 1):
            d = arb(0)
            p = a ** (i - 1) / 3
            for j in range(i, 9):
                d += p / (j + 1)
                p *= a * (1 - (j + 1) * H)
            v += i * d * comb(2 * k - i - 1, k - i) * a ** (k - i)
        coef.append(v * g**k)
    peak = arb(0)
    weights = [c * U**k for k, c in enumerate(coef, 1)]
    for row in sine_grid(ctx.prec):
        peak = peak.max(sum(c * r for c, r in zip(weights, row)))
    return coef, peak


def box(n, last, case, left, t, wide):
    uniform = last is None
    d = int(case[0])
    inc, dec = case.endswith("+"), case.endswith("-")
    extract = case == "3-"
    anchored = not uniform and n < 256 and d < 6 and case != "5free"
    H = arb(1) / n
    x = arb(1) / d
    if case in ("5nine", "5free"):
        x = arb(2) / 9
    if case == "5eleven":
        x = arb(2) / 11
    total = arb(1) / 2 if wide else arb(9) / 20
    xs = [x, x, total - 2 * x] if d >= 5 else [x, total - x]
    bs = [a / (1 - a) for a in xs]
    B = sum(bs) if d == 3 else sum(a / (1 - (1 + H) * a) for a in xs)
    J, r0, R0 = 24, arb("1.30"), arb("1.36")
    if wide and uniform:
        J, r0, R0 = {
            512: (32, arb("1.27"), arb("1.33")),
            768: (32, arb("1.21"), arb("1.27")),
            1536: (38, arb("1.21"), arb("1.27")),
        }[n]
        U = (B * H).exp() if n == 1536 else (-arb(".65") / arb(768 if n == 512 else 1536).sqrt()).exp()
    elif wide:
        U = (-arb(".65") / arb(last).sqrt()).exp()
    elif uniform:
        U = (B * H).exp() if n == 768 else (-arb(".60") / arb(768).sqrt()).exp()
    else:
        U = (-disk_scale(n) / arb(last).sqrt()).exp()
    top = arb(1) if anchored else t
    probs = [t * a / (1 - (1 - t + H) * a) for a in xs]
    if anchored:
        probs[0] = x / (1 - H * x) if d == 5 else x
    pair = case in ("5nine", "5ten", "5eleven")
    if pair:
        probs[1] = probs[0]
    if extract:
        probs[0] = t / 3
    if case == "3+":
        probs[0] = t / (2 + t)
    g = arb(1)
    for v in probs:
        g *= 1 - v
    a = 1 - g
    p = a / 2 if case == "3+" else 1 - g * sum(probs) / a
    require(0 < p and p < a and sum(probs) < 1 and (case != "3+" or p > probs[1]))
    lam = a / p
    mark = top * sum(v * v for v in (bs[1:] if dec else bs))
    low = 0
    data = []
    for radius, cutoff in intervals(n, uniform, U, wide):
        r = U if radius is None else arb(radius)
        require(r > low)
        if uniform:
            c = arb(cutoff) / 100
            require(c * n > J)
            T = uniform_tail(n, c, low, top * B, J, r0)
        else:
            J = last if not low else cutoff
            c = (J - 1) * H
            require(2 <= J <= last and (not low or J < n))
            T = tail(n, last, J, low, top * B)
        A = Comparison(H, p, r, J, c, uniform, lam)
        if uniform:
            A.r, A.R = r0, R0
        y, cap = A.majorant(T)
        data.append((A, y, T, cap))
        low = r
    vel = mesh = turn = arb(0)
    if extract:
        require(all(A.J > 8 for A, *_ in data))
        coef, peak = rotation(H, U, left, t, wide)
    for i, (A, y, T, _) in enumerate(data):
        yy = y[:]
        cap = arb(0)
        for _, w, _, v in data[i:]:
            cap = cap.max(v)
            yy = [a.max(b) for a, b in zip(yy, w + [w[-1]] * (len(yy) - len(w)))]
        pairs_bound = n * (n + 1) if uniform else last * (last - 1)
        zu, zh = A.changes(yy, mark, 2 * T * cap * pairs_bound, bs[dec])
        if t == 1 and not wide:
            # At the right endpoint these comparisons also cover the
            # translated-mean interpolation, including its mesh changes.
            full = sum(v * v for v in bs)
            _, linked = A.changes(yy, full, 2 * T * cap * pairs_bound, bs[0])
            for seq, limit in [(yy, 16), (zu, 26), (linked, 700)]:
                require(all(z < limit * arb("1.4") ** j for j, z in enumerate(seq)))
        mode = "inc" if inc else "dec" if dec else None
        if uniform:
            w, h = A.velocity(yy, zu, zh, xs, t, n, mode)
            if not extract:
                w = A.error(yy, zu, mark, bs[dec], U.max(1), xs, t, mode)
        else:
            yy, zu, zh = [z + [z[-1]] * (last - len(z)) for z in (yy, zu, zh)]
            w, h = A.velocity(
                yy, zu, zh, xs[1 + pair :] if anchored else xs, t, last - 1, mode
            )
        vel, mesh = vel.max(w), mesh.max(h)
        if extract:
            gain = sum(c * A.u**j for j, c in enumerate(coef))
            bound = ((U + A.u) * w / 2).min(U * (w - gain) + peak)
            turn = turn.max(bound)
    mu = t / (d - 1 + t) + t * bs[1] if inc else t * sum(bs)
    # For the two masses 1/4 the exact mean bound is 2/3.
    require(mu < (arb(".701") if wide else arb(2)/3))
    if uniform and not extract and d != 4:
        require(mu < arb(2)/3)
    main = -U.min(1) * (1 - mu).log() / 2 if uniform and not extract else arb(0)
    return U * vel, mesh, main, turn if extract else U * vel


def motion(job):
    n, last, case, steps, extra, wide = job
    ctx.prec = 256 + extra
    L = M = R = arb(0)
    left = arb(0)
    for i in range(1, steps + 1):
        right = arb(1) if i == steps else arb(i) / steps
        v, h, main, turn = box(n, last, case, left, right, wide)
        L += v / steps
        R += turn / steps
        M += (main + L).exp() * h / steps
        left = right
    L += main
    R += main
    k, b = (arb(".58"), arb(5)) if wide else initial(n, case)
    if not (L < 1 and R < 1 and R.sin() < k and M + arb(".01") < b):
        raise ArithmeticError(job, R.sin().str(7), M.str(7))
    return steps


def original_jobs(extra):
    for case in ("3-", "3+", "4"):
        yield 768, None, case, 64, extra
    for case in ("3+", "4"):
        yield 256, None, case, 64, extra
    for n in range(256, 768, 32):
        yield n, n + 32, "3-", 16, extra
    for n in range(64, 256, 4):
        for case in ("3", "4", "5free"):
            yield n, n + 4, case, 40 if case == "5free" else 12, extra
    for n in range(14, 64):
        for case in ("3", "4", "5", "5nine", "5ten", "5eleven", "6"):
            yield n, n + 1, case, 16, extra


def jobs(extra):
    for job in original_jobs(extra):
        yield (*job, False)
    for n in range(512, 768, 64):
        yield n, n + 64, "3-", 20, extra, True
    for case in ("3+", "4-", "4+", "5free"):
        yield 512, None, case, 64, extra, True
    for n in (768, 1536):
        for case in ("3-", "3+", "4"):
            yield n, None, case, 64, extra, True


def verify(workers, extra):
    ctx.prec = 640 + extra
    section_gap()
    ctx.prec = 128 + extra
    strong_gap()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        anchors = [(d, sign, extra) for d in (3, 4, 5, 9, 10) for sign in (-1, 1)]
        count = sum(pool.map(anchor, anchors))
        require(count == sum(2 * sum(i * (i + 1) for i in range(14, stop))
                             for stop in (32, 32, 32, 64, 64)))
        print("Anchor pairs", count, flush=True)
        disks = sum(pool.map(radius, [(i, extra, False) for i in range(14, 769)]))
        print("Radius boxes for orders 14 through 768", disks, flush=True)
        disks = sum(pool.map(radius, [(i, extra, True) for i in range(512, 1537)]))
        print("Extended radius boxes for orders 512 through 1536", disks, flush=True)
        count = sum(pool.map(motion, reversed(list(jobs(extra)))))
        print("Velocity boxes", count, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--extra-bits", type=int, default=0)
    args = parser.parse_args()
    require(args.extra_bits >= 0)
    verify(args.workers, args.extra_bits)
