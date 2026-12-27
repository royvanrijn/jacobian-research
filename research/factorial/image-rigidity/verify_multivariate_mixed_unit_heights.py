"""Rigorous interval comparisons for an increasing unit and two decreasing units."""

from fractions import Fraction as Q
from math import comb, prod
from multiprocessing import Pool

from flint import arb as R
from flint import ctx, fmpq_poly
from flint import fmpq as F

ctx.prec = 100
if not __debug__:
    raise RuntimeError("Run without -O")


def ball(t):
    return R(t.numerator) / t.denominator


def span(pair):
    return ball(pair[0]).union(ball(pair[1]))


def powers(v, count):
    term = R(1)
    for _ in range(count):
        term *= v
        yield term


def block(height, inv, d, e, rho, count):
    # Positive power sums divided by rho^j. d=0 denotes the increasing block.
    if height:
        total = [R(0)] * count
        for l in range(height):
            w = (
                (d / (height + (d - l) * e)) if d else 1 / (height - (l + 1) * e)
            ) / rho
            for i, t in enumerate(powers(w, count)):
                total[i] += t
        return total
    assert d in (0, 1)
    # Average the first two Taylor terms over the grid.
    first = (1 - 3 * inv if d else 1 + inv) / 2
    v = 1 / rho
    result = []
    for j in range(1, count + 1):
        err = R(0).union(j * (j + 1) * e**2 / (2 * (1 - e) ** (j + 2)))
        result.append(v * (1 + j * e * first + err))
        v *= inv / rho
    return result


def compare(L, a, b, er, zr, qr, count):
    # Compare V against B by (5), using the scale rho.
    e, z, q = map(span, (er, zr, qr))
    d = 2 if b == -1 else 1
    p = R(d) / a
    rho = d / (a - (a - 1 - d) * e)
    down = [(a, 1 / R(a), d)] if d == 2 else [(a, p, d), (b, q, d)]
    beta, alpha = [], []
    constant = 1 / (1 - e)
    pos = [R(0)] * count
    for h, inv, delta in down:
        for j in range(delta):
            beta.append(delta * inv / (1 - (1 - (delta - j) * inv) * e) / rho)
            alpha.append(delta * inv / (1 + (delta - j) * inv * e) / rho)
            constant *= (1 - (1 - (delta - j) * inv) * e) / (1 - j * inv * e)
        sums = block(h, inv, delta, e, rho, count)
        pos = [x + y for x, y in zip(pos, sums)]
    if d == 2:
        beta.reverse()
    neg = block(L, z, 0, e, rho, count)
    radius = 4 * (1 + z) * constant / ((1 - p) * (1 - (p if d == 2 else q)))
    k = [x + (-1 if j % 2 == 0 else 1) * y for j, (x, y) in enumerate(zip(pos, neg))]
    # a_i - a_{i-1} via removing a unit pole.
    delta = [R(1)]
    y = [R(1)]
    w, c = R(0), R(0)
    w0, c0 = R(0), R(0)
    last = R(0)
    h0, h1 = R(1), R(1)
    bound = R(0)
    length = count + 1
    for i in range(count):
        if i:
            dj = sum((k[j] - 1) * delta[i - j - 1] for j in range(i)) / i
            delta.append(dj)
            y.append(y[-1] + dj)
        # w = Y P, c = (1+z x) C, update through degree i
        w0 = beta[1] * w0 + y[i] + (z / (1 - e) / rho * y[i - 1] if i else 0)
        c0 = alpha[1] * c0 + (z / rho if i == 1 else int(i == 0))
        diff = w0 - c0 + (beta[0] - 1) * w - (alpha[0] - 1) * c
        w, c = w0 + beta[0] * w, c0 + alpha[0] * c
        if i:
            value = w - c
            if not value > 0:
                return -i
            if i >= 2 and not (
                diff * y[i - 2] > last * delta[i - 1]
                or (rho * value > radius * y[i - 1] and rho * last > radius * y[i - 2])
            ):
                return -i
            last = value
        # h1 = [t^i] P at the normalized scale.
        if i >= 2:
            # Formula (5) with s=i-1. Bound is the sum through s-1.
            K = pos[i - 2] + neg[i - 2]
            end = (bound + K * (1 + radius / (rho * h1))).upper()
            if end < count - 1:
                length = min(length, int(end.ceil().unique_fmpz()))
            bound += K
        h0 = beta[1] * h0 + (z / (1 - e) / rho if i == 0 else 0)
        h1 = beta[0] * h1 + h0
        if i >= length:
            return length
    return -count


def convolution(v, w, n):
    return [
        sum(v[t] * w[i - t] for t in range(max(0, i + 1 - len(w)), min(len(v), i + 1)))
        for i in range(n)
    ]


def geometric(v, u):
    x = R(0)
    out = []
    for t in v:
        x = t + u * x
        out.append(x)
    return out


def ratio(x, y, e):
    return 1 + (y - x) * e / (1 - y * e)


def series(L, a, b, e, q, j, steps, size):
    # Identity (6) in t=rho*x. Remove a largest weight of D_j
    # so we also have accurate first differences.
    d = 2 if b == -1 else 1
    rho = d / (a - (a + j * d - 1) * e)
    B = 1 + (j * d - 1) / R(a)
    down = [(a, 1 / R(a), d)] if d == 2 else [(a, 1 / R(a), 1), (b, q, 1)]
    count = size + j + 18
    D0 = R(1)
    weights = []
    unknown = False
    for h, v, r in down:
        for i in range(r * j):
            D0 *= ratio((i % r) * v, 1 + i * v, e)
        if h:
            inds = range(h + r * j - int(not weights))
            for l in inds:
                weights.append((v * r * a / d) * ratio(B, l * v, e))
        else:
            assert r == 1
            unknown = True
            for l in range(j):
                weights.append(v * a / d * ratio(B, 1 + l * v, e))
    if unknown:
        # l=0,...,b-1 in the second block
        u = 1 / rho
        k = []
        means = [R(1)]
        for t in range(1, 7):
            means.append(
                (1 - sum(comb(t + 1, l) * q ** (t - l) * means[l] for l in range(t)))
                / (t + 1)
            )
        for i in range(1, count):
            deg = 6 if i < 9 else 1
            err = R(0).union(
                comb(i + deg, deg + 1) * e ** (deg + 1) / (1 - e) ** (i + deg + 1)
            )
            k.append(
                u
                * (
                    sum(comb(i + l - 1, l) * e**l * means[l] for l in range(deg + 1))
                    + err
                )
            )
            u *= q / rho
        delta = [D0]
        for i in range(1, count):
            delta.append(sum(k[t] * delta[i - 1 - t] for t in range(i)) / i)
    else:
        delta = [D0] + [R(0)] * (count - 1)
    for w in weights:
        delta = geometric(delta, w)
    D = geometric(delta, 1)
    # A_s and polynomial corrections
    Z = [R(1)] + [R(0)] * (count - 1)
    correction = [R(0)] * count
    over = R(0)
    for s in range(1, j + 1):
        for h, v, r in down:
            for l in range(r):
                factor = ratio(l * v, ((s - 1) * r + l) * v, e)
                Z = geometric(
                    [x * factor for x in Z],
                    (v * r * a / d) * ratio(B, ((s - 1) * r + l) * v, e),
                )
        t = j - s
        poly = [steps[t]]
        for k in range(L - t):
            inv = 1 / (L - k * e)
            poly = convolution(poly, [1 + s * e * inv, inv / rho], len(poly) + 1)
        for k in range(1, t + 1):
            poly = convolution(poly, [(s + k) * e, 1 / rho], len(poly) + 1)
        correction = [x + y for x, y in zip(correction, convolution(poly, Z, count))]
        over += sum(x * (rho * a / d) ** k for k, x in enumerate(poly))
    # Divide by x+le once for each l in 1,...,j
    u = [x - y for x, y in zip(D, correction)]
    du = [x - y + z for x, y, z in zip(delta, correction, [R(0)] + correction)]
    for l in range(1, j + 1):
        v = u[1:]
        dv = du[1:]
        # The partial quotient bound following (7) encloses the
        # two highest coefficients without truncating to zero.
        v[-1] = rho**l * (R(0).union(D[-1]) - R(0).union(correction[-1]))
        dv[-1] = v[-1] - rho**l * (R(0).union(D[-2]) - R(0).union(correction[-2]))
        for i in range(len(v) - 2, -1, -1):
            v[i] = rho * (v[i] - l * e * v[i + 1])
            dv[i] = rho * (dv[i] - l * e * dv[i + 1])
        u, du = v, dv
    return rho, u, du, D, Z, over


def small(L, a, b, er, qr, N=140):
    e, q = span(er), span(qr)
    p = R(2 if b == -1 else 1) / a
    q0 = p if b == -1 else q
    z = 1 / R(L)
    radius = 4 * (1 + z) / ((1 - p) * (1 - q0))
    floor = min(
        (
            (z + R(32) / i)
            / prod(1 - e * (1 - v) - v * (1 - e) * (i - 1) / 32 for v in (p, q0))
        ).lower()
        for i in range(1, 33)
    )
    steps = [R(1)]
    last = R(0)
    for j in range(1, L + 1):
        info = series(L, a, b, e, q, j, steps, N if j == L else 1)
        steps.append(info[1][0])
        value = steps[j] * (1 - (L - j) * e / L) / steps[j - 1]
        if not (value > 0 and (last < floor or value > last)):
            return -j
        last = value
    rho, u, du, D, Z0, over0 = info
    r, v, dv, H, Z, over = series(L, a, b, e, q, L + 1, steps, N)
    k = L + 1
    change = 1 + e * r
    scale = R(1)
    old = R(0)
    for i in range(N + 1):
        if i >= L + 1:
            t = i + L
            eps = over * Z[t] / H[t]
            low = (-e * (k * (k + 1) // 2) * r * H[t + 1] / H[t]).exp() - eps
            tail = (r * (1 + z * e) + z) * low * H[t] / D[t] * scale * change**L
            if (
                low > 0
                and tail > radius
                and (-e * (L * k // 2) * rho * D[t + 1] / D[t]).exp()
                > over0 * Z0[t] / D[t]
            ):
                return i
        x = (1 + z * e) * v[i] + (z / r * v[i - 1] if i else 0)
        diff = (1 + z * e) * dv[i] + (z / r * dv[i - 1] if i else 0)
        f = x * scale / u[i]
        if not (x > 0 and u[i] > 0):
            return -1000 - i
        if not (
            last < floor
            or f > radius
            or f > last
            or (i and ((change - 1) * x + diff) * u[i - 1] > du[i] * old)
        ):
            return -100 - i
        last = f
        old = x
        scale *= change
    return -2000


def boxes():
    # 0 denotes an unbounded block. -1 denotes a single decrease of two.
    for L in [0, *range(2, 16)]:
        inc = Q(1, (L or 16) + 1)
        for a in range(3, 24):
            if inc + Q(4, a) > Q(1, 2):
                yield L, a, -1
        for a in range(2, 12):
            # If curvature forces b into a finite range for small L,
            # keep those heights distinct for the divided differences.
            gap = Q(1, 2) - inc - Q(1, a)
            finite = L in (2, 3, 4, 5) and gap > 0
            choices = (
                range(a, 1 + gap.denominator // gap.numerator)
                if finite
                else [0, *range(a, 16)]
            )
            for b in choices:
                if inc + Q(1, a) + Q(1, b or 16) > Q(1, 2):
                    yield L, a, b


def direct(L, a, b):
    # Compare the first block after removing one largest pole with
    # the increasing block in odd powers.
    h = L or 16
    p = Q(2 if b == -1 else 1, a)
    w = p / (1 + p / 15)
    v = Q(15, 14 * h)
    if w >= v and (a - 1) * w**3 >= h * v**3:
        return True
    if (
        w >= v
        and b > 0
        and (a - 1) * w**5 >= h * v**5
        and (a - 1) * w**3 + b / (b + Q(1, 15)) ** 3 >= h * v**3
    ):
        return True
    assert 2 <= L <= 5
    return False


def reciprocal_cells(lo, hi):
    mid = (lo + hi) / 2
    for x, y in [(lo, mid), (mid, hi)]:
        a = 1 / y
        b = 1 / x if x else None
        u = Q(1, -(-a.numerator // a.denominator))
        v = Q(1, b.numerator // b.denominator) if b else Q(0)
        if v <= u:
            yield v, u


def certify(case):
    L, a, b = case
    first = direct(*case)
    leaves = []

    def visit(e, z, q, n):
        if first:
            k = compare(L, a, b, e, z, q, 180)
        else:
            k = small(L, a, b, e, q, 115)
            if k == -2000:
                k = small(L, a, b, e, q, 220)
        if k > 0:
            leaves.append(k)
            return
        box = [e, z, q]
        i = max(range(3), key=lambda j: (box[j][1] - box[j][0]) * (1 if j == 0 else 2))
        if n >= 32 or box[i][1] == box[i][0]:
            raise ArithmeticError((case, k, box))
        for t in reciprocal_cells(*box[i]):
            box[i] = t
            visit(*box, n + 1)

    visit(
        (Q(0), Q(1, 15)),
        (Q(1, L),) * 2 if L else (Q(0), Q(1, 16)),
        (Q(1, b),) * 2 if b > 0 else (Q(0), Q(1, 16)) if b == 0 else (Q(0),) * 2,
        0,
    )
    return int(first), len(leaves), max(leaves)


def examples():
    # Supplementary checks. Use consecutive coefficient ratios
    # directly from the two exponent columns.
    def moment(j, rows):
        p = [F(1)]
        for k in range(j):
            c = F(j - k, k + 1)
            for x, y in rows:
                t = x * (j - k) + y * k
                if x < y:
                    c *= prod(range(t + 1, t + y - x + 1))
                else:
                    c /= prod(range(t + y - x + 1, t + 1))
            p.append(c * p[-1])
        return p

    def quotient(low, high):
        mu = []
        for i, x in enumerate(low):
            mu.append(x - sum(high[i - j] * v for j, v in enumerate(mu)))
        return mu

    cases = 0
    for L in [2, 3, 4, 5, 6, 16, 101]:
        for a, b in [(3, -1), (7, -1), (23, -1), (2, 2), (4, 6), (6, 113)]:
            for m in [15, 30]:
                ds = [(a, 2)] if b == -1 else [(a, 1), (b, 1)]
                rows = [(1, 0), (L, L + 1)] + [(h, h - d) for h, d in ds]
                p = moment(m, rows)
                low = moment(m - 1, rows)
                assert fmpq_poly(p).gcd(fmpq_poly(low)).degree() == 0
                g = prod(F(1, m * h - i) for h, d in ds for i in range(d))
                e = F(1, m)
                z = F(1, L)
                c0 = prod(
                    (h - (h - d + j) * e) / (h - j * e) for h, d in ds for j in range(d)
                ) / (1 - e)

                def Y(x, e=e, ds=ds, L=L):
                    return prod(
                        (h - j * e) / (h - j * e - d * x)
                        for h, d in ds
                        for j in range(h)
                    ) * prod((L - l * e) / (L - l * e + x) for l in range(L))

                def A(x, e=e, ds=ds):
                    return prod(
                        (h - j * e) / (h - j * e - d * x)
                        for h, d in ds
                        for j in range(d)
                    )

                assert Y(-e) / A(-e) == c0
                mu = quotient(low, p)
                yy = [Y(k * e) for k in range(m)]
                assert all(y * p[k] == low[k] for k, y in enumerate(yy))
                step = [R(1)]
                gamma = F(1)
                for j in range(m):
                    assert mu[j] == yy[0] * (g * L) ** j
                    if L <= 5 and j >= 1 and j <= L + 1:
                        if j <= L:
                            gamma *= 1 - (L - j) * z * e
                        v = series(L, a, b, R(e), R(F(1, b)), j, step, 80)[1][0]
                        assert v.contains(
                            yy[0] / gamma / (1 + e * z if j == L + 1 else 1)
                        ), (L, a, b, m, j, v, yy[0])
                        step.append(v)
                    yy = [
                        A(k * e) * (1 + z * (k + 1) * e) * (val - yy[0]) / ((k + 1) * e)
                        for k, val in enumerate(yy[1:])
                    ]
                    if j == 0:
                        for k, result in enumerate(yy):
                            t = (k + 1) * e
                            C = prod(
                                1 / (1 - t * d / (h + (d - l) * e))
                                for h, d in ds
                                for l in range(d)
                            )
                            B = (1 + z * t / (1 - e)) * prod(
                                1 / (1 - t * d / (h - (h - d + l) * e))
                                for h, d in ds
                                for l in range(d)
                            )
                            assert (
                                result
                                == A(-e) * (Y(t - e) / Y(-e) * B - (1 + z * t) * C) / t
                            )
                cases += 1
    assert cases == 84
    print(cases, "exact gcds, recurrence checks and first-step identities")


if __name__ == "__main__":
    examples()
    cases = sorted(boxes(), key=lambda t: (t[2] != 0, direct(*t), t[0], t[1], t[2]))
    total = [[0, 0, 0], [0, 0, 0]]
    with Pool(5) as pool:
        for i, (tag, n, k) in enumerate(pool.imap_unordered(certify, cases), 1):
            t = total[tag]
            t[0] += 1
            t[1] += n
            t[2] = max(t[2], k)
            if i % 50 == 0:
                print(i, total, flush=True)
    print("blocks, terminal intervals, largest cutoff")
    print("divided differences", total[0])
    print("logarithmic derivative", total[1])
