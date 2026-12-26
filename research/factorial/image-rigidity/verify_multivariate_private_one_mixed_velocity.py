"""Arb bounds for the mixed limiting velocity comparison (python-flint 0.9.0)."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor

from flint import arb, ctx

from verify_multivariate_private_one_factor_laws import Bound, boundary, inv, sums
from verify_multivariate_private_one_root_flow import require


class Comparison(Bound):
    """Reuse the positive resolvent, adjusting the geometric continuation."""

    def solve(self, f, r, end=0):
        if self.uniform:
            # Replace just the additive slack at J. The inherited solver
            # checks the actual tail inequality independently of the choice.
            J = self.J
            m = inv(1 - self.p * (self.d[J] + r))
            margin = r - self.C * m - self.D - self.H * r / (r - 1)
            f[J] += (arb("1.1") * (f[J + 1] + arb(".25")) - 10 * (f[J + 1] + 1)) * inv(
                margin
            )
        return super().solve(f, r, end)

    def reference(self, y, zu, t):
        # The old single-row u estimate is unused. We keep its h estimate.
        return arb(0)

    def error(self, y, zu, mark, beta, U, xs, t, mode):
        """Cost of replacing the divided difference by the limiting one."""
        H, J, p, lam = self.H, self.J, self.p, self.lam
        C = lam * (1 - p)
        A0 = Bound(arb(0), p, arb(1), J, arb(0), True, lam)
        require(1 - lam + C * inv(1 - p * self.R) < self.R)

        def T(z, r):
            a = A0.res(z, r)
            return [C * v + (1 - lam) * w for v, w in zip(a, z)]

        def inverse(f, r, E):
            # z[i+1] = T(z)[i] + f[i] plus E at i=J-1
            L = J
            M = [arb(0)] * (L + 1)
            Q = M[:]
            M[L] = inv(1 - p * r)
            f[L - 1] += E
            for j in reversed(range(J)):
                v = inv(1 - p * C * M[j + 1])
                M[j] = v * (1 + p * M[j + 1] * (1 - lam))
                Q[j] = p * v * (Q[j + 1] + M[j + 1] * f[j])
            z = [arb(0)]
            for j in range(L):
                z.append(f[j] + C * (M[j] * z[j] + Q[j]) + (1 - lam) * z[j])
                require(z[j + 1] > z[j])
            require(z[-1] > E)
            return z

        def discrepancy(z, r, ratio):
            a = self.res(z, r)
            wa = [v + d * w for v, d, w in zip(a[1:] + [r * a[-1]], self.d, a)]
            ma = [j * v for j, v in enumerate(a)]
            require(ratio * J > r * (J + 1))
            return [
                (U - 1) * g + C * U * H * (mark * w + p * (beta * v + h))
                for g, w, v, h in zip(T(z, r), a, self.res(wa, r), self.res(ma, ratio))
            ]

        y0 = discrepancy(y, self.r, self.R)
        y1 = discrepancy(zu, self.R, arb("1.49"))
        ds = inverse([x + H * b for x, b in zip(y0, sums(y))], self.r, y[J] + 1)
        es = inverse(
            [
                (x + v) / U + w + H * b
                for x, v, w, b in zip(y0, T(ds, self.r), y1, sums(zu))
            ],
            self.R,
            zu[J] + 3 * J,
        )
        cost = arb(0)
        for i, x in enumerate(xs):
            B = x / (1 - x)
            a, b = B, arb(1)
            vs = arb(0)
            for j in range(1, J):
                if i == 0 and mode == "dec":
                    b *= x * inv(1 - x * t * j * H)
                    vs += (
                        b
                        * (
                            sum(es[: j + 1])
                            + H
                            * (arb(j * (2 * j + 1)) / 6 + B * t * j * (j + 1) / 2)
                            * sum(zu[: j + 1])
                        )
                        / (j + 1)
                    )
                    b *= t
                else:
                    vs += (
                        a
                        * (
                            sum(es[: j + 1])
                            + H
                            * (arb(j * (2 * j + 1)) / 6 + B * (j + t * j * (j + 1) / 2))
                            * sum(zu[: j + 1])
                        )
                        / (j + 1)
                    )
                a *= t * B
            cost += vs + a * (zu[J] + 3 * J) * self.R * inv(1 - t * B * self.R)
        return cost


def box(n, t, radii, d, kind):
    uniform = n == 256
    S = arb(3) / 8
    H = arb(1) / n
    x = 1 / arb(min(d, 5))
    xs = [x, S - x]
    Bs = [z / (1 - z) for z in xs]
    B = sum(z / (1 - (1 + H) * z) for z in xs) if d >= 5 else sum(Bs)
    U = (B * H).exp()
    g = arb(1)
    probs = [t * z / (1 - (1 - t + H) * z) for z in xs]
    top = t if uniform else arb(1)
    if kind == "dec":
        probs[0] = top / d
    if kind == "inc":
        probs[0] = top / (d - 1 + top)
    if d >= 5 and not uniform:
        for i in range(2 if d == 11 else 1):
            probs[i] = xs[i] / (1 - H * xs[i])
    for v in probs:
        g *= 1 - v
    a = 1 - g
    require(a > 0 and sum(probs) < 1)
    p = a / 2 if kind == "inc" else 1 - g * sum(probs) / a
    require(p > 0 and p < a and (kind != "inc" or p > probs[1]))
    lam = a / p
    mark = top * sum(v * v for v in (Bs[1:] if kind == "dec" else Bs))
    data = []
    low = 0
    for radius, cutoff in radii:
        r = U if radius == 1 else arb(radius)
        J = 24 if uniform else (n + 1 if low == 0 else (n * cutoff + 99) // 100)
        c = arb(cutoff) / 100 if uniform else (J - 1) * H
        if uniform:
            require(c * n > J)
        T = (
            arb(0)
            if not low
            else boundary(n, c if uniform else J, low, top * B, uniform)
        )
        if uniform:
            # boundary uses index 33. Move the geometric comparison to J.
            T *= arb("1.35") ** (J - 33)
        A = Comparison(H, p, r, J, c, uniform, lam)
        y, cap = A.majorant(T)
        data.append((A, y, T, cap))
        low = r
    vel = []
    for i, (A, y, T, cap) in enumerate(data):
        yy = y[:]
        for _, w, _, _ in data[i + 1 :]:
            yy = [a.max(b) for a, b in zip(yy, w + [w[-1]] * (len(yy) - len(w)))]
        cap = arb(0)
        for k in data[i:]:
            cap = cap.max(k[-1])
        zu, zh = A.changes(yy, mark, 2 * T * cap * n * (n + 1), Bs[kind == "dec"])
        if not uniform:
            yy, zu, zh = [z + [z[-1]] * (n + 1 - len(z)) for z in (yy, zu, zh)]
            vel.append(
                A.velocity(
                    yy, zu, zh, [S - 4 / arb(11)] if d == 11 else xs[1:], t, n, False
                )
            )
        else:
            orig = A.velocity(yy, zu, zh, xs, t, n, kind)
            err = A.error(yy, zu, mark, Bs[kind == "dec"], U, xs, t, kind)
            vel.append((err, orig[1]))
    mu = (t / (d - 1 + t) + t * Bs[1]) if kind == "inc" else t * sum(Bs)
    require(mu < arb(2) / 3)
    v = h = arb(0)
    for a, b in vel:
        v = v.max(a)
        h = h.max(b)
    return v * U, h, -(1 - mu).log() / 2 if uniform else 0


def bins(n, d, kind):
    if d == 3 and kind == "dec":
        if n <= 30:
            return [(".48", 100), (".68", 60), (".89", 35), (1, 22)]
        if n <= 65:
            return [(".46", 100), (".67", 60), (".84", 40), (1, 19)]
        if n <= 120:
            return [(".43", 100), (".63", 60), (".80", 38), (".91", 25), (1, 14)]
        return [
            (".37", 100),
            (".55", 60),
            (".7", 40),
            (".8", 29),
            (".9", 18),
            (".95", 14),
            (1, 10),
        ]
    if n <= 65:
        return [(".45", 100), (".68", 60), (".84", 40), (1, 25)]
    return [(".4", 100), (".6", 60), (".8", 36), (".9", 23), (1, 14)]


def scalar():
    """Large-order gap for the two additional choices of constants."""
    a = arb
    w = a(".465")
    f = (1 + w * w).sqrt()
    b = a("1.81")
    require((1 - w * w - a(".29") * f * f) / (1 - a(".29") ** 2) > a(".4"))
    require(1 - w * b + b * b * a(".77") / 16 < a(".4"))
    require(2 * a(".77") * b / 16 < w)
    require(a("1.55") ** 2 * 256 > a("1.54") ** 2 * 257)
    r = (
        a("1.29")
        * a("2.7")
        * f
        * (a(257) / 256).sqrt()
        / ((1 - w * b) * 16 + b * b * a(".77"))
    )
    require(r.max(150 * f / 256) < a(".77"))
    require(a(".77") * a(".004").exp() < a(".78"))
    require(a(".004").exp() < a("1.005"))
    X, Y = a("1.8"), a(".34")
    rate = a(".996")
    require(a(256) / 257 > rate and Y + 256 * Y**2 / (2 * (257 - X) ** 2) < a(".35"))
    require((1 - (-rate * X).exp()) / rate + Y * (a(".35") - rate * X).exp() < 1)
    require((1 + Y * Y) / 2 + X * X / 514 + X**3 / (3 * (257 - X)) < a(".58"))
    require(X * a(".58") * (Y + a(".58") / 257).exp() < a("1.49"))
    require(a("1.49") / (1 - 2 * a("1.49") / (256 * a(".36"))) < a("1.58"))
    require(a(".2").sin() > a(".198"))
    for k, b in [(a(".41"), a("1.6")), (a(".30"), a(4))]:
        require(k * f + b / 150 < w)
        require(a("1.005") * (a("1.005") * k * a(".78") + b / 256) < Y)
        p, q = k + a(".01"), b + a(".05")
        require(k * a("1.005") ** 2 < p and b * a("1.005") < q)
        for lower, upper, radius, frac in [
            ("1.2", a.pi() / 2, ".36", ".60"),
            (".8", a("1.2"), ".36", ".58"),
            (".5", a(".8"), ".45", ".64"),
            (".25", a(".5"), ".60", ".67"),
            (".2", a(".25"), ".75", ".68"),
            ("0", a(".2"), ".81", ".69"),
        ]:
            r, c = a(radius), a(frac)
            if r > a(".36"):
                require((1 - r) ** 2 > r * upper**2)
            sine = a(lower).sin() if lower != "0" else a(".99") * a("2.15") / 16
            ratio = (1 + r) / (2 * r.sqrt() * (upper / 2).cos())
            if lower == "1.2":
                ratio = ((1 - r * r) / (2 * r * sine)).max(1)
            require(c * c * (1 + ratio * ratio) < 1)
            require(128 * (1 - p / c) * r * sine > (1 + p) * a("1.58") / r + q)


def motion(n, d, kind):
    radii = bins(n, d, kind)
    steps = 128 if n == 256 else 32 if d == 5 else 8
    L = M = arb(0)
    for i in range(1, steps + 1):
        err, h, main = box(n, arb(i) / steps, radii, d, kind)
        L += err / steps
        M += (main + L).exp() * h / steps
    L += main
    if n < 256:
        k, b = ".32", "4.2"
    elif d == 3:
        k, b = (".41", "1.6") if kind == "dec" else (".30", "4")
    else:
        k, b = ".37", "3.5"
    require(L < 1 and L.sin() < arb(k) and M < arb(b))
    return steps


def block(job):
    n, extra = job
    ctx.prec = 640 + extra
    count = 0
    cases = [(3, "dec"), (3, "inc"), (4, "dec"), (4, "inc"), (5, None)]
    if n < 256:
        cases.append((11, None))
    for d, kind in cases:
        try:
            count += motion(n, d, kind)
        except ArithmeticError as error:
            raise ArithmeticError((n, d, kind)) from error
    return count


def verify(workers, extra):
    ctx.prec = 640 + extra
    scalar()
    jobs = [(n, extra) for n in range(256, 13, -1)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        count = sum(pool.map(block, jobs))
    require(count == 242 * (5 * 8 + 32) + 5 * 128)
    print("Both scalar comparisons and all motion boxes passed", count)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--extra-bits", type=int, default=0)
    args = parser.parse_args()
    verify(args.workers, args.extra_bits)
