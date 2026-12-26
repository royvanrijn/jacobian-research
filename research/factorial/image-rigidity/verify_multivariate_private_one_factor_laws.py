"""Factor laws for one private unit (python-flint 0.9.0)."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor

from flint import arb, ctx

from verify_multivariate_private_one_root_flow import require


def inv(d):
    require(d > 0)
    return 1 / d


def sums(y):
    out = []
    b = arb(0)
    for x in y:
        b += x
        out.append(b)
    return out


class Bound:
    """Truncated positive resolvent. Last entry begins the prescribed tail."""

    def __init__(self, H, p, u, J, c, uniform, lam):
        self.H, self.p, self.u, self.J = H, p, u, J
        self.C = u * lam * (1 - p)
        self.D = u * (1 - lam)
        self.lam = lam
        self.d = [(j * H).min(c) for j in range(J)] + [c]
        self.r, self.R = (arb("1.35"), arb("1.42")) if uniform else (arb(1), arb(1))
        self.uniform = uniform
        self.di = [inv(1 - p * x) for x in self.d]

    def res(self, y, r):
        a = [0] * len(y)
        a[-1] = y[-1] * inv(1 - self.p * (self.d[-1] + r))
        for j in reversed(range(self.J)):
            a[j] = (y[j] + self.p * a[j + 1]) * self.di[j]
        return a

    def solve(self, f, r, end=0):
        J, p, H, C = self.J, self.p, self.H, self.C
        # For finite comparisons, the last entry is the boundary.
        L = J if self.uniform else J - 1
        M, P, Q = [[arb(0)] * (L + 1) for _ in range(3)]
        rat = [
            arb(1) if self.uniform or self.u < 1 else (1 - arb(j) * H / (1 + H)).max(arb(".6"))
            for j in range(L + 1)
        ]
        M[L] = inv(1 - p * (self.d[L] + r))
        Q[L] = 0 if self.uniform else M[L] * p * end * self.di[L]
        if self.uniform:
            margin = r - C * M[L] - self.D - H * r / (r - 1)
            f[L] += 10 * (f[L + 1] + 1) * inv(margin) + end
        for j in reversed(range(L)):
            v = inv(1 - p * self.d[j] - p * C * M[j + 1])
            P[j] = p * (P[j + 1] + H * M[j + 1]) * v
            M[j] = v * (1 + p * M[j + 1] * self.D) + P[j]
            P[j] *= rat[j]
            Q[j] = p * (Q[j + 1] + M[j + 1] * f[j + 1]) * v
        y = [f[0]]
        b = arb(0)
        for j in range(L):
            a = M[j] * y[j] + P[j] * b + Q[j]
            b = rat[j] * b + y[j]
            y.append(f[j + 1] + C * a + self.D * y[j] + H * b)
            require(y[j + 1] > y[j])
        if self.uniform:
            pref = (b + y[L]).max(y[L] * r / (r - 1))
            require(r * y[L] > f[L + 1] + (C * M[L] + self.D) * y[L] + H * pref)
        else:
            y.append(y[-1] + end)
        return y

    def majorant(self, T):
        f = [arb(1)] + [(1 - self.u).max(0) + arb("1e-8")] * (self.J + 1)

        def trial(end):
            y = self.solve(f[:], self.r, end)
            return y, 1 + self.lam * self.u * self.p * self.res(y, self.r)[0]

        y, cap = trial(0)
        if not self.uniform and not (y[-1] > T * cap):
            y, cap = trial(2 * T * cap)
        require(y[-1] > T * cap)
        return y, cap

    def changes(self, y, mark, T2, B):
        J, p, r, R = self.J, self.p, self.r, self.R
        a = self.res(y, r)
        wa = [v + d * w for v, d, w in zip(a[1:] + [r * a[-1]], self.d, a)]
        ma = [j * v for j, v in enumerate(a)]
        require(not self.uniform or R * J > r * (J + 1))
        da = [mark * x + p * (B * v + w) for x, v, w in zip(a, self.res(wa, r), self.res(ma, R))]
        b = sums(y)
        if self.uniform:
            b[-1] = b[-1].max(y[-1] * r / (r - 1))
        zu = self.solve(
            [arb(0)] + [(1 - p) * self.lam * x + (1 - self.lam) * v for x, v in zip(a, y)], R
        )
        zh = self.solve([arb(0)] + [v + self.C * w for v, w in zip(b, da)], R, T2)
        require(zh[-1] > T2)
        return zu, zh

    def reference(self, y, zu, t):
        H = self.H
        U = (arb(".51") * H).exp()
        p = t / (2 + t)
        r = t / (149 - H)  # residual mass 1/150

        def error(z, ratio):
            a = [0] * (self.J + 1)
            a[-1] = z[self.J] * inv(1 - r * (self.d[-1] + ratio))
            for j in reversed(range(self.J)):
                a[j] = (z[j] + r * a[j + 1]) / (1 - r * self.d[j])

            def w(v):
                return [v[j + 1] + self.d[j] * v[j] for j in range(len(v) - 1)]

            b = w(a)
            return [
                p * H * (j * z[j] + (z[j] + z[j + 1]) / 2) + r * (a[j] + 2 * b[j] + v)
                for j, v in enumerate(w(b))
            ]

        M = inv(1 - p * U)
        Q = U * (1 - p) * M
        Qd = (1 - p) * M * M
        ey, eu = error(y, self.r), error(zu, self.R)
        d = e = total = arb(0)
        cost = inv(4 * (1 + (t - arb(1) / 64).max(0) / 2) * (1 - (U - 1) / 2) ** 2)
        a = arb(".5")
        sy, su = sums(y), sums(zu)
        L = 14
        for j in range(L):
            v = Q * d + M * (U * ey[j] + H * sy[j])
            e = Q * e + M * ((1 - p) * d + p * v + ey[j] + U * eu[j] + H * su[j])
            d = v
            total += e
            k = j + 1
            cost += (
                a
                * (total + H * (arb(k * (2 * k + 1)) / 6 + (k + t * k * (k + 1) / 2) / 2) * su[k])
                / (k + 1)
            )
            a *= t / 2
        cost += a * (L + 1) * Qd * Q**L * inv(1 - t / 2 * Q * (L + 2) / (L + 1))
        for j in range(L + 1, 97):
            cost += a * su[j] / (j + 1)
            a *= t / 2
        return cost

    def velocity(self, y, zu, zh, xs, t, n, inc=None, copies=1):
        J, H = (self.J if self.uniform else n), self.H
        if self.uniform:
            y, zu, zh = [
                z + [z[-1] * ratio**j for j in range(1, 97 - J)]
                for z, ratio in ((y, self.r), (zu, self.R), (zh, self.R))
            ]
            J = 96
        vs = [arb(0), arb(0)]
        sy, su, sh = map(sums, (y, zu, zh))
        wy, wu, wh = sy, su, sh
        if not self.uniform:

            def weighted(z):
                out = [z[0]]
                for j in range(1, J + 1):
                    out.append(z[j] + (1 - arb(j) / (J + 1)) * out[-1])
                return out

            wy, wu, wh = map(weighted, (y, zu, zh))
            weighted2 = sums([j * (j + 1) * v for j, v in enumerate(y)])
        for i, x in enumerate(xs):
            if 0 < i < copies:
                continue
            mult = copies if i == 0 else 1
            mode = inc if i == 0 else None
            B = x / (1 - x)
            a, b = B, arb(1)
            u1 = u2 = h1 = h2 = arb(0)
            mesh = 0 if mode == "dec" else B**2
            for j in range(1, J + 1):
                b *= x / (1 - x * (((0 if mode == "dec" else 1) + t * j) * H).min(1))
                u1 += a * zu[j] / (j + 1)
                u2 += b * wu[j] / (j + 1)
                h1 += a * zh[j] / (j + 1)
                h2 += b * wh[j] / (j + 1)
                mesh += (
                    (b if mode == "dec" else a)
                    * (
                        B * ((0 if mode == "dec" else j) + t * j * (j + 1) / 2) * wy[j]
                        + (
                            arb(j * (2 * j + 1)) / 6 * sy[j]
                            if self.uniform
                            else (j * (j + 1) * sy[j] - weighted2[j]) / 2
                        )
                    )
                    / (j + 1)
                )
                a *= t * B
                b *= t
            vs[0] += mult * (
                self.reference(y, zu, t) if mode == "inc" else u2 if mode == "dec" else u1.max(u2)
            )
            vs[1] += mult * (
                (h1 if mode == "inc" else h2 if mode == "dec" else h1.max(h2))
                + mesh
                - (x if mode == "dec" else (B + x) / 2)
            )
            if self.uniform:
                # Geometric bound starting with the first omitted term.
                v = self.R * inv(1 - t * B * self.R)
                w = self.r * (J + 2) ** 2 / (J + 1) ** 2
                vs[0] += mult * a * v * zu[J]
                vs[1] += (
                    mult * a * (v * zh[J] + w * inv(1 - t * B * w) * (B + 1) * (J + 1) ** 2 * y[J])
                )
        return vs


def boundary(n, K, low, q, uniform):
    if uniform:
        c = K * n / (n + 1)
        D = 1 / (1 - c) - q / (1 - q / n)
        l = ((1 - c) / (low * (1 - q / n))).log() + D / (2 * n)
        rate = (c * c - l.max(0) ** 2 / D) / 2
        require(D > 0 and (rate + K * arb("1.35").log()) * n > 3)
        base = (
            (n + 1)
            / low
            * (c / 2 - rate * n - rate.min(0) - (n * K - 33) * arb("1.35").log()).exp()
        )
        ratio = (1 - c) / (low * (1 - q / n))
        if ratio < 1:
            better = (
                ratio
                / (1 - ratio) ** 2
                / (n * low)
                * (c / 2 - c * c * n / 2 - (n * K - 33) * arb("1.35").log()).exp()
            )
            require((c * c / 2 + K * arb("1.35").log()) * n > 1)
            base = base.min(better)
        return base

    def tail(m):
        d = arb(1)
        for i in range(1, K):
            d *= (m - i) / arb(m)
        total = arb(0)
        for i in range(1, m - K + 1):
            d *= (m - K - i + 1) / (low * (m - q * i))
            total += i * d
        return total / (m * low)

    return tail(n).max(tail(n + 1))


def box(n, t, radii, uniform, mode):
    inc = mode if mode in ("inc", "dec") else None
    S = arb(17) / 50
    H = arb(1) / n
    xs = [arb(1) / 3, S - arb(1) / 3] if inc else [arb(1) / 4, S - arb(1) / 4]
    copies = 1
    if mode == 6:
        xs = [arb(1) / 6] * 2 + [arb(1) / 15]
        copies = 2
    elif mode == 12:
        xs = [arb(1) / 12] * 5 + [arb(1) / 30]
        copies = 5
    elif mode == 40:
        xs = [arb(1) / 40] * 20
        copies = 20
    Bs = [x / (1 - x) for x in xs]
    B = sum(x / (1 - (1 + H) * x) for x in xs) if copies > 1 else sum(Bs)
    U = (B * H).exp()
    g = arb(1)
    probs = [t * x / (1 - (1 - t + H) * x) for x in xs]
    top = t if uniform else arb(1)
    if inc == "dec":
        probs[0] = top / 3
    if inc == "inc":
        probs[0] = top / (2 + top)
    for v in probs:
        g *= 1 - v
    a = 1 - g
    p = a / 2 if inc == "inc" else 1 - g * sum(probs) / a
    require(0 < p and p < 1 and a < 1 and p < a)
    lam = a / p
    if inc == "inc":
        require(probs[1] < p)
    mark = top * sum(v * v for v in (Bs[1:] if inc == "dec" else Bs))
    data = []
    low = 0
    for radius, cutoff in radii:
        r = U if radius == 1 else arb(radius)
        J = 33 if uniform else (n + 1 if low == 0 else (n * cutoff + 99) // 100)
        c = arb(cutoff) / 100 if uniform else (J - 1) * H
        if uniform:
            require(c * n > J)
        T = arb(0) if not low else boundary(n, c if uniform else J, low, top * B, uniform)
        A = Bound(H, p, r, J, c, uniform, lam)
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
        zu, zh = A.changes(yy, mark, 2 * T * cap * n * (n + 1), Bs[inc == "dec"])
        if not uniform:
            yy, zu, zh = [z + [z[-1]] * (n + 1 - len(z)) for z in (yy, zu, zh)]
        if inc and not uniform:
            vel.append(A.velocity(yy, zu, zh, xs[1:], t, n, False))
        else:
            vel.append(A.velocity(yy, zu, zh, xs, t, n, inc, copies))
    vu = vh = arb(0)
    for a, b in vel:
        vu = vu.max(a)
        vh = vh.max(b)
    return vu * U, vh


def scalar():
    """Large-order gap. Check the numerical strict inequalities with Arb."""
    a = arb
    w, k = a(".43"), a(".37")
    f = (1 + w * w).sqrt()
    require(k * f + a("3.5") / 150 < w)
    b = a("1.81")
    require((1 - w * w - a(".29") * f * f) / (1 - a(".29") ** 2) > a(".4"))
    require(1 - w * b + b * b * a(".77") / 16 < a(".4"))
    require(a("1.55") ** 2 * 256 > a("1.54") ** 2 * 257)
    r = a("1.29") * a("2.7") * f * (a(257) / 256).sqrt() / ((1 - w * b) * 16 + b * b * a(".77"))
    require(r.max(150 * f / 256) * a(".004").exp() < a(".65"))
    require(a(".004").exp() < a("1.005"))
    require(a("1.005") * (a("1.005") * k * a(".65") + a("3.5") / 256) < a(".26"))
    require(a("2.16") ** 2 + a("2.16") ** 3 / 96 + a("2.16") / 16 + b.atan() < 2 * a.pi())
    require(a("2.16") ** 2 * 256 > a("2.15") ** 2 * 257)
    for lower, upper, radius, frac in [
        (".8", a.pi() / 2, ".36", ".52"),
        (".5", a(".8"), ".45", ".64"),
        (".25", a(".5"), ".60", ".67"),
        (".2", a(".25"), ".75", ".68"),
        ("0", a(".2"), ".81", ".69"),
    ]:
        r, c = a(radius), a(frac)
        if lower != ".8":
            require((1 - r) ** 2 > r * upper**2)
        ratio = (1 + r) / (2 * r.sqrt() * (upper / 2).cos())
        require(c * c * (1 + ratio * ratio) < 1)
        sine = a(lower).sin() if lower != "0" else a(".99") * a("2.15") / 16
        require(128 * (1 - a(".38") / c) * r * sine > a("1.38") * a("1.36") / r + a("3.55"))
    require(a(".2").sin() > a(".198"))


def motion(n, mode, uniform):
    # The final radius 1 denotes the Enestrom-Kakeya upper bound.
    if mode == "dec":
        bins = (
            [(".4", 100), (".62", 60), (".8", 38), (".91", 25), (1, 14)]
            if uniform
            else [(".46", 100), (".67", 60), (".84", 40), (1, 19)]
        )
    elif mode == "inc":
        bins = [(".58", 100), (1, 32)] if uniform else [(".60", 100), (1, 38)]
    elif mode in (6, 12, 40):
        bins = (
            [(".42", 100), (".65", 60), (".85", 38), (1, 17)]
            if uniform
            else [(".45", 100), (".68", 60), (".84", 40), (1, 27)]
        )
    elif uniform:
        bins = [(".5", 100), (".8", 50), (1, 24)]
    else:
        bins = [(".66" if n < 24 else ".62", 100), (1, 36)]
    steps = 128 if uniform or n < 24 else 32
    if mode in ("inc", "dec") and not uniform:
        steps = 1
    L = M = arb(0)
    for i in range(1, steps + 1):
        alpha, beta = box(n, arb(i) / steps, bins, uniform, mode)
        L += alpha / steps
        M += L.exp() * beta / steps
    require(L < 1)
    if uniform:
        k, b = ".37", "3.5"
    elif mode in ("inc", "dec"):
        k, b = ".1", "5"
    elif n < 24:
        k, b = ".56", "2.75"
    else:
        k, b = ".5", "3.1"
    require(L.sin() < arb(k) and M < arb(b))
    return steps


def block(job):
    n, extra = job
    ctx.prec = 512 + extra
    count = 0
    for mode in (None, "inc", "dec", 6, 12, 40):
        try:
            count += motion(n, mode, n == 256)
        except ArithmeticError as error:
            raise ArithmeticError((n, mode)) from error
    return count


def verify(extra, workers):
    ctx.prec = 512 + extra
    scalar()
    jobs = [(n, extra) for n in range(256, 13, -1)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        count = sum(pool.map(block, jobs))
    require(count == 4 * (10 * 128 + 232 * 32) + 242 * 2 + 6 * 128)
    print("All motion comparisons passed", count)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--extra-bits", type=int, default=0)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    verify(args.extra_bits, args.workers)
