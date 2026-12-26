"""Interval bounds for the fully shared reciprocal series. CPython 3.12, python-flint 0.9.0."""

from argparse import ArgumentParser
from fractions import Fraction
from math import prod

from flint import arb, ctx
from verify_multivariate_shared_hermite_motion import require


def gap():
    # Upper bounds on the initial heights from the Hermite matrix.
    # A positive pivot sequence tests the exact tridiagonal matrix.
    for m in range(14, 101):
        x = Fraction(181, 100) if m <= 35 else Fraction(19, 10)
        v = x
        for i in range(1, m):
            v = x - Fraction(i, m) / v
            require(v > 0)
    # Affine majorant of the reversed critical-point matrix.
    for N, b, k in [(15, 6, 11), (36, 8, 32), (101, 11, 32)]:
        x = 2 - Fraction(b, N)
        v = x
        for i in range(2, k + 1):
            v = x - (1 - Fraction(i, 2 * N)) ** 2 / v
            require(v > 0)
        require(v > 1 and 3 * (k + 1) >= 4 * b)
    require(2 * 49 * 14 * 100 + 49**2 < 14 * 100**2)
    require(
        2 + Fraction(4, 5) * 14 / 15 + Fraction(49 * 12, 200 * 14 + 49)
        > Fraction(29, 10)
    )


def smoke():
    """Rational checks of the Newton coefficients at both signs of a gap."""
    for m in (1, 2, 14, 15):
        h = Fraction(1, m)
        l = Fraction(1, 6)
        for sign, c, nu in [
            (1, Fraction(2, 3), Fraction(1, 3)),
            (-1, Fraction(1, 3), 0),
        ]:
            for k in range(m + 1):
                direct = (
                    2
                    * l
                    * h
                    * (
                        (nu + c * k) / (1 + sign * l * l * (nu + c * k) * h)
                        - nu / (1 + sign * l * l * nu * h)
                    )
                )
                series = sum(
                    2
                    * (-sign * l) ** (j - 1)
                    * c**j
                    * prod(l * h * (k - i) for i in range(j))
                    / prod(1 + sign * l * l * (nu + c * i) * h for i in range(j + 1))
                    for j in range(1, k + 1)
                )
                require(direct == series)


class Jet:
    """Value, two Euler derivatives in t, and one ordinary derivative in v."""

    def __init__(self, x, d=0, q=0, b=0):
        self.x = x
        self.d = d
        self.q = q
        self.b = b

    def __add__(a, b):
        if not isinstance(b, Jet):
            b = Jet(b)
        return Jet(a.x + b.x, a.d + b.d, a.q + b.q, a.b + b.b)

    __radd__ = __add__

    def __mul__(a, b):
        if not isinstance(b, Jet):
            b = Jet(b)
        return Jet(
            a.x * b.x,
            a.d * b.x + a.x * b.d,
            a.q * b.x + 2 * a.d * b.d + a.x * b.q,
            a.b * b.x + a.x * b.b,
        )

    __rmul__ = __mul__

    def inv(a):
        require(a.x > 0)
        w = 1 / a.x
        return Jet(w, -w * w * a.d, 2 * w**3 * a.d * a.d - w * w * a.q, -w * w * a.b)

    def exp(a):
        w = a.x.exp()
        return Jet(w, w * a.d, w * (a.q + a.d * a.d), w * a.b)

    def __sub__(a, b):
        return a + b * (-1)

    def __rsub__(a, b):
        return b + a * (-1)

    def __truediv__(a, b):
        return a * (b.inv() if isinstance(b, Jet) else 1 / b)


def remainder(t, v, low, high):
    t = Jet(t, t, t)
    v = Jet(v, 0, 0, 1)
    lo, hi = arb(low) / 100, arb(high) / 100
    dd = (2 * lo - 1).max(0)
    var = (1 - dd**2) / 8
    sd = hi.min((2 * var).sqrt())
    m = t * arb("0.25") + hi * v
    return (
        hi * v
        + t * t * (1 - dd**2) / 12
        + (t * t * var * m + 2 * t * v * var.sqrt() * sd + v * v * sd * sd) / (1 - m)
    )


def bounds(l, eta, R, low, high, n0, height):
    # g is the upper bound on 1-gamma, gg that on gamma.
    H = arb(1) / n0
    a, ap = arb(low) / 100, arb(high) / 100
    z = height + eta
    require(l * z < 1)
    y = l * z / 2
    em = (l * eta / 2).exp()
    d0 = (2 * a - 1).max(0)
    f = em / (1 - (1 - d0**2) * y.sin() ** 2).sqrt()
    b = z * f * (l * eta / 2).cosh()
    bz = f * f
    dd = ap if high <= 50 else ap * ap + (1 - ap) ** 2
    gg = (1 - a).min(arb(1) / 2)
    g = (1 + dd) / 2
    A = f * (1 + g * l * l)
    d = (
        b * b + l * l + 2 * l * (eta + l * (dd * b * z / 2 + l * b * b * z / 12))
    ).sqrt()
    C = f + b * R
    t = l * (R + l)
    require(t < 2)
    k = remainder(t, l * l * H, low, high)
    margin = R * R - A - d * R - k.x * C
    if not margin > 0:
        return None
    require(R * R > C * k.d)
    cz = R * bz * (l * gg * (1 + l * l) + R + k.x * (l * gg + R)) / (R * R - C * k.d)
    ch = (
        R
        * (A + l * (1 + f) * R + C * l * l * k.d / t + f * k.x)
        / (2 * (R * R - C * k.d))
    )
    cc = arb(0).max(
        (
            R * (l * f * R + C * l * l * (k.b + k.q / t) + f * k.d)
            - ch * (R * R - C * k.q)
        )
        / (R * R - C * k.d)
    )

    def P(j):
        p = C * k.x * R ** (j - 1)
        pz = R ** (j - 1) * (cz / R * C * (j * k.x + k.d) + k.x * bz * (l * gg + R))
        ph = R ** (j - 1) * (
            ch / R * C * (j * j * k.x + 2 * j * k.d + k.q)
            + cc / R * C * (j * k.x + k.d)
            + C * l * l * (k.b + (k.q + j * k.d) / t)
            + f * (k.d + j * k.x)
        )
        return p, pz, ph

    p, pz, ph = P(0)
    r, rz, rh = P(1)
    c = l * f * g + p
    cx = l * l * gg * g * bz + pz
    cy = l * f * g + ph
    T = l * l * f * g * H + b * l * (H + f * g) + d * c + r
    Tx = (
        l**3 * gg * bz * g * H
        + bz * l * (H + f * g)
        + b * l * l * gg * g * bz
        + bz * c
        + d * cx
        + rz
    )
    Ty = l * l * f * g + b * l * (1 + 2 * f * g) + l * (1 + 2 * f * g) * c + d * cy + rh
    require(l * b * g < 1)

    # T, t2 and u bound the exact remainders for Y3, its linear
    # correction, and Y4. The extra h cost is from the factor 2-3h.
    # The same product rule propagates the z and h costs of each expression.
    def Y(x, d=0, h=0):
        return Jet(x, d, 0, h)

    B = Y(b, bz)
    f1 = Y(f, l * gg * bz)
    t2 = (
        l * l * g * f1 * Y(H, 0, 1)
        + Y(d, bz, l * (1 + 2 * f * g)) * Y(p, pz, ph)
        + l * l * g * f1 * Y(1, 0, 1) * Y(H + g * f, g * l * gg * bz, 1 + 2 * g * f)
        + Y(r, rz, rh)
    )
    w, wx, wy = P(2)
    ac = Y(A, l * gg * bz * (1 + l * l), 2 * A)
    u = (
        B * 2 * l * l * g * f1 * Y(H, 0, 1)
        + ac * Y(c, cx, cy)
        + l
        * Y(2 * H + g * f, g * l * gg * bz, 2 + 3 * f * g)
        * (B * B + f1 * Y(1, 0, 1))
        + Y(d, bz, l * (2 + 3 * f * g)) * Y(T, Tx, Ty)
        + Y(w, wx, wy)
    )
    extra = (
        dd * 2 / 3 * t2
        + l * (1 + 3 * dd**2) / 8 * u
        + l * B * ((B * B + 2 * f1) / 6 + 2 * dd / 3 * Y(H, 0, 1))
    )
    extra.b += l * b * f * 0.5
    v = dd * b * b / 6 + f / 2 + l * l * b**4 / (4 * (1 - l * b * g)) + extra.x + p / l
    L = (
        dd * b * bz / 3
        + l * bz / 4
        + l * l * b**3 * bz / (1 - l * b * g)
        + extra.d
        + pz / l
    )
    F = f / 2 + extra.b + ph / l
    xmax = ap.max(ap.min(arb(1) / 2) / (1 - l * l * (1 + H) / 2) ** 3)
    # Refine the first sixteen triples by forward propagation.
    # Substituting twice retains cancellation in A_i+D_i D_(i-1).
    # At index 32 the geometric comparison covers the full tail.
    history = [Y(arb(0)), Y(arb(1))]
    real = eta + l * (dd * b * z / 2 + l * b**2 * z / 12)
    for j in range(1, 33):
        dc = l**j * (j + 2) * xmax**j
        co = dc * H if j <= 3 else 2 * l ** (j - 2) * xmax ** (j - 1) / (j + 1)
        if j == 32:
            ratio = l * xmax * R * (arb(33) / 32) ** 2
            require(ratio < 1)
            dc /= 1 - ratio
            co /= 1 - ratio
        power = R ** (j - 1)
        u0 = Y(power * R, cz * j * power, (ch * j * j + cc * j) * power)
        if j < 17:
            i = j - 1
            prev = history[-1]
            prev2 = history[-2]
            dj = Y(d, bz, l * (i + (i + 1) * f * g))
            aj = Y(f, l * gg * bz, i * A)
            err = Y(*P(i))
            alt = aj * prev2 + dj * prev + err
            if j >= 2:
                base = arb(0).max(1 - i * H) - l * l
                pair = ((b * b - base) ** 2 + 4 * (1 + l * l) * real**2).sqrt() + l * (
                    2 + gg
                ) * b
                alt.x = alt.x.min(
                    pair * prev2.x + d * f * history[-3].x + err.x + d * P(i - 1)[0]
                )
            u0 = Y(u0.x.min(alt.x), u0.d.min(alt.d), u0.b.min(alt.b))
            history.append(u0)
        v += co * u0.x
        L += co * u0.d
        F += co * u0.b + dc * u0.x
    return v, L, F


def trace(low, high, end, n0, height, initial_gap):
    steps = 256
    width = end / steps
    eta = L = M = arb(0)
    radius = 240
    for i in range(1, steps + 1):
        l = width * i
        for extra in (25, 50, 100, 200, 400, 800):
            slack = arb(extra) / 10000
            while radius <= 550:
                costs = bounds(l, eta + slack, arb(radius) / 100, low, high, n0, height)
                if costs is not None:
                    break
                radius += 1
            require(radius <= 550)
            v, lp, fp = costs
            if width * v < slack:
                break
        require(width * v < slack and l * (height + eta + slack) < 1)
        eta += width * v
        L += width * lp
        M += width * fp * L.exp()
    require(L < 1 and initial_gap * L.cos() - M > L.exp() / 4)
    print(
        n0,
        low,
        high,
        "radius",
        radius,
        "displacement, rotation, mesh",
        *(x.str(6) for x in (eta, L, M)),
    )


def verify(extra):
    ctx.prec = 192 + extra
    gap()
    smoke()
    families = [
        (13, ".2774", [0, 15, 25]),
        (14, ".2673", [25, 35]),
        (16, ".2501", [35, 50, 60]),
        (17, ".2426", [60, 70, 75]),
        (18, ".2358", [75, 80]),
        (19, ".22942", [80, 85, 90, 93, 95, 97, 98, 99, 100]),
    ]
    total = 0
    for denom, end, cuts in families:
        require(denom * arb(end) ** 2 > 1)
        for low, high in zip(cuts, cuts[1:]):
            for n0, height, initial_gap in [
                (14, "1.81", "2.9"),
                (35, "1.90", "4"),
                (100, "2", "6"),
            ]:
                trace(low, high, arb(end), n0, arb(height), arb(initial_gap))
                total += 256
    require(total == 12288)
    print("All", total, "steps passed at", ctx.prec, "bits")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--extra-bits", type=int, default=0)
    verify(parser.parse_args().extra_bits)
