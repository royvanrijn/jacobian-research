"""Interval bounds for the fully shared reciprocal series. CPython 3.12, python-flint 0.9.0."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import pairwise
from math import prod

from flint import acb, acb_poly, arb, arb_poly, ctx
from verify_multivariate_shared_hermite_motion import require


def gap():
    # Upper bounds on the initial heights from the Hermite matrix.
    # A positive pivot sequence tests the exact tridiagonal matrix.
    for m in range(14, 301):
        x = Fraction(
            173 if m <= 22 else 180 if m <= 35 else 190 if m <= 100 else 195, 100
        )
        v = x
        for i in range(1, m):
            v = x - Fraction(i, m) / v
            require(v > 0)
    # Affine majorant of the reversed critical-point matrix.
    for N, b, k in [(15, 6, 11), (36, 8, 32), (101, 11, 32), (301, 15, 50)]:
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


def remainder(t, v, low, high, d0):
    t = Jet(t, t, t)
    v = Jet(v, 0, 0, 1)
    lo, hi = arb(low) / 100, arb(high) / 100
    x = (2 * lo - 1).max(0)
    var = (1 - d0**2) / 8
    sd = hi.min((1 - x**2).sqrt() / 2)
    m = t * arb("0.25") + hi * v
    return (
        hi * v
        + t * t * (1 - 4 * lo**3 / (1 + 3 * lo)).min(1 - d0 * d0) / 12
        + (t * t * var * m + 2 * t * v * var.sqrt() * sd + v * v * sd * sd) / (1 - m)
    )


def bounds(l, eta, R, low, high, n0, height, n1, lo, J, sector):
    H = arb(1) / n0
    hmin = arb(1) / n1 if n1 else arb(0)
    a, ap = arb(low) / 100, arb(high) / 100
    dd = ap if high <= 50 else ap * ap + (1 - ap) ** 2
    d0 = (2 * a - 1).max(0)
    upperd = dd
    dp = sector
    if dp > 0:
        dd = d0 + (upperd - d0) * dp / 2
        d0 = d0 + (upperd - d0) * (dp - 1) / 2
    # Follow the real initial velocity. ss bounds deviations from its line.
    ss = eta
    drift = l * (arb(".5") + dd * (height**2 - 1 + H) / 6)
    eta = drift + ss
    z = (height**2 + drift**2).sqrt() + ss
    require(l * z < 1)
    y = l * z / 2
    em = (l * eta / 2).exp()
    f = em / (1 - (1 - d0**2) * y.sin() ** 2).sqrt()
    tail2 = z * z - eta * eta
    require(tail2 > 0)
    sc = 1 - lo**2 * tail2 / 24 + lo**4 * tail2**2 / 1920
    b = f * ((eta * (l * eta / 2).cosh()) ** 2 + tail2 * sc * sc).sqrt()
    bz = f * f
    gg = (1 - d0) / 2
    g = (1 + dd) / 2
    A = f * (1 + g * l * l)
    real = (ss + dd * z * z * l / 2).max(eta) * bz
    cw = (height**2 + drift**2).sqrt()
    fc = (l * drift / 2).exp() / (1 - (1 - d0**2) * (l * cw / 2).sin() ** 2).sqrt()
    cmax = arb(".5").max(dd * height**2 / 3 - (arb(".5") - dd / 6) * (1 - H))
    bdiff = (
        ss * bz
        + fc
        * (
            l * ((cmax**2 + (dd * height * drift / 2) ** 2).sqrt())
            + 2
            / l
            * ((l * cw / 2).tan() - l * cw / 2)
            * (1 + (dd * l * height / 2) ** 2).sqrt()
        )
        * (l * drift / 2).cosh()
    )
    real = real.min(bdiff)
    xx = l * drift
    upper = dd * (height**2 / 3 + drift**2 * xx.cosh() / 2) - (arb(".5") - dd / 6) * (
        1 - H
    )
    lower = arb(".5") - d0 / 6 + drift / l * (xx.sinh() / xx - 1)
    real = real.min(ss * bz + l * fc * fc * upper.max(lower))
    d = (b * b + l * l + 2 * l * real).sqrt()
    C = f + b * R
    t = l * (R + l)
    require(t < 2)
    k = remainder(t, l * l * H, low, high, d0)
    require(l * real * g < 1 and b >= arb("1.72"))
    T = R * R
    q = 1 + d / R
    if not T > d * R + k.x * C:
        return None

    # pair i and i-1. x in [0,1] is 1-a_i.
    def pair(x):
        r = 2 * l
        return (
            (b * b - x + l * l * H * H) ** 2
            + (4 * real**2 + 2 * r * real) * (x * (1 + l * l) + l * l)
            + b * b * (r * r + 2 * r * real)
        ).sqrt()

    require((4 * real**2 + 4 * l * real) * (1 + l * l) < 4 * b * b)
    pairtest = (pair(0) + d * A * H / R).max(pair(1) + d * A / R + d * A * H / R)
    if not T > pairtest + q * k.x * C:
        return None
    U = T - C * k.d
    P2 = 2 * T - C * (q * k.d + k.x)
    require(U > 0 and P2 > 0)
    cz = R * bz * (l * gg + R) * (1 + k.x) * ((1 / U).max(q / P2))
    H1 = R * (A + l * (1 + f) * R + C * l * l * k.d / t + f * k.x)
    H0 = R * (l * f * R + C * l * l * (k.b + k.q / t) + f * k.d)
    ch = q * H1 / (2 * P2)
    cc = (
        arb(0)
        .max((H0 - ch * (T - C * k.q)) / U)
        .max((H1 + q * H0 - ch * (4 * T - C * (k.x + 2 * k.d + q * k.q))) / P2)
    )

    def P(j, k=k):
        p = C * k.x * R ** (j - 1)
        pz = R ** (j - 1) * (cz / R * C * (j * k.x + k.d) + k.x * bz * (l * gg + R))
        ph = R ** (j - 1) * (
            ch / R * C * (j * j * k.x + 2 * j * k.d + k.q)
            + cc / R * C * (j * k.x + k.d)
            + C * l * l * (k.b + (k.q + j * k.d) / t)
            + f * (k.d + j * k.x)
        )
        return p, pz, ph

    def Y(x, d=0, h=0):
        return Jet(x, d, 0, h)

    # A finite prefix has sharper bounds. P also applies to the geometric resolvent.
    D = 24

    def top(j):
        if j == 0:
            return Y(arb(0))
        w = R ** (j - 2)
        return Y(w * R, cz * (j - 1) * w, (ch * (j - 1) ** 2 + cc * (j - 1)) * w)

    def minimum(o, n):
        return Y(o.x.min(n.x), o.d.min(n.d), o.b.min(n.b))

    history = [top(j) for j in range(D + 4)]
    err = [Y(*P(i)) for i in range(D)]

    def forward():
        # Propagate (4), intersecting with the unrolled two-row size bound.
        prev = Y(arb(0))
        for i in range(D):
            dj = Y(d, bz, l * (i + (i + 1) * f * g))
            aj = Y(f, l * gg * bz, i * A)
            v = aj * history[i] + dj * history[i + 1] + err[i]
            prop = aj * Y(history[i].x) + dj * Y(history[i + 1].x) + err[i]
            if i >= 1:
                # Two successive rows use a single quadratic in the field.
                x = arb(0).max(1 - i * H)
                lp = 2 * l
                pair = (
                    (b * b - x + l * l * H * H) ** 2
                    + (4 * real**2 + 2 * lp * real) * (1 + 2 * l * l)
                    + b * b * (lp * lp + 2 * lp * real)
                ).sqrt()
                pairv = (
                    history[i] * pair
                    + history[i - 1] * (d * f)
                    + Y(
                        err[i].x + d * err[i - 1].x,
                        prop.d + d * prev.d,
                        prop.b + d * prev.b,
                    )
                )
                v = minimum(v, pairv)
            prev = prop
            history[i + 2] = minimum(history[i + 2], v)

    forward()
    var = (1 - d0 * d0) / 8
    sd = ap.min((1 - (2 * a - 1).max(0) ** 2).sqrt() / 2)
    mesh = Y(l * l * H, 0, l * l)
    qq = Jet(1) / (1 - Jet(t, t, t) * arb(".25") - ap * Y(l * l * H, 0, 1))

    def applyT(V):
        return [
            l * V[i + 1] + Y(l * l * (i * H).min(1), 0, l * l * i) * V[i]
            for i in range(len(V) - 1)
        ]

    for _ in range(3):
        G = [
            Y(f, l * gg * bz) * Y(1, 0, i) * history[i] + Y(b, bz) * history[i + 1]
            for i in range(D + 3)
        ]
        Z = [None] * (D + 3) + [Y(*P(D + 3, qq))]
        for i in reversed(range(D + 3)):
            # reciprocal denominator majorant
            z0 = G[i] + l / 4 * Z[i + 1]
            den = 1 - l * l * ((i * H).min(1) / 4 + H * ap)
            require(den > 0)
            Z[i] = Y(
                z0.x / den,
                z0.d / den,
                (z0.b + l * l * (i / arb(4) + ap) * z0.x / den) / den,
            )
        tZ = applyT(Z)
        w = [v / arb(4) + ap * mesh * e for v, e in zip(tZ, Z)]
        ttw = applyT(applyT(w))
        ttG = applyT(applyT(G))
        for i in range(D):
            dot = (
                ap * mesh * G[i]
                + (1 - 4 * a**3 / (1 + 3 * a)).min(1 - d0 * d0) / 12 * ttG[i]
                + var * ttw[i]
                + 2 * var.sqrt() * sd * mesh * tZ[i]
                + sd * sd * mesh * mesh * Z[i]
            )
            err[i] = minimum(err[i], dot)
        forward()

    def refined(i):
        u = err[i]
        return u.x, u.d, u.b

    v, L, F = adj(
        l,
        lo,
        H,
        hmin,
        a,
        ap,
        d0,
        dd,
        gg,
        g,
        b,
        bz,
        real,
        bdiff,
        height,
        refined,
        J,
        history,
        ss,
    )
    xmax = ap.max(ap.min(arb(1) / 2) / (1 - l * l * (1 + H) / 2) ** 3)
    for j in range(J + 1, 97):
        dc = l**j * (j + 2) * xmax**j
        co = 2 * l ** (j - 2) * xmax ** (j - 1) / (j + 1)
        if n1 and j >= n1:
            break
        if j == 96:
            ratio = l * xmax * R * (arb(97) / 96) ** 2
            require(ratio < 1)
            dc /= 1 - ratio
            co /= 1 - ratio
        u0 = history[j + 1] if j <= D else top(j + 1)
        v += co * u0.x
        L += co * u0.d
        F += co * u0.b + dc * u0.x
    return v, L, F


def box(a, b):
    return arb((a + b) / 2, abs(b - a) / 2)


def pn(poly, b):
    t = arb(0)
    for x in reversed(list(poly)):
        t = t * b + x.abs_upper()
    return t


def adj(
    l, lo, H, hmin, a, ap, d0, dd, gg, g, b, bz, real, bdiff, height, P, J, history, ss
):
    # Polynomials in the field coordinate b. Z and Zh store the weights
    # of each normalized moment and their mesh derivatives at fixed b.
    radii = [
        (acb_poly([acb(0, b * t), 1]), ((b / 4) ** 2 + real**2).sqrt())
        for t in (arb(".25"), arb(".75"))
    ]

    def cn(poly, b):
        old = pn(poly, b)
        arr = acb_poly(poly)
        v = arb(0)
        for sub, rad in radii:
            t = arb(0)
            for x in reversed(list(arr(sub))):
                t = t * rad + x.abs_upper()
            v = v.max(t)
        return old.min(v)

    var = arb_poly([0, 1])
    u = box(lo, l)
    h = box(hmin, H)
    ds = box(d0, dd)
    beta = (1 + ds) / 2
    gamma = (1 - ds) / 2
    FF = 1 + u * gamma * var
    zero = arb_poly([])
    x = box(a, ap)

    def coeff(j):
        if a >= arb(".5"):
            # Single out a largest increasing factor with nu=c.
            # For j=2 the slope is also used to integrate from zero.
            s = arb(1)
            t = arb(0)
            for k in range(1, j + 2):
                den = 1 + k * x * u * u * (h if j != 2 else box(0, H))
                s = s / den
                t = t + k * x / den
            sg = (-1) ** j
            if j == 1:
                main = u * h * x * x * s * (3 + 2 * x * u * u * h)
            else:
                main = sg * 2 * x**j * u ** (j - 2) * s / (j + 1)
            der = -sg * 2 * x**j * u**j * s * t / (j + 1)
            minor = 1 - a
        else:
            main = arb(0)
            der = arb(0)
            minor = arb(1)
        pc = ap.min(arb(1) / 2) if a < arb(".5") else 1 - a
        cc = pc / (1 - (1 + H) * l * l * pc) ** 3
        dh = minor * (j + 2) * l**j * cc**j
        if j == 1:
            return main + arb(0, H * dh), der + arb(0, dh)
        if j == 2:
            slope = der + box(-dh, arb(0))
            return h * slope, slope
        if j == 3 and a < arb(".5"):
            return -u / 2 * box(a**3, ap**2) + arb(0, H * dh), der + arb(0, dh)
        dc = minor * 2 * l ** (j - 2) * cc ** (j - 1) / (j + 1)
        return main + (box(-dc, 0) if j % 2 else arb(0, dc)), der + arb(0, dh)

    Z = [zero for j in range(J + 2)]
    Zh = Z[:]
    for j in range(1, J + 1):
        vv, vh = coeff(j)
        Z[j + 1] = arb_poly([vv])
        Zh[j + 1] = arb_poly([vh])
    # Keep 2d/3 times Y3 separate until its leading polynomial cancels.
    ev = ez = eh = arb(0)
    for j in reversed(range(J)):
        # Uses Y_(j+2) A_j, D_j
        aa = (1 - j * h) * (1 + u * u * beta * j * h) * FF
        ah = j * (u * u * beta * (1 - 2 * j * h) - 1) * FF
        db = var + u * (j * h - FF * beta * (1 - (j + 1) * h))
        dh = u * (j + (j + 1) * beta * FF)
        v0 = Z[j + 2]
        vh = Zh[j + 2]
        # Recenter at each elimination. dm multiplies the earlier row
        # identity times the mesh difference, independently of cm.
        cm = arb_poly([x.mid() for x in v0])
        dm = arb_poly([x.mid() for x in vh])
        w = history[j + 2]
        rv = pn(v0 - cm, b)
        ev += w.x * rv
        ez += w.d * rv + w.x * bz * pn((v0 - cm).derivative(), b)
        eh += w.b * rv + w.x * pn(vh - dm, b)
        v0, vh = cm, dm
        if j == 1:
            g1 = u * (h - FF * beta * (1 - 2 * h))
            g0 = -u * FF * beta * (1 - h)
            pre = (
                (1 - h) * (u * gamma * var + u * u * beta * h * FF)
                + var * (g1 + g0)
                + g1 * g0
            )
            Z[1] += 2 * ds / 3 * pre
            Zh[1] += 2 * ds / 3 * (ah + dh * (var + g0) + db * (u * beta * FF))
        if j > 0:
            Z[j] += v0 * aa
            Zh[j] += vh * aa + v0 * ah
        Z[j + 1] -= v0 * db
        Zh[j + 1] -= vh * db + v0 * dh
        pp, pz, ph = P(j)
        if j == 1:
            v0 += 2 * ds / 3
        if j == 0:
            dp = var + u * (h - FF * beta * (1 - 2 * h))
            v0 -= 2 * ds / 3 * dp
            vh -= 2 * ds / 3 * u * (1 + 2 * beta * FF)
        val = pn(v0, b)
        ev += pp * val
        ez += pz * val + pp * bz * pn(v0.derivative(), b)
        eh += ph * val + pp * pn(vh, b)
    pp, pz, ph = P(0)
    # Add -(z-b)/lambda - beta F(1-h)
    v = Z[1] - u * gamma * var * beta * (1 - h)
    vh = Zh[1] + FF * beta
    lg = arb_poly([])
    for j in range(3, J + 1):
        lg[j] = (beta**j - prod([-gamma] * j)) * u ** (j - 2) / j
    v -= lg
    rem = (g ** (J + 1) + gg ** (J + 1)) / (1 - l * real * g) * l ** (J - 1) * b**J
    # The velocity difference needs the full derivatives. Only the
    # trajectory displacement can use the subtracted leading drift.
    costz = bz * (cn((v + ds / 6 * var**2).derivative(), b) + rem) + ez + pz / l
    costh = cn(vh, b) + eh + ph / l
    cost = cn(v, b) + b * rem / (J + 1) + ev + pp / l + dd * (b + height) * bdiff / 6
    # Use the exact relation between the changes of b and z.
    r = u * ds / 3 * var
    diff = (1 + r) * v + r * ((ds / 6 - arb(".5")) * (1 - h) - ds / 3 * var**2 - lg)
    rv = l * dd * real / 3
    cost2 = (
        ev
        + pp / l
        + (
            cn(diff, b)
            + dd * b * ss / 3
            + dd * bdiff * bdiff / 6
            + (1 + 2 * l * dd * b / 3) * b * rem / (J + 1)
        )
        / (1 - rv)
    )
    return cost.min(cost2), costz, costh


def trace(low, high, n0, n1, height, initial_gap, steps, degree, sector):
    end = arb(".333334")
    require(9 * end**2 > 1 and 2 <= degree <= min(24, n0))
    width = end / steps
    radius = 200
    eta = L = M = arb(0)
    for i in range(1, steps + 1):
        l = width * i
        for extra in (1, 2, 4, 8, 16):
            slack = width * extra
            costs = None
            while radius <= 480:
                costs = bounds(
                    l,
                    eta + slack,
                    arb(radius) / 100,
                    low,
                    high,
                    n0,
                    height,
                    n1,
                    width * (i - 1),
                    degree,
                    sector,
                )
                if costs is not None:
                    break
                radius += 1
            require(costs is not None)
            v, lp, fp = costs
            if v < extra:
                break
        require(v < extra and lp >= 0 and fp >= 0)
        eta += width * v
        L += width * lp
        M += width * fp * L.exp()
    margin = initial_gap * L.cos() - M - L.exp() / 4
    require(L < 1 and margin > 0)
    return radius, eta, L, M, margin


def band(inputs):
    n0, n1, height, initial_gap, bits = inputs
    ctx.prec = bits
    # In units of one half percent.
    cuts = [
        0,
        50,
        80,
        90,
        100,
        110,
        120,
        130,
        140,
        150,
        158,
        164,
        170,
        175,
        180,
        184,
        188,
        191,
        194,
        197,
        200,
    ]
    total = 0
    worst = arb(10)
    rotation = arb(0)
    for a, b in pairwise(cuts):
        steps = 144
        degree = min(
            n0, 8 if b <= 100 else (10 if a < 150 else (16 if a < 170 else 22))
        )
        for sector in (1, 2) if 50 <= a < 188 else (0,):
            radius, eta, L, M, margin = trace(
                arb(a) / 2,
                arb(b) / 2,
                n0,
                n1,
                arb(height),
                arb(initial_gap),
                steps,
                degree,
                sector,
            )
            total += steps
            worst = worst.min(margin)
            rotation = rotation.max(L)
            print(
                n0,
                a,
                b,
                sector,
                steps,
                degree,
                radius,
                *(x.str(6) for x in (eta, L, M, margin)),
                flush=True,
            )
    return total, rotation.str(6), worst.str(6)


def verify(extra, jobs):
    bits = 192 + extra
    ctx.prec = bits
    gap()
    smoke()
    ranges = [
        (14, 22, "1.73", "2.9", bits),
        (22, 35, "1.80", "2.9", bits),
        (35, 100, "1.90", "4", bits),
        (100, 300, "1.95", "6", bits),
        (300, 0, "2", "8", bits),
    ]
    if jobs == 1:
        results = list(map(band, ranges))
    else:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            results = list(pool.map(band, ranges))
    total = sum(x[0] for x in results)
    require(total == 5 * 35 * 144)
    for (n0, *_), (_, rotation, margin) in zip(ranges, results, strict=True):
        print("from", n0, "max rotation", rotation, "minimum slack", margin)
    print("All", total, "steps passed at", ctx.prec, "bits")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--extra-bits", type=int, default=0)
    parser.add_argument("--jobs", type=int, choices=range(1, 6), default=1)
    args = parser.parse_args()
    verify(args.extra_bits, args.jobs)
