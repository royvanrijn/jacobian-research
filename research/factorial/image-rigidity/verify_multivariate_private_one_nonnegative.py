"""Bounds for MULTIVARIATE_PRIVATE_ONE_NONNEGATIVE.md."""

import sys

from flint import acb as C
from flint import arb as A
from flint import ctx
from flint import fmpq as Q


def require(test):
    if not test:
        raise ArithmeticError("scalar comparison failed")


def box(pair):
    lo, hi = pair
    return A((lo + hi) / 2, (hi - lo) / 2)


def compact():
    # Coordinates are U,V,b. Verify the bottom face and the forbidden parts of the solid.
    def prove(ranges, face, depth=0):
        u, v, b = map(box, ranges)
        k = b * v
        p = 1 - b * u
        if p < 0 or k > 1:
            return (0, 1)
        x = 2 * u - b * (u * u + v * v)
        if x < 0:
            return (0, 1)
        if not face and (u > A("1.25") and x > A(".85") and u > v / 2 and u < 2 * v):
            return (0, 1)
        real = u * u * (1 - b * u / 3) - (1 + b * u) * v * v
        if real > 0 or real < -5:
            return (1, 0)
        d = (x + 2 * v) / A(2).sqrt()
        if d > A("1.9"):
            z = C(x, 2 * v)
            ds = abs(z)
            mass = real.exp() * ds
            edge = 2 * (p + b / d) * ds / d**3 + A(".001")
            if A("1.2") * mass > 1 + edge or A("2.1") * mass < 1 - edge:
                return (1, 0)
            phase = C(real, 2 * v * (u - b * v * v / 3))
            val = (A.pi() / C(1, k)).sqrt() * z * phase.exp()
            err = A(".012") + A(".171") * b * (
                A("1.021") + 1 / (A(".46") + A(".86") * k) ** 2
            )
            limit = (
                A(".001") + 2 * (p + b / d) * ds / d**3 + err * ds * phase.real.exp()
            )
            if abs(1 - val) > limit:
                return (1, 0)
        if depth >= 60:
            raise ArithmeticError(f"unresolved box {ranges}")
        widths = [
            (h - l) * weight for (l, h), weight in zip(ranges, (1, 1, 4), strict=True)
        ]
        j = widths.index(max(widths))
        a, c = ranges[j]
        mid = (a + c) / 2
        n1, k1 = prove(ranges[:j] + [(a, mid)] + ranges[j + 1 :], face, depth + 1)
        n2, k2 = prove(ranges[:j] + [(mid, c)] + ranges[j + 1 :], face, depth + 1)
        return n1 + n2, k1 + k2

    for face in [True, False]:
        low = Q(143, 100)
        bounds = [(Q(0), Q(6)), (low, low if face else Q(3)), (Q(0), Q(7, 10))]
        print("face" if face else "solid", prove(bounds, face), flush=True)


def localization():
    n = A(10) ** 72
    e = A("1e-24")
    rho = A("1e-11")
    require(A("5e25") * n.log() / n < rho**4)
    xi = 65 * A(10) ** 8 * (n.log() / n).sqrt()
    require(4 * (2 * xi + 10 * e**3) < A("1e-22"))
    require(4 * rho / A(".0001") < A(".00000041"))
    require(A(".499") * A(".0001") > 100 * rho)
    require((4 + 10) * A(".011").exp() < 20)
    # Epsilon times B, W divided by M and contour geometry.
    t = A("1e-10")
    require(3 * rho < t)
    require(A(2).sqrt() * t / A(".0001") < A(".000002"))
    require(20 * (t / A(".0001")) ** 3 < A(".0001"))
    require((A(447) * A.pi() / 180).cos() > A(".05"))
    require(A(".05") / 3 - A(".0004") - A(".001") > A(".01"))
    print("verified localization and scaling")


def moment(j):
    k = A(j + 1) / 2
    return k.gamma() / 2 * (A(".46") ** (-k) + A(".99") ** (-k))


def integrals():
    t = A("1e-10")
    e = A("1e-24")
    u = A(2).sqrt()
    v = A("1.42")
    require(v * u > 2 and 3 / u > 2)
    require(2 * u * (1 + 1 / (8 * v * v)) / 4 < A(".76"))
    require(u * e * (60 / 2 + 13 * 24 / 8) + 30 * A("2e-22") + A("1e-12") < A("1e-6"))
    # On the Rouche circle its radius divided by W is at most r.
    r = 20 * t
    require(12 * (1 + r) ** 3 < 10 * (2 - u * r))
    require(10 * r * (u + u * r / 3) + 4 * (1 + r) ** 4 < 6)
    require(2 * u * r + 70 * 2 * t * (1 + r) ** 2 < A("1e-6"))
    require(70 * A(".0001") / 3 < A(".008"))
    require(35 * A(".0001") < A(".004"))
    beta = A(149) * A.pi() / 180
    require((2 * beta).cos() - A("1e-6") > A(".46"))
    require(-(2 * beta).sin() > A(".86"))
    require(A(".003") * moment(0) + A("1e-6") * moment(2) + A("1e-12") < A(".01"))
    require(1 / A(".99") ** 2 < A("1.021"))
    require(A(1) / 3 + A(".004") < A(".34"))
    require(A(2).sqrt() * A("1.49") ** 2 < A.pi())
    require(A.pi().sqrt() < A("1.78"))
    error = A(".01") + A(".171") * (A("1.021") / v + 1 / (4 * A(".46") * A(".86") * v))
    require(A("1.49") - error > A("1.27"))
    other = A(".01") + A(".171") / 4 * (A("1.021") + 1 / A(".46") ** 2)
    for bound in [error, other]:
        require((A("1.49") - bound) * A("-1e-12").exp() > A("1.2"))
        require((A("1.78") + bound) * A("1e-12").exp() < A("2.1"))
    print("verified endpoint, saddle perturbation and Gaussian moments")


def location():
    require(6 * A("1e-24") * (6**2 + 3**2) ** 2 < A("1e-12"))
    require(A(".75") * A(".85") ** 2 / 9 - 1 + A("1e-6") < -A(".74"))
    require(A("6.3") * 3 * (-A(".74") * 9).exp() < A(".04"))
    require(A("1.2") * A("2.86") > 1 + A(".76") + A(".001"))
    require(A("2.1") * 14 * A(-5).exp() < 1 - A(".76") - A(".001"))
    require(A(4) ** (A(4) / 3) < A("6.4"))
    require(A("2.86") * A(4) ** (A(1) / 3) < A("4.6"))
    B = (((A("1.33") ** 2 + A("3.94") ** 2).sqrt() + A("1.33")) / 2).sqrt()
    require(A("3.92") / (2 * B.sqrt()) > A("1.43"))
    require(2 / A.pi() ** 2 > A(".2"))
    require(A(".01") * A(".2") / 8 * (-A(4) / 3).exp() / 16 > A("1e-6"))
    require((-A(4) / 3).exp() - A(".01") * A("6.5") > A(".19"))
    require(A(".0009") / 14 > A("1e-5"))
    require(A("1e-6") / A(5).sqrt() > A("1e-7"))
    # Full Gaussian moments for 20(4+t)+4(4+t)^4.
    coeff = [1104, 1044, 384, 64, 4]
    integral = sum(
        c * 2 ** (A(j + 1) / 2) * (A(j + 1) / 2).gamma() for j, c in enumerate(coeff)
    )
    require(A("1e-24") * integral * A("16.1").exp() + A("1e-12") < A("1e-9"))
    print("verified exterior exclusions, boundary, interior and Scorer margins")


def derivatives():
    x, y = A(".84"), A("2.84")
    d = (x + y) / A(2).sqrt()
    q = (x * x + y * y).sqrt() / d**2
    require(q < A(".438") and d > A("2.60"))
    low = 1 - 2 * q / d - A("1e-6")
    require(A("1.01") * q / low + A("1e-10") < A(".67"))
    require(A("2.02") * q / d / low < A(".52"))
    require(A("1e-6") / low < A(".00001"))
    require(A("1.01") * moment(2) / A("1.27") + A("1e-12") < A("1.49"))
    bm = A(".444") * (A("1.016") + 2 / (A("12.42").sqrt() * A(".86"))) / A("1.42")
    require(A.pi().sqrt() / 4 < A(".444"))
    require(A(".99") ** (-A("1.5")) < A("1.016"))
    require(bm < A(".525"))
    require(A("1.01") * A(".008") * moment(2) / A("1.27") < A(".012"))
    require(
        (A("1.01") * A("1e-6") * moment(1) + A("2e-23") * moment(0)) / A("1.27")
        + A("1e-12")
        < A(".00001")
    )
    require(A("1.01") * bm / A("1.27") + A(".012") / A("1.42") + A(".00002") < A(".44"))
    require(A("1.49") + A(".012") * A(2).sqrt() < A("1.51"))
    fourth = sum(c * moment(j) for j, c in enumerate((16, 32, 24, 8, 1)))
    require((A("6e-23") + A("26e-10")) * fourth / A("1.27") + A("1e-12") < A(".00001"))
    require(A("1.52") + A(".52") + A(".00001") < A("2.1"))
    require((1 + A("2.01") ** 2).sqrt() < A("2.25"))
    require((1 - A(".90") / A("1.24")) * A(".49") - A(".0001") * A("2.25") > A(".1"))
    require(A("2.25") * A("1.0001") + A(".90") / A("1.42") < 4)
    require((A("2.25") ** 2 * A("1.0001") + A("2.1") / A("1.42") ** 2) / 3 < 4)
    print("verified field derivative and centered order derivative")


def phases():
    r = A("1e-72")
    require(
        (A("1.25") * (-12 * r).exp() > A("1.24"))
        and A("1.43") * (-12 * r).exp() > A("1.42")
    )
    require(A(".85") * (-12 * r).exp() > A(".84"))
    require(A(".5") * (-12 * r).exp() > A(".49") and 2 * (12 * r).exp() < A("2.01"))
    require(A(".1") / 3 > A(".03") and 4 * 3 * (1 + r) < 13)
    require((5 + 13 * 2 + A(".01")) / A(".03") + 2 < 1500)
    require(5 + 13 * 1500 < 20000)
    require(20000 * A("1e-30") + A("1e-10") < 2 * A.pi())
    require(1500 / A(".49") < 4000)
    require((A("1.24") ** 2 + A("1.42") ** 2).sqrt() > A("1.88"))
    w = A("1.88")
    require(A(".999") - A(".92") / w > A(".5"))
    require(
        (A("2.2") + A(".92") * w) / (A(".999") * w - A(".92")) / A("1.42")
        + A(".004") * A("2.25")
        < A("2.95")
    )
    print("verified common label and imaginary displacement")


if __name__ == "__main__":
    ctx.prec = 128 + int(sys.argv[1] if len(sys.argv) > 1 else 0)
    localization()
    integrals()
    location()
    compact()
    derivatives()
    phases()
