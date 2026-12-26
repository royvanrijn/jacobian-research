"""Scalar checks for MULTIVARIATE_PRIVATE_ONE_ABSOLUTE.md.

Run with CPython and python-flint. Optional argument gives precision in bits.
This checks margins, not the analytic proof.
"""

import sys
from math import factorial

from flint import arb as A
from flint import ctx


def require(condition):
    if not condition:
        raise ArithmeticError("scalar comparison failed")


def localization():
    # Endpoint of the monotone bounds (2) to (7)
    n = A("1e72")
    require(n ** A(".24") > A("1e13") * (1 + (A(5) / 2).log() + A(".19") * n.log()))
    require(A("65e8") * n.log().sqrt() < 25000 * n ** A(".12"))
    require(600 * n ** A("-.19") < n ** A("-.15") < A("2e-11"))
    require(n ** A("-.15") * n.log() < A("1e-8"))
    require(2 * (600 * n ** A("-.19")) ** 2 < A("2e-18"))
    require(4 * n ** A("-.19") * 10000 < A("4e-7"))
    require(1 / (4 * (A(1) / 3 - A(".0004"))) < A(".76"))
    eps = A("1e-24")
    require((12 * 78**3 + 21) * eps < A("1e-17"))
    loss = A(".08") * 25**2
    require(
        20 * eps / loss + A("1.01") * (50 / loss**2 + A("2.02") / loss**3) < A(".09")
    )
    require((1 + A("1e-17") / 100).sqrt() < A("1.01"))


def exterior():
    b = A(".032")
    lam = A("2e-11")
    m = A("1000")
    require(m ** A("-.5") < b)
    require(4000 - 2000**2 * lam > 12 * 6**3)
    require(4 * 6**4 + 4 * 2000**2 * lam < 6000)
    angle = A.pi() * 149 / 180
    require((2 * angle).cos() > A(".46001"))
    require((3 * angle).cos() > A(".05"))
    shift = 6 * 10000 * lam
    loss = (
        shift * (1 + shift) ** 2
        + 20 * (10000 * lam) ** 2 * (1 + shift)
        + 4 * 10000 * lam * (1 + shift) ** 2
        + A(".0004") * (1 + shift) ** 4
    )
    require(A(".05") / 3 - loss > A(".01"))
    require(lam * (2000 + 35 * 36) < A("1e-6"))
    require(35 * A("1e-4") < A(".004") < A(".05") / 3)

    def I(j):
        a = A(j + 1) / 2
        return a.gamma() * (A(".46") ** (-a) + A(".99") ** (-a)) / 2

    for j, bound in enumerate([".032", ".059", ".125"]):
        err = (
            20 * lam * (6 * I(j) + I(j + 1))
            + A("1e-6") * I(j + 2)
            + A(".34") * b * I(j + 3)
            + A("1e-11")
        )
        require(err < A(bound))
    vmax = A("1.01")
    g = (1 + vmax**2).sqrt()
    require((A.pi() / g).sqrt() - A(".032") > A("1.4"))
    require(A.pi().sqrt() + A(".032") < 2)
    drift = (g * A(".125") + A(".016")) / A("1.4")
    drift += A("1.01") * (A("1e-6") * I(2) + A(".34") * b * I(3)) / A("1.4")
    drift += 27 * lam * (6 * I(0) + I(1)) / A("1.4") + A("2e-11")
    require(drift < A(".18"))
    require(A("1.4") * (A(1) + A.pi() / 8).cos() > A(".032"))
    # Endpoint, arc and final ray
    require(2 - vmax**2 + vmax > A(".99") ** 2)
    require(1 + (vmax**2 - 1) / A(".99") ** 2 < A("1.03"))
    require((A(3).sqrt() - A(".5")) / A(5).sqrt() > A(".48"))
    require(1 / A(6) - A(".0004") > A(".15"))
    require(A(".5") + 1 / A(3) - A(".515") - A(".0004") > A(".3"))
    require(A(".15") * A(".99") ** 3 > A(".1"))
    require(A("1e8") * m**4 * (-A(".1") * m).exp() < A("1e-12"))

    def moment(j):
        return factorial(j) / A(".48") ** (j + 1)

    nonlinear = A("2.5") * moment(2) / m + A(".34") * moment(3) / m**2
    wall = 40 * lam**2
    require(20 * lam * moment(1) / m + nonlinear + 2 * wall + A("1e-11") < A(".05"))
    require(
        34 * lam * moment(1) / m + A("1.01") * nonlinear + 13 * wall + A("1e-11")
        < A(".06") * A(".95")
    )
    require(A("1.01") * moment(1) + 2 * wall**2 + A("1e-11") < 5 * A(".95"))
    require(2000 * lam + A(".043") * b + 5 / m < A(".01"))
    require(A("2.5") ** 2 + 2 * vmax < 9)
    # Phase bounds at a root and in the last comparison (17)
    log = (100 * m).log()
    require(log / m + 6000 * lam < A(".02"))

    def real(r, v):
        return (1 + r) ** 2 * (2 - r) / 3 - (2 + r) * v**2

    require(min(real(A(w), A(".1")) for w in ("0", "1.9")) > A(".02"))
    require(real(A("2.1"), A(0)) < -A(".02"))
    require(2 - 2 * vmax**2 / 3 - 6000 * lam / A(".1") > 1)
    require(400 + 1 + 420 * log / m < 1000)
    growth = A("1.01") / A(".99") ** 2
    for factor, limit in zip(
        (A("1.1"), 2020, A(".043") * A("1.1"), 5 / A(".99") ** 3),
        (2, 3000, A(".06"), 6),
        strict=True,
    ):
        require(growth * factor < limit)
    require(A(".26") + 12000 * A("1e-8") + 2 * (A(".06") * b + 6 / m) * log < A(".46"))
    require(4 * log / m < A(".047"))


def bounded():
    k = A(36)
    eps = A("1e-24")
    radius = A("1e5")
    require(((A("25.1") ** 2 + 202) ** 2 + 202**2).sqrt() < 1200)
    d = 4 * eps * radius**4
    a = 20 * eps * radius
    require(20 * d.exp() < 21 and A("4.04") * d.exp() < A("4.1"))
    u = (a + d) * d.exp()
    require(
        (26 * radius**2 + 2 * 26**2 * radius) * u + 3 * (a + A("1.01") * d) * d.exp()
        < A("1e12")
    )
    require(A(1200) / 100**2 + A(52) / 100 + A(300000) / 100**3 < 1)
    err = eps * (21 * 100 + A("4.1") * 100**4) / A(".999")
    require(
        err < A("5e-16") and err * (26 * 100**2 + 2 * 26**2 * 100 + 3) < A("2.1e-10")
    )
    require(A("2e12").log() + 300000 * A(".0015").log() + 800000 < -1000)
    for r, margin in ((150, ".09"), (120, ".02")):
        require(A(1) / 3 - A(".0004") - A(26) / r - A(1200) / r**2 > A(margin))
    require(A(".99") * A("1.2").cos() * A("-1.001").exp() / 1200 > A(".0001"))
    # Half-plane normalization, flux and dyadic tail
    require(2 + (k * k + 1) / (2 * k * k) < 3)
    require(1 < ((A(2).sqrt() + 1) / 2).sqrt() < A("1.1"))
    require(A(".45") < ((A(2).sqrt() - 1) / 2).sqrt() < A(".46"))
    require(26 / k - A(".45") < A(".46"))
    require(1 / (A("1.1") ** 2 + A(".46") ** 2) - 2 / k**3 > A(".6"))
    require((1 + A(2).sqrt()) ** 2 < 6)
    initial = 1 + (3 * k * (k**2).log()).sqrt()
    tail = (8 * (3 * k).sqrt() * A(2).log() / k).sqrt() / (1 - 2 ** A("-.25"))
    require(initial + tail < 40)
    # Two approximate zeros and the complex segment
    gap = A(".01") / (10 * k**3)
    require(gap > A("2.1e-8"))
    err = A("5e-16")
    require((eps**60 + err * A(".4001")) / (1 - err * A("2.34")) < A("3e-16"))
    n = A("1e72")
    require((A("1e5") + 202 * 200) / n < A("1e-60"))
    require(A("4e-16") + A("1e-17") * 41 < A("1e-15"))
    require(
        2 * A("1e-15") / A("1e-6") + k * A("1e-15") < A("2e-8") < gap - 134 * A("1e-15")
    )
    require(26 * 1200 * A("4e-16") + A("2.1e-10") * A(".41") < A("1e-10"))
    length = A("1.01e-6")
    require((26 * length).exp() < A("1.01"))
    bound = (A("5e-16") + length**2 * A("1.01") / 8) / (1 - 1200 * length**2 / 8)
    require(bound / A(".99") < A("2e-13"))
    require(gap - 134 * A("2e-13") - A("5e-14") * A(".41") > A("2e-8"))
    require((6 * n * eps**60 + A("1e-10")) / A("2e-8") < A(".006"))


if __name__ == "__main__":
    ctx.prec = int(sys.argv[1]) if len(sys.argv) > 1 else 256
    for part in (localization, exterior, bounded):
        part()
        print(f"{part.__name__} margins passed at {ctx.prec} bits")
