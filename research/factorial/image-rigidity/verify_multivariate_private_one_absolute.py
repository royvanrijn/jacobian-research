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
    require(A("1.01") * (1 / A(140).sqrt() + A("2.02") / 1000**2) / 1000 < A(".001"))
    # Minimize .05 c^2 + .5 y at fixed c + sqrt(y)
    require(1 / A(22) - A(501) / 10**8 > 1 / A(25))
    require((1 + A(1001) / 2000**2).sqrt() < A("1.01"))


def exterior():
    b = A(".000012")
    lam = A("2e-11")
    m = A("8e9")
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

    for j in range(3):
        err = (
            20 * lam * (6 * I(j) + I(j + 1))
            + A("1e-6") * I(j + 2)
            + A(".34") * b * I(j + 3)
            + A("1e-11")
        )
        require(err < A(".001"))
    vmax = A("1.01")
    g = (1 + vmax**2).sqrt()
    require((A.pi() / g).sqrt() - A(".001") > A("1.4"))
    require(A.pi().sqrt() + A(".001") < 2)
    drift = (g + A(".5")) * A(".001") / A("1.4")
    drift += A("1.01") * (A("1e-6") * I(2) + A(".34") * b * I(3)) / A("1.4")
    drift += 27 * lam * (6 * I(0) + I(1)) / A("1.4") + A("2e-11")
    require(drift < A(".008"))
    require(A("1.4") * (A(1) + A.pi() / 8).cos() > A(".001"))
    # Endpoint, arc and final ray
    require(2 - vmax**2 + vmax > A(".99") ** 2)
    require(1 + (vmax**2 - 1) / A(".99") ** 2 < A("1.03"))
    require((A(3).sqrt() - A(".5")) / A(5).sqrt() > A(".48"))
    require(1 / A(6) - A(".0004") > A(".15"))
    require(A(".5") + 1 / A(3) - A(".515") - A(".0004") > A(".3"))
    z = A(".1")

    def moment(j):
        return factorial(j) / A(".48") ** (j + 1)

    def error(j):
        return (
            20 * lam * moment(j + 1) / (m * z)
            + 4 * moment(j + 2) / (m * z**2)
            + A(".34") * moment(j + 3) / (m * m * z**3)
        )

    wall = 40 * lam**2
    require(error(0) + 2 * wall + A("1e-11") < A(".0001"))
    require(3 * error(0) + error(1) + 11 * wall + A("1e-11") < A(".001"))
    require(A("1.01") * moment(1) + 2 * wall**2 + A("1e-11") < 10 * A(".9999"))
    require(100 * b < A(".002"))
    require(A(".008") + (A(".001") + A(".0001") * 2 / 3) / A(".9999") < A(".01"))
    # Range of the phase on the horizontal segment. Contradiction (17)
    log = (100 * m).log()
    require(2 * (log + 3 * A(20).log()) / m + 6000 * lam < A(".001"))

    def real(r, v):
        return (1 + r) ** 2 * (2 - r) / 3 - (2 + r) * v**2

    require(min(real(A(w), A(".05")) for w in (".94", "1.05")) > 1)
    require(min(real(A(w), A(".25")) for w in (".66", "1.23")) > A(".001"))
    require(min(real(A(w), A(".1")) for w in ("0", "1.9")) > A(".001"))
    require(real(A("2.1"), A(0)) < -A(".001"))
    require(2 - 2 * vmax**2 / 3 - 6000 * lam / A(".1") > 1)
    require(400 + 1 + 420 * log / m < 1000)
    require(A(".02") + 6 * log / m + 10000 * A("1e-8") * 2 + A(".04") * b * log < 1)


def bounded():
    k = A("1e6")
    eps = A("1e-160")
    radius = 100 * k
    d = 4 * eps * radius**4
    a = 20 * eps * radius
    u = (a + d) * d.exp()
    require(radius * u < A("1e-104"))
    require(k / 10 * radius**2 * u + 3 * (a + A("1.01") * d) * d.exp() < A("1e-104"))
    require(
        k**2 / 10 / (5 * k) ** 2
        + 2 * k / 10 / (5 * k)
        + k**3 / (5 * k) ** 3
        + 1 / (5 * k) ** 2
        < 1
    )
    require(A(5).log() > 1)
    require(A(1) / 3 - A(".0004") - A(".1") / 20 - A(".1") / 400 > A(".25"))
    require(A(1) / 3 - A(".0004") - A(".2") > A(".1"))
    # Green kernel and the half-plane normalization
    require(2 + (k * k + 1) / (2 * k * k) < 3)
    require(1 / (A(2).sqrt().sqrt() + A(".1")) ** 2 - 2 / k**3 > A(".3"))
    require((1 + A(2).sqrt()) ** 2 < 6)
    require(A(".3") / 6 > A(".01") and 2 * 2 * 3 < 30)
    ymin = 1 / (10 * k)
    err = A("1e-100")
    slope = 30 * k / ymin
    require((eps**60 + err * (1 + slope)) / (1 - err * (1 + 4 * k)) < A("1e-84"))
    require(A(".8") / (16 * 96) > 1 / A(4000))
    require(ymin / (4000 * k**10) > A("1e-84"))
    n = A("1e480")
    require(A("1e-84") + (A("1e17") + k * k * A("4e14")) / n < A("1e-82"))
    require(2 * A("1e-82") / A("1e-52") + k * A("1e-82") < A("1e-28"))
    require(A("1e-82") + A("2e-52") * A("4e14") < A("1e-35"))
    gap = ymin / (100 * k**3)
    require(gap - 4 * k * A("1e-35") - err * (2 + A("4e14")) > A("1e-28"))
    require(k**3 * A("1e-82") + (1 + 2 * k**2) * err * (2 + A("4e14")) < A("1e-60"))
    require((6 * n * eps**60 + A("1e-60")) / A("1e-28") < A("1e-28"))


if __name__ == "__main__":
    ctx.prec = int(sys.argv[1]) if len(sys.argv) > 1 else 256
    for part in (localization, exterior, bounded):
        part()
        print(f"{part.__name__} margins passed at {ctx.prec} bits")
