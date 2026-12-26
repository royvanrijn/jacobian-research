"""Bounds for MULTIVARIATE_PRIVATE_ONE_CRITICAL.md, with Scorer boundary checks."""

import itertools
import sys

import verify_half_line_cubic_zero_temperature as model
from flint import arb as A
from flint import ctx
from flint import fmpq as Q
from verify_half_line_cubic_zero_temperature import sample, winding


def require(condition):
    if not condition:
        raise ArithmeticError("scalar comparison failed")


def scorer():
    def certify(first, last, depth=0):
        require(depth <= 24)
        length = A(abs(first.x - last.x) + abs(first.y - last.y))
        osc = (
            length
            * (1 + abs(first.value) + abs(first.derivative))
            * (18 * length).exp()
        )
        if abs(first.value) - osc > A(".0001"):
            return 1
        mid = sample((first.x + last.x) / 2, (first.y + last.y) / 2)
        return certify(first, mid, depth + 1) + certify(mid, last, depth + 1)

    for count, (i, j, k, l) in [
        (2, (-1, 0, 810, 810)),
        (1, (131, 392, 133, 394)),
        (1, (271, 625, 273, 627)),
    ]:
        a, b, c, d = (Q(x, 100) for x in (i, j, k, l))
        require(winding(a, b, c, d)[0] == count)
        points = [sample(x, y) for x, y in [(a, b), (a, d), (c, d), (c, b), (a, b)]]
        total = sum(certify(x, y) for x, y in itertools.pairwise(points))
        if count == 1:
            mid = sample((a + c) / 2, (b + d) / 2)
            require(abs(mid.derivative) > A(".37") and abs(mid.derivative) < A(".5"))
            require(abs(mid.value) < A(".002"))
        print((i, j, k, l), "in hundredths, winding", count, "boundary segments", total)
    require(A(".02") * A("1.502") * A(".36").exp() < A(".05"))


def lattice():
    e = A("1e-24")
    b = A("1e-9")
    n = A(10) ** 72
    require(2 * (65 * A(10) ** 8 * (n.log() / n).sqrt() + 10**5 * e**2) < b**2 / 100)
    require((1 + 1 / n) ** (A(1) / 3) < 2)
    require(4 * A("1e-5") * (1 + 1 / n) ** (A(1) / 3) < A("5e-5"))
    require(A(".49") * (1 - e) > A(".4"))
    require(A(1) / A("2.01") > A(".49"))
    require(A(".999") * (1 - A(".51") * A("1.001")) / 2 > A(".24"))
    require((1 + A("1.001") ** 2) / 2 < A("1.01"))
    require(A(".24") * 8 > 1 and A("1.01") / 8 < 1)
    require(36 * 2 * (1 + 36 * 17) < 10**5)
    require(1 / A(".49") * A("1.001") < 3)
    require((12 * 4 * A("1e-10") * 2 + 6 * e) < A("1e-6"))

    # Geometric series on |epsilon s|<=.001.
    v = A(".001")
    ratio = 2 * v * A("1.001")
    w = 16 * (1 + A("1.001") ** 3)
    require(w / (12 * (1 - ratio)) < 4)
    require(w / (3 * (1 - ratio)) < 12)
    require(w / (1 - ratio) < 35)
    require(w / (12 * (1 - ratio) ** 2) < 4)
    require(A("1.001") / A(".99") + 200 * e**3 < A("1.1"))
    require((A("1.1") * 2 * v).exp() < A("1.01"))
    require(A("1.01") * A("1.1") * 2 < 4)
    print("verified localization and row estimates")


def contours():
    e = A("1e-24")
    d = A("1e-9")
    L = A(".0001")
    pi = A.pi()
    require(d**2 / L**2 < A(".000000000101"))
    require(2 * d / L < A(".0001"))
    require((A(".999") ** 3 - 3 * A("1.001") * A(".1") ** 2) / 3 > A(".3"))
    require(A("1.01") ** 3 / 3 + 4 * L * A("1.01") ** 4 + A(".00001") < A(".4"))
    require(A(".999") ** 3 * A(".03") / 8 > A(".002"))
    q = A(".499") * L
    require(2 * d**2 + 3 * e**3 + 3 * e < A(".01") * q**2)
    require(A(".05") / 3 - 4 * L - A(".001") > A(".01"))
    require(2 * pi * L / 20 - L**3 > A(".01") * L)
    require(A(5) * e**2 < L)
    # Integrals polynomial in L and the two exponential tails.
    require(3 * A(".001") * (L / e) ** 3 > 200)
    require(A("1e10").log() - 110 * e.log() < A(".001") * (L / e) ** 3)
    require(A("1e10").log() - 110 * e.log() < A(".01") * L / e**3)
    require(A("1e10").log() - 110 * e.log() < A(".1") * (L / e) ** 2)
    require(A("1e10").log() - 110 * e.log() < A(".1") * (L / e))
    require(2 * (d**2 + L**2 + 12 * L**3) < A(".001"))
    require(
        2 * (A(".01").exp() / (2 * pi) + 2 * A(-6).exp() * (1 / A(6) + 1 / A(36))) < 1
    )
    print("verified exponential and vertical contour errors")


def compact():
    e = A("1e-24")
    # Integrals on s in [0,8] and beyond.
    require(2 * A("8.2") / 3 * (A("8.2") / A(".96")).sqrt() < 16)
    require(A(16).exp() < 10**7)
    require(A("8.2") / 64 - A(".32") < -A(".18"))
    require(6 / A(8) < 1)
    require(-A(".18") * 8**3 + 6 * A(8).log() < -1)
    require(10**7 * 8 * 8**6 * 200 * e + A(100) * e < A("1e-8"))
    require(A(3) / 2 * (1 + e) ** (A(1) / 3) < 2)
    a = A("2.5e-5")
    require((13 * a).exp() < A("1.01"))
    require(A("1.01") * a + A("1e-7") < A("4e-5"))
    require(A("4e-5") + 2 * e**60 < A(".0001"))
    require(A("8.01") + a**2 < A("8.1"))
    print("verified bounded perturbations and translation")


def exterior():
    pi = A.pi()
    b = A("1e-9")
    e = A("1e-24")
    R = A(8)
    d = A("1e-4")
    # Endpoint.
    p = A(".49")
    require(A(".4999") - A(".0001") > p)
    require(
        2 / (p**4 * R**3)
        + 4 * e / p**2
        + A("6e-5") / (p**3 * R**2)
        + 100 * e / p**5
        + 4 * b**2
        < A(".08")
    )
    require(A("1.01") / p**2 + 8 * b**4 < A("4.3"))
    require(A("4.3") / A(".92") < 5)
    require(
        1000 * e / p**5 + 20 * b**2 + A("2e-5") / (p**3 * R**2) < A(".92") * A("1e-5")
    )

    # Two saddle rays.
    require(12 * b * (1 + d) ** 3 + A("6e-5") < d * (2 - d))
    require(d**2 * (1 + d) + A("3e-5") + 4 * b * (1 + d) ** 4 < d)
    beta = A(149) * pi / 180
    require((3 * beta).cos() > A(".05"))
    require((2 * beta).cos() - d > A(".46"))
    require((pi / 4 + d).cos() - d > A(".70"))
    require(35 * (1 + d) ** 2 * b + A("3e-5") < d)
    require(35 * A(".0001") < A(".004"))
    require(A(1) / 3 + A(".004") < A(".34"))

    def M(k):
        power = A(k + 1) / 2
        return power.gamma() / 2 * (A(".45") ** (-power) + A(".69") ** (-power))

    err = A(".001") * M(0) + d * M(2) + A(".34") * M(3) * R ** (-A(3) / 4) + e
    require((pi / (1 + d)).sqrt() - err > A("1.4"))
    require((pi / (1 - d)).sqrt() + err < A("2.2"))
    require((A("1.01") * M(1) + e) / A("1.4") < A("1.4"))
    fourth = 16 * M(0) + 32 * M(1) + 24 * M(2) + 8 * M(3) + M(4)
    second = 4 * M(0) + 4 * M(1) + M(2)
    require(A("1.01") * A("5e-5") / 6 / R.sqrt() < A("4e-6"))
    require(10 * b * fourth + A("4e-6") * second + e < A(".0001"))
    require(A("1.4") * R ** (A(3) / 4) > A("1.1"))
    require(A(".70") - A("1.4") / R ** (A(3) / 4) - 5 / R ** (A(3) / 2) > A(".15"))
    require(1 + d + A("1.4") / R ** (A(3) / 4) + 5 / R ** (A(3) / 2) < 2)
    require(A(2) / 3 * (3 * pi / 8).cos() > d)
    print("verified endpoint, saddle and exterior derivatives")


def phases():
    e = A("1e-24")
    require((1 + e) ** (A(2) / 3) * 8 < A("8.01"))
    require(4 * e**57 + A("4e-5") < A(".31") * 3 / 2)
    require(A(2).sqrt() * (1 + e) < A("1.5"))
    require(2 * A("1.5").sqrt() < 3)
    require(A(".0001") * A("1.5") ** (A(3) / 2) + A("1e-5") < A(".001"))
    require((A(".001") + 3 + A(".001")) / A(".15") < 21)
    require(3 * 22 + A(".001") < 70)
    require(70 * A("1e-9") ** 3 + 2 * e**40 < 2 * A.pi())
    require(A(".15") / 2 > A(".001") + 2 * e**37)
    print("verified consecutive phase labels and derivative margins")


if __name__ == "__main__":
    ctx.prec = 256 + int(sys.argv[1] if len(sys.argv) > 1 else 0)
    model.COEFFICIENTS, model.TAIL, model.DERIVATIVE_TAIL = model.initial_coefficients()
    scorer()
    lattice()
    contours()
    compact()
    exterior()
    phases()
