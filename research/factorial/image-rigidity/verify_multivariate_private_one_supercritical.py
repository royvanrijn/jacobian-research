"""Scalar enclosures in MULTIVARIATE_PRIVATE_ONE_SUPERCRITICAL.md."""

import sys

from flint import arb as A
from flint import ctx


def require(test):
    if not test:
        raise ArithmeticError("scalar comparison failed")


def geometry():
    t = A(".35")
    for a, b in [(1, 3), (3, 1), (2, 5), (5, 2)]:
        d = b - a
        u = (1 + d * t / a).log()
        v = (A(b) / a).log()
        L = (a + d * t) * u - b * t * v
        Lp = d * u + d - b * v
        require(t - 1 - t.log() + L + (1 - t) * Lp < 0)
    t = A(".16")
    mean = ((1 - t * t) / 2 + t * t.log()) / ((1 - t) * (-t.log() - 1 + t))
    require(mean / (3 - 2 * t - 2 * (1 - t) * mean) > A(".1"))
    require(A("-3.8125").exp() > A(".02"))
    require(A("-.625").exp() < A(".54"))
    require(A("-.28").exp() / A(1).exp() < A(".28"))
    # Angular loss at the unshifted endpoint.
    r = A("1.03")
    require((1 + (r - 1) * r.exp() - r * r / 2 - r**3 / 3) / r**4 < A(".18"))
    require((1 - r / 3 - A(".555") * r * r) * (-r).exp() > A(".022"))
    require((1 + (A(3).sqrt() * r).cos()) / A.pi() ** 2 > A(".07"))
    require(A(".07") * (-r).exp() > A(".02"))
    print("verified four exceptional rows, balance and angular margins")


def integrals():
    h = A(1) / 4
    a, b = A(".4"), A(".2")
    mass = 1 / (2 * (a * b).sqrt())
    require(mass < 2)
    for j, cap in enumerate((5, 17, 79), 1):

        def moment(t, j=j):
            return mass * ((A(j) + 1) / 2).gamma() / A.pi().sqrt() / t ** (A(j) / 2)

        if j == 3:
            require(moment(a) < 4)
        require(
            (2 * moment(a) ** (1 / A(j)) + A(".5") * moment(b) ** (1 / A(j))) ** j < cap
        )
    require(22 * A(22).sqrt() * A(".002").exp() / 6 < 18)
    require(A("1.2") * (2 + 13 * 17) + 3 < 280)
    require(1 / A(23).sqrt() - A(".02") > A(".18"))
    require(18 * 4 + A(".18") * 79 + 4 * 5 < 110)
    require(
        110 * h ** A("1.5") / A(10**9).sqrt() + 50 * h ** A("6.5") / 10**9 < A(".02")
    )
    require(1 - A("-.35").exp() > A(".24"))
    require(A(".25").sin() > A(".24"))
    require(A(".85") ** 2 * A(".002") - A(".00034") > A(".001"))
    require(A(".01") * A(".0015") - 3 * A(".0015") ** 2 > A(".000007"))
    require(A(".08") / 2 - 3 * A(".08") ** 2 > A(".02"))
    require(A("1.06") * 17 / A(".24") ** 2 + 4 * 5 + A("1.06") * 55 * 3 + 1 < 1000)
    print("verified scaled Gaussian and endpoint budgets")


def phases():
    h = A(1) / 4
    m = 10**9 / h**7
    d = h**4 / 10**4
    require(3 * m.log() / m < d * h / 10)
    require(80 / (d * m) < A(".001") * h)
    require(320 / (d**2 * m) <= 33 / h)
    require(
        4000 / (d * m * h ** A("1.5")) + 4200 / (A(".001") * m * h**6) < A(".025") * h
    )
    require(120 * (4100 / h**4 + 3 * m.log()) / (h * h * m) < A(".001") * h)
    require(A(".9") * A.pi() / 4 > A(".5"))
    print("verified phase budgets at maximum h")


if __name__ == "__main__":
    ctx.prec = 160 + int(sys.argv[1] if len(sys.argv) > 1 else 0)
    geometry()
    integrals()
    phases()
