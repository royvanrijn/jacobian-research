"""Arb budgets for MULTIVARIATE_PRIVATE_ONE_GAMMA_SECTION.md."""

import sys

from flint import arb as A
from flint import ctx


def check(condition):
    if not condition:
        raise ArithmeticError("insufficient interval separation")


def slopes(s, l, u, R, b):
    # Negative derivative L'(q)/S of an increasing row minus q-1/2.
    def excess(q):
        return (
            q
            - A(".5")
            - (1 + R) / R * ((1 + R * q).log() + 1 - (1 + 1 / R) * (1 + R).log())
        )

    check((l - 1 - s * (A(".5") - u)).exp() < u)
    check(u - s * u * u / 2 < l - A(".004"))
    check(excess(u) > 0 and A(1) / 6 - u * u / 2 > 0)
    # Use A at the origin and W via the extremal ratio of row slopes.
    check(b * b * (R + 2) ** 2 / (4 * (R + 1) * s) < A(".56"))
    check(A(".04") * A("11.4") < b)
    count = int(float(u) * 10000 + 0.5)
    check(abs(10000 * u - count) < A(".0001"))
    for j in range(400, count):
        lo = A(j) / 10000
        hi = A(j + 1) / 10000
        m = (
            ((1 - lo) / (1 + R * lo) / (excess(hi) / R))
            .max(hi / (A(1) / 6 - hi**2 / 2))
            .max(1 / (A(".5") - hi))
        )
        surplus = l - 1 - lo.log() - s * (A(".5") - hi)
        check(hi * (s + m * surplus.max(0)) < b)
    print("verified", count - 400, "real slope intervals from S =", s)


def margins():
    # The ratio increases up to the largest allowed increasing slope.
    r = A(3)
    e = (1 + r) / r * ((1 + 1 / r) * (1 + r).log() - 1) - A(".5")
    g = (1 + r) / r * (1 - (1 + r).log() / r) - A(".5")
    check(e < 3 * g)
    check(A("-.0625") + A("-1.9375").exp() > A(".08"))
    check(A(".366") / (1 - A(".366") ** 2).sqrt() < A(".4"))
    # Angular inequality on [0,pi], including the last partial cell.
    w = A(".004")
    for j in range(31416):
        lo = A(j) / 10000
        hi = A(j + 1) / 10000
        a = (A(".4") * hi + w).min(A(".5"))
        t = lo.union(hi)
        value = (
            w.exp() * a * a / 2 - (-a).exp() * (1 - t.cos()) + A(".28") * t.sin() ** 2
        )
        check(value < A(".00002"))
        if j >= 1100:
            check(value < A("-.0005"))
    print("verified 31416 angular intervals")


def budgets():
    m = A(10**9)
    pi = A.pi()
    a, b = A(".05"), A(".3")
    mass = 1 / (2 * (a * b).sqrt())
    check(mass < A("4.1"))
    for j, cap in enumerate((20, 140, 1302), 1):

        def moment(t, j=j):
            return mass * ((A(j) + 1) / 2).gamma() / pi.sqrt() / t ** (A(j) / 2)

        if j == 3:
            check(moment(a) < 207)
        check(
            (A("1.44") * moment(a) ** (1 / A(j)) + moment(b) ** (1 / A(j))) ** j < cap
        )
    check(
        (A(".9") * 207 + A(".18") * 1302 + 3 * 20) / m.sqrt() + (2 + 24 * A("4.1")) / m
        < A(".02")
    )
    check(A("1.2") * (A("4.1") + 3 * 140) + 24 * A("4.1") / m + 2 < 550)
    check(
        33
        * m**2
        / (2 * pi)
        * (
            6 * (23 - A(".000003") * m).exp()
            + 2 * (23 - A(".005") * m).exp() / (A(".006") * m - A("5.7"))
        )
        < 1
    )
    check(A(".87") * A(18).sqrt() * A(".034").exp() / 6 < A(".9"))
    check(A(".065") - A("1.08") * A(".008") > A(".05"))
    check(A(".007") * A(".08") - A("5.7") * A(".007") ** 2 > A(".00028"))
    check(A(".0025") * A(".03") - A("5.7") * A(".0025") ** 2 > A(".000039"))
    check(A(".00041") * A(".005") - 6 * A(".00041") ** 2 > A(".000001"))
    check(A(".035").sin() > A(".03") and 1 - A("-.032").exp() > A(".03"))
    check(A(".05").sin() > A(".048") and 1 - A("-.051").exp() > A(".048"))
    check(17 / A(".048") ** 2 < 8000)
    check(21 * 6 + A("1.12") * (903 * 6 + 8000) + 1 < 25000)
    L = 40 + m.log() / 2
    rho = A(".00005")
    check(A(".366") + L / (rho * m) < A(".38"))
    check(A(".366") / A(".13") + 2 * L / (rho**2 * m) < 100)
    check(
        A(".366")
        + A("1.62") * (800 / rho + 51000 / A(".002")) / m
        + 162 * (60000 + L) / (A(".62") * m)
        < A(".6")
    )
    check(A(".4") * pi / A("1.38") ** 2 > A(".5"))
    print("verified integral, endpoint and phase budgets")


if __name__ == "__main__":
    ctx.prec = 160 + int(sys.argv[1] if len(sys.argv) > 1 else 0)
    slopes(A(15) / 8, A(".245"), A(".366"), A(2), A(".87"))
    slopes(A(2), A(".225"), A(".325"), A(3), A(".79"))
    margins()
    budgets()
