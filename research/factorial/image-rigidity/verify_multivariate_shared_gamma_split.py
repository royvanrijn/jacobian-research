"""Scalar bounds for MULTIVARIATE_SHARED_GAMMA_SPLIT.md, using Arb balls."""

import sys

from flint import arb as A
from flint import ctx


def require(test):
    if not test:
        raise ArithmeticError("Uncertified interval or failed inequality")


zero, one = A(0), A(1)


def moments(r, increasing, left, right):
    # Integrals of g and s*g, with g=(1-s)/(1+rs) or s/(1-rs).
    if not increasing:
        r = -r
    if r == 0:
        u, v, w = [(right**j - left**j) / j for j in (1, 2, 3)]
    else:
        u = ((1 + r * right) / (1 + r * left)).log() / r
        v = (right - left - u) / r
        w = ((right**2 - left**2) / 2 - v) / r
    return (u - v, v - w) if increasing else (v, w)


def rows():
    p = A(".14")
    for inc, last in [(True, 7000), (False, 875)]:
        for i in range(last):
            lo, hi = A(i) / 1000, A(i + 1) / 1000
            low, high = (hi, lo) if inc else (lo, hi)

            def integ(t, a, b, c, d, inc=inc):
                v, w = moments(t, inc, a, b)
                return c * v + d * w

            def surplus(y, low=low, high=high):
                return integ(low, y, one, 1, -1) - integ(high, zero, y, 0, 1)

            B = surplus(p)
            top = integ(high, p, one, 1, -1) - integ(low, zero, p, 0, 1)
            E = surplus(zero)
            # K_{1/2}-K_p is negative up to the crossing.
            k = p / (p + A(".5"))
            G = (
                integ(high, zero, p, 0, p - A(".5"))
                + integ(high, p, k, -p, p + A(".5"))
                + integ(low, k, A(".5"), -p, p + A(".5"))
                + integ(low, A(".5"), one, A(".5") - p, p - A(".5"))
            )
            require(B > 0 and E >= (one / 7 if inc else zero) and hi * top < A(".6"))
            slope = (1 - p) / (1 + lo * p) if inc else p / (1 - hi * p)
            require(slope < 8 * B)
            require(A(".25") + hi * surplus(A(".25")).min(0) > A(".11") * hi * top)
            late = integ(low, zero, A(".75"), 0, 1) - integ(high, A(".75"), one, 1, -1)
            # late may be negative.
            require(A(".25") + hi * late.min(0) > A(".11") * hi * top)
            u = A(".12")
            if inc:
                cost = lo**3 * B / (1 + lo)
                for _ in range(5):
                    u = (1 - u) * (A(".095") - A("5.5") * (A(".5") - u) - cost).exp()
            require(hi * u < A(".15"))
            eps = (1 + hi if inc else one) * u**2 / (2 * (1 - hi * u) ** 2)
            require(eps < A(".11") * B and G > A(".36") * eps)
    print("verified 7000 increasing and 875 decreasing slope intervals")


def scalar():
    # Endpoint estimates at the extremes of the Z and E cells.
    for i in range(4000):
        b = A(i) / 1000
        r = (A(".095") - A(".36") * A("5.5") - A(".89") * b).exp()
        a = A("5.5") + 8 * (b + A(".001"))
        require(r < A(".153") and a * r < A("1.06") and a * r / (1 + r) ** 2 < A(".78"))
        require(
            (A("5.5") + 7 * (b + A(".001")))
            * (A(".095") - A("2.75") - A(".89") * b).exp()
            < A(".42")
        )
    print("verified 4000 surplus intervals")
    # Two real barrier and saddle margins, and angular losses.
    p = A(".14")
    l = A(".095")
    u = A(".12")
    require((1 - u) * (l - A("5.5") * (A(".5") - u)).exp() < u)
    require(-(1 - u).log() - A("2.75") * u**2 < A(".089"))
    loss = (
        A("5.5") * (A(".25") - p * (1 - p)) / 2
        - (1 + l.exp()).log()
        - p * p.log()
        - (1 - p) * (1 - p).log()
        + p * l
    )
    require(1 / (4 + 4 * l.cosh()) > A(".124"))
    require(loss - u**2 / (4 * A(".124")) > A(".003"))
    print("verified saddle and divider margins")


def budgets():
    # The upper envelopes in the proof decrease in m.
    m = A(10**6)
    pi = A.pi()
    require(
        70
        * m**2
        / (2 * pi)
        * (
            A(".4") * (11 - A(".000042") * m).exp()
            + 4 * (60 - A(".00017") * m).exp()
            + 2 * (60 - A(".005") * m).exp() / (A(".01") * m - 26)
        )
        < 1
    )
    require(14 * m * (-A(".0000256") * m).exp() < 1)
    require(
        A(".5")
        - A(".78") / 2
        - A(".78") * A(".16") * A(".16").exp() / 6
        - A(".02") / (6 * A(".98") ** 2)
        > A(".08")
    )
    a, b = A(".08"), A(".4")
    mass = 1 / (2 * (a * b).sqrt())
    require(mass < A("2.8"))
    for j, cap in enumerate((10, 47, 302), 1):

        def moment(t, j=j):
            return mass * ((A(j) + 1) / 2).gamma() / pi.sqrt() / t ** (A(j) / 2)

        if j == 3:
            require(moment(a) < 70)
        require(
            (A("1.18") * moment(a) ** (one / j) + moment(b) ** (one / j)) ** j < cap
        )
    require(
        (A("3.2") * 70 + A(".18") * 302 + 50) / m.sqrt() + (2 + 48 * A("2.8")) / m
        < A(".35")
    )
    require(A("1.2") * (A("2.8") + 3 * 47) + 48 * A("2.8") / m + 2 < 200)
    require(A(".24") + 1340 / (A(".005") * m) + 110 * 1850 / m < A(".72"))
    require(A(".28") * 16 * pi / 25 > A(".5"))
    print("verified integral budgets and angular gap")


if __name__ == "__main__":
    ctx.prec = 160 + int(sys.argv[1] if len(sys.argv) > 1 else 0)
    rows()
    scalar()
    budgets()
