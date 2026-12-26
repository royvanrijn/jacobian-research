"""Scalar checks for MULTIVARIATE_PRIVATE_ONE_MOVING_CUTOFF.md."""

import sys
from fractions import Fraction as F

from flint import arb as A
from flint import ctx


def require(test):
    if not test:
        raise ArithmeticError("scalar comparison failed")


def geometry():
    s = A(17) / 40
    pi = A.pi()
    require(s * A(".02") ** 2 / 6 > A(".00002"))
    require(A(4) / 3 / 30 > 1 / A(24))
    require((-5 * s / 8).exp() < A(".77"))
    require(s / A("1.39") > A(".25"))
    require(1 / A(3).sqrt() < A(".702"))

    # The crossing v=2R on the subcritical side.
    def bracket(t):
        return 11 - 15 * F(3, 2) * t - 25 * F(1, 2) * t * t

    require(bracket(F(2, 5)) == 0 and bracket(F(1, 5)) == 6)
    require(A(".5") * 6 / A("1.6") > A("1.8"))
    require(F(18, 10) / 24 == F(75, 1000))
    # 2R(alpha+5R) <= 6R and 1.5 alpha + .075 Y R
    # dominates 1e-6 * 4(alpha+5R)^2 using alpha+5R <= 3.
    require(A(".075") * s / 5 > 12 * A("1e-6"))
    # The crossing v=R on the supercritical side.
    u = A(".82").sqrt()
    require(-u.log() < 2 * (u - A(".1")) / 9)
    require(u / A("1.01") < A(".91"))
    require(A(".06") > 16 * A("1e-6"))
    require(A(".06") / 8 > A("1e-6") * pi**2)
    require(pi < A(320) / 96)
    require(2 + A(2) * (A(4) / 3) ** 2 * 48 / 3 < 60)
    require(A(320) * 24 < 90**2)
    require(pi.sqrt() / 90 < A(".25"))
    # The four estimates for -Z in (9).
    require(A(1) / (160 * 320**2) > A("1e-8"))
    require(pi**2 / (2 * A(".01") ** 2) < 50000)
    require(A(1) / (48 * 2 * 4 * 50000) > A("1e-8"))
    require(A(1) / (4 * 17 * 2 * 60**2) > A("1e-8"))
    require(A(1) / (4 * 320**2) > A("1e-8"))
    require(1 + A(".01").log() + A(45) / 16 + A(".06") < 0)
    require(A(".01") * 2 / pi > A(".006"))
    require(A(".003") * A(".1") ** 2 / pi**2 > A("3e-6"))
    print("verified real balance, both crossings and angular margins")


def endpoint():
    pi = A.pi()
    require(A(100).log() + A(45) / 16 + 1 < 9)
    require((A(45) / 16 + 20 / A(14) + 2 + A(14).log() / 2) / 14 < 1)
    require(A(32).exp() / 32 < 10**14)
    require(A(".01") * A(".0015") - 3 * A(".0015") ** 2 > A(".000007"))
    require(A(".01") * (A(".01") * pi).exp() * pi < A(".034"))
    require(1 / (1 + A(2).exp()) > A(".1"))
    require(1 - A("-.99").exp() > A(".5"))
    require(2 * A(".98") ** 2 / pi**2 * A("-.1").exp() - A(".02") ** 2 > A(".1"))
    require(A(".016") * (A(".016") * pi).exp() * pi / A(".98") < A(".06"))
    require(2 / F(5, 1000) == 400 and 4 / F(5, 1000) ** 2 == 160000)
    require(2 * pi**2 + 7 * 400 * pi + 7 * 160000 < A(10) ** 16)
    require(A(-1).exp() > A(".3"))
    require(A("1e-5") * 2 / pi**2 > A(".000002"))
    print("verified endpoint, switching and order-change estimates")


def saddle():
    require(A(".05") * A("1.77") < -A(".9").log())
    require(1 / (1 + 9 / (2 * (A(17) / 40))) > A(".05"))
    require(1 - A(-1).exp() > A(".63"))
    require(A(".63") / 24 > A(5).sqrt() / 90)
    require(A(".3") - 10 / A(64) ** 2 * 24 / A(".63") > A(".1"))
    require(1 / (A(90) ** 3 * A(5).sqrt()) > A("5e-7"))
    require(4 / A(1280) ** 2 > A("5e-7"))
    require(A(".63") ** 3 / 24 > A(".01"))
    require(A(".4") * A("1e-6") * A("5e-7") > A("1e-13"))
    require(A(".2") * A(".009") ** 2 / (90**2 * 5) > A("1e-13"))
    # Uniform lower bound on m h^4, also valid on the log disks.
    scale = A(9) * 10**15 * 32 / 90**4
    require(125 / scale.sqrt() + 50 / scale < A(".02"))
    require(
        (A("1.2") * (50 * 4 + A(".9") * 79) + 15) / scale.sqrt() + 48 / scale
        < A(".011")
    )
    require(A(1) / A(23).sqrt() - A(".02") > A(".18"))
    print("verified shortened saddle rectangle and dilation bounds")


def phases():
    require(4 * A("1e-10") * 320**2 < A(".00005"))
    require(A(".00005") * 24 * 17 < A(".5"))
    require(6 / A(10) ** 16 + 3 * A("1e-10") < A("1e-8") * A(".99") ** 2)
    require(A(5) / (A("1e-10") * 10**16) < A(".001"))
    require(A(3) / A(".999") < 4)
    require(A(".23") > A("1.77") / 8)
    require(A(3) / (8 * 56) > A(".006"))
    require((20 / A(32) + 20) / 10**16 < A(".001"))
    require(A(10) ** 8 * ((A(10) ** 22).log() / 10**22).sqrt() < A(".008"))
    print("verified local disks, phase margin and example")


if __name__ == "__main__":
    ctx.prec = 160 + int(sys.argv[1] if len(sys.argv) > 1 else 0)
    geometry()
    endpoint()
    saddle()
    phases()
