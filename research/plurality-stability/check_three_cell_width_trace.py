"""Directed scalar inequalities in WT1–WT4. Requires python-flint."""

from math import factorial

from flint import arb as R
from flint import ctx


def caps():
    pi = R.pi()
    M = R(".0001")
    assert R("8.5") * R(".038") < R(".332")
    top = (pi * R(".076")).cos()
    assert (top + R(".5")) / (top - (pi * R(".32")).cos()) < R("3.6")
    ramp = R(".076") - M
    assert R(".076") / ramp < R("1.002")
    assert 2 * (R("1.002") * R(".30")).sqrt() < R("1.1")
    assert R("1.1") * M < R(".076") / 20
    assert 17 * R("1.1") < 19
    assert 19 * M < ramp / 8 and R(".30") * M**2 < ramp**2 / 4
    assert 4 * 19 + (8 * R(".30")).sqrt() < 78
    assert 98 * M / R(".0188") < R(".53")
    assert M / 2 + 2 * R(".0188") < R(".038")
    assert (8 * R(".30") / R(".47")).sqrt() < R("2.3")
    assert R("5.8") - 2 * R("2.3") > 1
    assert pi**2 * (R(1) / 48 + R(8) / 12) < 7
    assert 4 * 26 * pi / 3 < 109


def moments():
    # Integrate the upper and lower alternating polynomials on [0,1].
    def integral(n, k):
        return sum(
            R((-1) ** j) / (factorial(j) * (2 * j + k + 1)) for j in range(n + 1)
        )

    for k, left in enumerate([".7468", ".3160", ".1894"]):
        assert R(left) < integral(11, k) and integral(12, k) < R(left) + R(".0001")
    a, b, c = R(".746799"), R(".3161"), R(".189399")
    assert a - b * b / c > R(".21") and c - b * b / a > R(".05")
    assert R(".1895") < R(".44") ** 2
    assert (R(2) / 3 - R(".44") / (30 * R(".05").sqrt())) * R(".21").sqrt() > R(".274")
    assert R.pi().sqrt() / R(".274") ** 2 < 24


def radial():
    pi = R.pi()
    r = R(".93")
    d = 1 - r * r
    h = d.sqrt()
    assert h < R(".368")
    assert 2 - 8 / (3 * (1 + r)) > R(".61")
    assert (h.sqrt() + (3 + 2 * h / (r * r)).sqrt()) ** 2 < 7
    g = 1 - R(".98") ** 2
    assert g.sqrt() > R(".198")
    assert R(".015") * g / (2 * (20 - 4 * g.log()).sqrt()) > R(".000051")
    assert R(".26") / R(50).sqrt() > R(".03")
    assert 24 * (1 + R(20).sqrt()) * R(-20).exp() < R(".00001")
    # Products on B, between the far and low regions, and tilted pairs.
    assert 1 / (8 * d**2) > 1
    assert 2 * R(3).sqrt() * (R(".0001") + R(-39).exp()) + 2 * R("-11.25").exp() < R(
        ".001"
    )
    assert 2 * R(-20).exp() < R("1e-8")
    assert R("2e-8") * R(1).exp() / 2 < R("1e-6")
    assert pi.sqrt() * (R(".61") - R(".53")) - R(".0021") > R(".04")
    assert R(".03") - R(".001") - R("2e-8") > R(".01")
    assert r / 2 - 2 * d / ((1 + r) ** 2 * (1 + r * r)) > R(".39")
    assert R("1.21") * (2 / R(".39")) ** 2 * R(-2).exp() < 6
    assert R("1.21") / (1 - h / 2) ** 4 < 6
    M = R(".0001")
    assert 109 * 21 * M + 7 * 64 * R(".015") ** 2 * R("2.64") < R(".50")
    assert 109 * 46 * M + 7 * 96 * M**2 * (3 + R(2).sqrt() * 5) < R(".53")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    caps()
    moments()
    radial()
    print("WT1–WT4 scalar bounds passed")
