"""Directed scalar margins for transverse refitting. Run with assertions enabled."""

from flint import arb as A
from flint import ctx

ctx.prec = 200
pi = A.pi()
f = 1 / (2 * pi).sqrt()
g = A("2e-21")
top = A("2.4e14")
a = A("6.5e10")
b = A("5.55e11")
low = A("1.2e7")
end = low / 2
eps = A(".000073")
start = A(".00032")


def traces():
    R = top + 1000
    assert (A("15.51") * g * R * (1 + 20 / a)).exp() - 1 < 16 * g * R
    assert (A("15.51") * g * 4 * b).exp() < A("1.01")
    assert 2 * b * g < A("2e-5")
    assert A("2.25") / 2 < pi / 2 and A("1.125").cos() > A(".35")
    assert 4 * pi * R**2 * A(130 - 512).exp() < A("1e-100")
    assert 4 * pi * R**2 * A(-200).exp() < A("1e-40")
    assert (2 * f * 4 * pi / 3 * (1 + 16 * g * R) + A("1.6") * pi * g * R) / (
        1 - 16 * g * R
    ) < A("3.35")
    assert A("6.7") * 16 + A("1.6") * pi + 1 < 120
    assert A("3.35") / (2 * f) * (1 + 40 / a) < A("4.21")
    assert A("2.4") * A("3.35") < A("8.05")
    for gamma, K in [(".01", 350), (".035", 98)]:
        assert (
            A("1.001")
            * (f * (1 / A(gamma) + 1) * A("8.05") + A("4.21") / 4)
            * (1 + 100 / a)
            < K
        )
    assert A("4.21") * 12 / 11 + 12 * A("350") / 11 / A("1e8") * 5 < A("4.9")
    assert 4 * A(".424").sin() + 2 < A("3.65") and 4 * A(".424").cos() < A("3.65")
    assert (2 * f * 80 + 2 * A("1e8") + 1) / (2 * f * b) + 120 * g * R / (2 * f) < A(
        ".001"
    )
    assert A("3.651") / (1 - (b + 200) / A("2e13")) + A("1e-5") < A("3.92")
    assert A("3.001") * (1 + 140 / b) + A("3.92") * 350 * R / A("1e8") / b < A("3.01")
    assert (A("3.01") / (4 * (1 - 2 * A(".035"))) + A(98) / 1350) * b / (b - a) < 1
    assert 1350 + A(303) / 4 < 1430
    assert 4 * A("1.01") * 1430 + 1 < 5900 * A(".99")
    loss = 120 * g * b + 5900 / a
    assert (30800 * loss).sqrt() < A(".26") * A(".35")
    assert 2 * (30800 * loss).sqrt() < A(".26") * A(".9")
    print("Trace and one-sided removal margins passed")


def fibers():
    assert f * A("-.125").exp() * A("-2.25").exp() / A(2).sqrt() / 90 > 1 / A(3500)
    c = A(90).sqrt() + A(33).sqrt()
    assert 4 * c**2 < 3500 * (A("1.5") - A(3).sqrt() / 2) ** 2
    assert 3500 > 4 * 90
    assert 2 * c * A(285).sqrt() + A(14000).sqrt() / end < 515
    assert 36 * 220 + 7000 == 14920
    den = A(".99") - 70 * 14920 * 2 * b * g
    assert den > A(".987") and 515 * 70 / den < 36600
    assert (A("4.04") * 1430 + 1) / den < 5900
    for H in (a, b):
        assert (5900 / H).sqrt() + 36600 * g * 2 ** A("1.5") * H < start
    print("Sorting and initial energy passed")


def step(first):
    # Outer fit and repeatable annular step respectively
    if first:
        E, H, Q = start, a, A(2)
        sector, offset, shift = map(A, (".12", ".139", ".16"))
        left, right, cap, shrink, box = map(A, (".47", ".67", ".80", ".33", ".97"))
        length, height, slope, price = A(".08"), 170, 362, 2300
    else:
        E, H, Q = eps, end, A(3)
        sector, offset, shift = map(A, (".06", ".07", ".05"))
        left, right, cap, shrink, box = map(A, (".58", ".815", ".89", ".50", ".95"))
        length, height, slope, price = A(".22"), 205, 354, 1600
    delta = A("5e-6")
    error = (
        12 * (A(90).sqrt() + A(33).sqrt()) * Q.sqrt() * E
        + 1760 * E**2
        + 2 * (246 * delta / H).sqrt() + 440 * delta
    )
    assert error + A(".03") < sector
    assert A(".03") * H > 16000
    assert (
        A(".06") * (1 / delta / H + 3500) * E**2
        + (3500 * A(".06") / H).sqrt() * E < A(".26") * A(".03")**2
    )
    assert 2 * sector / A(3).sqrt() < offset
    assert 2 * offset < A(".96") * shrink
    assert right - left - 161 * 7000 * E**2 - A(".001") > length
    assert (12 * (90 * Q).sqrt() + 1440 * E
            + 2 * A(90000).sqrt() / H + 360000 * E / H < height)
    assert height / left < slope
    assert 2 * (height + right * slope) * E / A(3).sqrt() < shift
    assert box / shrink < 3 and cap + shift < box
    assert left - offset > shrink and cap + offset + A(".0001") < A(".97")
    assert 20 / H < A(".0001")
    assert (cap - A(".001"))**2 - right**2 > A(".35")**2
    assert sector < A(".35") and shift + slope * E < A(".35")
    assert left - A(".0001") > max(sector, shift + slope * E)
    C = 2 * sum(A(i)**3 * f * (-(A(i - 1)**2) / 8).exp() for i in range(1, 41))
    assert C < 62
    coeff = ((28000 / length).sqrt() + 28800 * E / length
             + (90 * 62 / length).sqrt() + 90 * 62 * E / length + slope * 2 * f)
    debit = (A("4.04") * 3 / 4 / A(".987")).sqrt() * coeff
    print("Sector, seam and mixed debit", error, coeff, debit)
    assert debit < price
    assert 36600 * box ** A("1.5") + A("1e-24") / (g * H ** A("1.5")) < 35000
    high = b if first else A(".33") * b
    minimum = a if first else low
    assert (35000 * g * high + price * E / minimum.sqrt()) / shrink.sqrt() < eps
    if first:
        assert 35000 + price * E / (g * a ** A("1.5")) < 400000 * shrink ** A("1.5")


def contraction():
    assert 8 * pi * (2 * b)**2 * (A(-200).exp() + A(130 - 512).exp()) < A("1e-50")
    assert A(".33") * a > 32 * low
    assert 35000 + 1600 * 400000 / (16 * low).sqrt() < 400000 / A(8).sqrt()
    bound = 400000
    for i, nxt in zip(range(4, -1, -1), (240000, 220000, 250000, 340000, 550000)):
        assert (35000 + 1600 * bound / (2**i * low).sqrt()) * A(8).sqrt() < nxt
        bound = nxt
    assert bound * g * low ** A("1.5") < A(".000057")
    print("Final root energy below", bound * g * low ** A("1.5"))


def rank():
    X = A(".000057")
    assert 2 * A(640).sqrt() * (A(90).sqrt() + A(33).sqrt()) + 3520 * X < 772
    err = 772 * (1 + f / 2) * X + A(7000).sqrt() * X + 35000 * X**2
    t = 5 - A("1e-12")
    assert (-t * t / 2).exp() + A("1e-16") < A(".00001")
    assert 2 * (t + 1 / t) * (-t * t / 2).exp() + A("1e-16") < A(".0001")
    score = f * err + A(".00001")
    grad = 4 * A("-.5").exp() * f * err + A(".0001")
    assert score < A(".024") and grad < A(".057")
    assert (A(".16") * (A(3) / 2).sqrt()).erf() / 4 > 2 * A(".024")
    assert A(2).sqrt() * (A(".16") + A(".057")) < 3 / (4 * pi.sqrt())
    assert A(".96") * a > A("6e10")
    print("Local rank margins passed", score, grad)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    traces()
    fibers()
    step(True)
    step(False)
    contraction()
    rank()
