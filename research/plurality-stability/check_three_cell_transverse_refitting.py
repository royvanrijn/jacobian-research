"""Directed scalar margins for transverse refitting. Run with assertions enabled."""

from flint import arb as A
from flint import ctx

ctx.prec = 200
pi = A.pi()
f = 1 / (2 * pi).sqrt()
g = A("2e-24")
top = A("1.2e17")
a = A("1.2e13")
b = A("1.8e14")
low = A("2.7e9")
end = A(".39") * low
eps = A(".00007")
ratio = A("2.6")


def traces():
    R = top + 1000
    assert (A("15.51") * g * R * (1 + 20 / A("1e12"))).exp() - 1 < 16 * g * R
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
    for gamma, K in [(".01", 2100), (".055", 400)]:
        assert (
            A("1.001")
            * ((pi / 2).sqrt() * (2 / A(gamma) + 1) * A("8.05") + A("4.21"))
            * (1 + 100 / a)
            < K
        )
    assert A("4.21") * 12 / 11 + 12 * A("2100") / 11 / A("1e10") * 5 < A("4.9")
    assert 4 * A(".424").sin() + 2 < A("3.65") and 4 * A(".424").cos() < A("3.65")
    assert (2 * f * 80 + 2 * A("1e10") + 1) / (2 * f * b) + 120 * g * R / (2 * f) < A(
        ".001"
    )
    assert A("3.651") / (1 - (b + 200) / A("1e16")) + A("1e-5") < A("3.92")
    assert A("3.001") * (1 + 140 / b) + A("3.92") * 2100 * R / A("1e10") / b < A("3.01")
    assert (A("3.01") / (4 * (1 - 2 * A(".055"))) + A(400) / 5000) * b / (b - a) < 1
    assert 4 * A("1.01") * 5400 + 1 < 30000
    loss = 120 * g * b + 30000 / a
    assert (30800 * loss).sqrt() < A(".26") * A(".35")
    assert 2 * (30800 * loss).sqrt() < A(".26") * A(".9")
    print("Trace and one-sided removal margins passed")


def fibers():
    assert f * A("-.125").exp() * A("-2.25").exp() / A(2).sqrt() / 90 > 1 / A(3500)
    c = A(90).sqrt() + A(33).sqrt()
    assert 4 * c**2 < 3500 * (A("1.5") - A(3).sqrt() / 2) ** 2
    assert 3500 > 4 * 90
    assert (
        2 * c * A(285).sqrt()
        + (36 * 220 + 7000) * A(".0003")
        + A(14000).sqrt() / A("1e9")
        < 520
    )
    assert A(30001).sqrt() / a.sqrt() + 3000 * 70 * g * 2 ** A("1.5") * b / A(
        ".99"
    ) < A(".0003")
    for r in (a, b):
        assert (
            A(30001).sqrt() / r.sqrt() + 520 * 70 * g * 2 ** A("1.5") * r / A(".99")
            < eps
        )
    shift = (
        12 * c * ratio.sqrt() * eps
        + 1760 * eps**2
        + 2 * (246 * A(".00001") / end).sqrt()
        + 440 * A(".00001")
    )
    assert shift < A(".03")
    m = A(".06")
    assert (
        m * (A("1e5") + 3500) * eps**2 + (3500 * m / end).sqrt() * eps
        < A(".26") * (m / 2) ** 2
    )
    assert 2 * m / A(3).sqrt() < A(".07")
    print("Sorting, initial energy and winner margins passed")


def seams():
    assert A(".34") - 161 * 7000 * eps**2 - A(".001") > A(".32")
    assert (
        12 * (90 * ratio).sqrt()
        + 1440 * eps
        + 2 * A(90000).sqrt() / low
        + 360000 * eps / low
        < 200
    )
    assert 200 / A(".46") < 435
    assert 2 * (200 + A(".8") * 435) * eps / A(3).sqrt() < A(".05")
    assert A(".96") / A(".39") < ratio
    assert A(".46") - A(".12") / A(3).sqrt() > A(".39")
    assert A(".9001") + A(".12") / A(3).sqrt() < A(".97")
    assert A(".899") ** 2 - A(".801") ** 2 > A(".4") ** 2
    assert (200 + A(".91") * 435) * eps < A(".05")
    C = 2 * sum(A(i) ** 3 * f * (-(A(i - 1) ** 2) / 8).exp() for i in range(1, 41))
    assert C < 62
    D = A(".32")
    coeff = (
        (28000 / D).sqrt()
        + (28800) * eps / D
        + (90 * C / D).sqrt()
        + 90 * C * eps / D
        + 435 * 2 * f
    )
    assert coeff < 900
    assert 8 * pi * (2 * b) ** 2 * (A(-200).exp() + A(130 - 512).exp()) < A("1e-50")
    assert (A(8) * 3 / 4 / A(".99")).sqrt() * 900 < 2300
    assert (
        3000 * 70 * g * A(".96") ** A("1.5") * b / A(".99")
        + 2300 * eps / low.sqrt()
        + A("1e-24")
    ) / A(".39").sqrt() < A(".0003")
    assert 520 * 70 * g * A(".96") ** A("1.5") / A(".99") < A("7e-20")
    assert (A("7e-20") * b + 2300 * eps / low.sqrt() + A("1e-24")) / A(
        ".39"
    ).sqrt() < eps
    z = A("4e-19") * A(".39") ** A("1.5") - A("7e-20")
    assert z * a ** A("1.5") > 2300 * eps + A("1e-24")
    assert z > 2300 * A("4e-19") / low.sqrt() + A("1e-24") / low ** A("1.5")
    assert A("4e-19") * low ** A("1.5") < A(".000057")
    print("Transverse cuts and contraction passed", coeff)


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
    assert A(".96") * end > A("1e9")
    print("Local rank margins passed", score, grad)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    traces()
    fibers()
    seams()
    rank()
