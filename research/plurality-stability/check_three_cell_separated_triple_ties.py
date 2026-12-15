"""Directed margins for the local separation and the one-rate contact test."""

from flint import arb as A
from flint import ctx

ctx.prec = 220
pi = A.pi()
f = 1 / (2 * pi).sqrt()
R = A("1e19")
U = R * A(".08")
e = A("2e-41")
g = A("2e-21")
lo = A("1.99e-48")


def local_fit():
    # Physical center at most 15.5, and variation on the first 32 noise lengths.
    scale = 2 * R * e
    delta = 1 / (2 * R)
    K = 262
    lam = A("3.4e-15")
    w = 20 * delta
    chi = 16 * scale * K
    assert (A("15.51") * scale * (K + 16 * delta)).exp() < 1 + chi
    assert 4 * pi * K * K / delta * A(121 - 512).exp() < A("1e-70")
    assert 3 / A(2) * A("1.01") < A("1.6")
    fill = 2 * f * 4 * pi * K / 3
    assert (fill * (1 + chi) + A("1.6") * pi * K * K * scale + A("2e-70")) / (
        1 - chi
    ) < A("3.35") * K
    assert A("6.7") * K * chi + A("1.6") * pi * K * K * scale + A("2e-70") < lam
    assert 4 * pi * K * K / delta * A(-200).exp() < lam
    assert (
        A("1.16") * (A("200.5") * 10 * delta + 10 * w) * A("1.0001") < A(".045") * lam
    )
    assert 260 / A(225) < A("1.16") and 35 / (33 - 2 * w) < A("1.16")
    assert (4 * pi / 3 * (260 + 2 * w) + 4 * lam) / 225 + A(".045") < A("4.9")
    assert (A("3.65") * 35 + 100 * lam) / (33 - 2 * w) + A(".045") < A("3.92")
    assert 6 * (1 + w) * w / A(".01") < lam
    m = A(".02")
    j = 200 * lam
    assert 4 * 30800 * K * j < (m * A(".26")) ** 2
    assert 12 * (A(90).sqrt() + A(33).sqrt()) * (610 * j).sqrt() + 16 * 110 * j < m / 3
    assert 2 * (A(246) * A(".00002")).sqrt() + 440 * m * A(".00002") < 1 / A(6)
    assert (
        m * j / (A(".00002") * m**2)
        + 2 * ((90000 * m * j * delta).sqrt() + m * 90000 * j)
        < A(".26") * (m / 2) ** 2
    )


def matching():
    H = 128
    assert (2 * pi * f / A(".999")) * (64 * e**2).exp() < A("2.52")
    assert (1 + A("1e-15")) * 2 * A("1.03") ** 2 * 45 * A("2.5") / U + A("1e-50") < A(
        "3.3e-16"
    )
    assert 17 * R * 18 * e < A("1e-14")
    assert 2 * (8 * e + e**2 * (2 * R + 1) + A("1e-100")) < A("1e-39")
    assert 100 * e * 17 * H**2 + 800 * e * H + A("1e-100") < A("1e-32")
    rf = 10**6 * (17 * (e * R + 100 * (e * R) ** 2) + 100 * e * R + R * A(-256).exp())
    assert rf < A("3e-14") and A(".0043") * 2 * f > A(".00323")
    for frac, slope, coeff, limit in (
        (".02", ".009", "5e-20", "1e-8"),
        (".005", "2e-8", "5e-25", "2e-13"),
        (".002", "4e-13", "3e-29", "1e-13"),
        (".001", "2e-13", "3e-29", None),
    ):
        a = A(coeff)
        assert A(slope) / (1 + A(frac) * R - 3 * H) + 3 * A("1e-39") / A(".39") < a
        if limit:
            assert 2 * (100 * 230 * a * H**3 + A("1e-32")) + rf + A(
                "1e-19"
            ) < 2 * f * A(limit)
        else:
            assert 46 * a * (3 * H + (3 * H) ** 2 // 4) < A("1e-22")
    assert (16 * e * R * A("1.001")).exp() - 1 < A("4e-21")
    assert 4 * A("1e-21") + 21 * A("1e-22") + 3000 * e + A("1e-100") < A("1e-20")
    assert 70 * A("1e-22") + 11000 * e + A("1e-100") < A("1e-20")
    assert (2 * 17 * 41 + 4 * pi * 2 * 101 + 16 * 2 * (42 + 3) + 1) * e * R + A(
        "1e-100"
    ) < A("2e-18")
    assert (A("2e-18") + 3 * A("1.002e-20") + 3 * A("1e-20") / R) / (2 * f) < A("3e-18")
    assert (A("3e-18") + 3 * A("1.001") * A("9e-18")) / 2 < A("1.6e-17")
    assert 3 * (120 * A("3e-17") + A("1e-22")) / A(".8") < A("2e-14")
    assert (200 * A("2e-14")) ** 2 + pi * (A("1.001") * R) ** 2 * A(-4870).exp() < A(
        "2e-23"
    )
    Q = 2 * R
    assert (34 * e * Q).exp() < A("1.001") and 4 * 17 + 2 == 70
    root = 3000 * 70 / A(".99") * e * Q ** A("1.5") + A("2e-22").sqrt()
    err = 1460 * 25 * root
    print("Local area error", err)
    assert err < A(".015")
    assert err / (2 * pi) + A("-12.5").exp() + A("1e-30") < A(".0025")
    assert 2 * (err / (2 * pi) + 6 * A("-12.5").exp()) + A("1e-30") < A(".005")
    z = A(3).sqrt() * A(".05")
    assert z * f * (-z * z / 2).exp() / 2 > A(".005")
    assert 3 / (4 * pi.sqrt()) - A(2).sqrt() * A(".055") > 1 / A(3)


def contact():
    assert 17 * A("2e-5") < A(".0009")
    for d, minimum in ((".84", "20"), ("1.36", "0")):
        k = (A(".999") * A(d) - A(".6") * A("2.002e-5") * pi.sqrt()) / (
            3 * A("1.001") * A(".411")
        )
        assert k * 100 > A(minimum)
    assert (k * (1 - A(300) / 16000) / 2) ** 2 > A(".26")
    assert (
        2 * A(1).exp() ** (-1 / A(2)) * f * (A("3.21") ** 2 / 16 + 256 * g**2).exp()
    ) < 1
    assert (A("3.21") / (2 * pi)) ** 2 > A(".26") and (16 / pi) ** 2 < 27
    for x in (A(".26"), A(27)):
        assert (2 * pi * x).sqrt() * (-x).exp() * x.bessel_i(0) > A("1.0001")
    assert 2 * A(-128).exp() / 16 < A("1e-55")
    assert A("15.41") * (-(A("15.4") ** 2) / 2).exp() < A(".003") * lo
    assert A(".003") + A(".6") * (10000 * g + A("1e-55") / lo) < A(".004")
    assert A(".001") ** 2 / A(".04") < A("1.001").log()
    assert (17 * 17 * g).exp() < A("1.001")
    assert A("1.001") ** 2 * 4 * pi * f * (64 * g**2).exp() / A(".49") < A("10.4")
    assert A("10.4") / (1 - 10000 * g * g - A("1e-55")) < 11
    assert A(".26") * A(".42") ** 2 > A(".045")
    assert (1 + 4 * A("1.421")) ** 2 < 46
    assert (-16 * 3 * A("4e-5")).exp() > A(".99")
    tilt = 2 * 46 * A(".921") ** 3 / (A(".99") * A(".045") ** 2)
    assert tilt < 40000
    assert A("2e4") * (-(A("15.39") ** 2) / 2).exp() / (10**9 * lo) < A(".001")
    radius = A("1e-5")
    assert A(".42") * 4 * radius < A("2e-5")
    assert A("15.4") - A("4.5") * 4 * radius > A("15.39")
    assert A(3).sqrt() * radius - radius > A(".7") * radius
    assert A(".99") * A(".26") * A(".7") * radius**3 * A("6e15") > 1
    charge = A(40000) / 10**9 + A("6e15") * g
    factor = 257 * 11 * charge
    print("Feedback", factor)
    assert factor < A(".148")
    assert 257 * (A(".005") + A(11) * A(".161")) < 540 * (1 - factor)
    assert 540 * charge + A(".001") < A(".03")
    for R, gap in ((1, ".00005"), (5, ".04")):
        t = 2 * radius
        assert (A(gap) - t) * A(".26") * t**2 * (
            -((R + t) ** 2) / 2
        ).exp() / (2 * pi) > 540 * g
    assert A("2.65") * A(3).sqrt() / 2 - A("2.2") > A(".04")
    assert A(3).sqrt() / 2 > A(".04")
    assert A(".00005") * 2 / A(3).sqrt() < A(".00007")
    assert A(".00005") + 3 * g < A(".0001") / A(2).sqrt()
    assert A("-.51").exp() / (2 * pi) > A(".03")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    local_fit()
    matching()
    contact()
    print(
        "Separation through e = 2e-41 and conditional contact through e = 2e-21 passed"
    )
