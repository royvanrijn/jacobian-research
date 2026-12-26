"""Scalar checks for MULTIVARIATE_PRIVATE_ONE_SUBCRITICAL.md."""

import sys

from flint import arb as A
from flint import ctx


def require(condition):
    if not condition:
        raise ArithmeticError("scalar margin failed")


def interpolation(e, b):
    # e bounds epsilon and b bounds epsilon |H|.
    require(65 * A(10) ** 8 / A("5e25").sqrt() < A(".001"))
    require(A("5e25") * A(14).log() > 1 / e**2)
    require(A("1e30") * A(".3") ** 4 > A("5e25") * A("1e30").log())
    require(A(".001") * (1 + e**2).sqrt() < b)

    # Euler remainder and amplitude as functions of q.
    r = A(".03")
    require((1 / A(6) + 1 / A(4)) * 4 / A(".9") < 10)
    require(10 / (A(".1") - r) < 150)
    log_der = 1 / (1 - r) + 150 * e**2
    amp = (r * log_der).exp()
    require(amp < A("1.1"))
    require(log_der * amp < 2)
    require((log_der / 2 + 150 * e**2) * amp < 3)

    # Taylor coefficients and their log-order derivatives.
    require(1 / (3 * (1 - r)) < A(".35"))
    require(1 / (1 - r) < A("1.1"))
    require(2 / (1 - r) < A("2.1"))
    require(2 / (1 - r) ** 2 < A("2.2"))
    require(1 / (6 * (1 - r) ** 2) < A(".20"))
    require(1 / (2 * (1 - r) ** 2) < 2)
    require(1 / (1 - r) ** 2 < A("1.1"))
    print("verified localization, example and interpolation")


def contour(e, b):
    L = A(".01")  # epsilon L
    pi = A.pi()
    require(1 + A(".5") * e**2 / L < A("1.001"))
    require((A("1.001") ** 2 + 1 / A(16)).sqrt() < A("1.2"))
    require(1 + A("1.01") * b / L < A("1.12"))
    require((A("1.12") ** 2 + 1 / A(16)).sqrt() < A("1.2"))
    s = A("1.2") * L
    require(s < A(".03"))
    require(b * s + s**2 / 2 + A(".35") * s**3 < A(".0002"))
    require(2 * pi * L / 4 - A(".0002") > A(".00002"))
    require(
        b * s + (L**2 / 16 - (A(".88") * L) ** 2) / 2 + A(".35") * s**3 < -A(".00002")
    )
    u = A(".999") * L
    require((b + A("2.5") * e**2) * u - u**2 / 2 < -A(".00002"))
    # eps^-38 exp(-c/eps^2) is increasing on this range.
    c = A(".00002")
    require(2 * c / e**2 > 38)
    require(A(1000).log() - 38 * e.log() - c / e**2 < 0)

    # Vertical wall and moving endpoint.
    w = L / 4
    require(b + w / 2 + A(".35") * w**2 < A(".01"))
    require(2 * e**2 + A("1.1") * (b + w + A("1.1") * w**2) < A(".01"))
    dot = A(".20") * w**2 + (b + w + A("1.1") * w**2) / 2
    require(dot < A(".01"))
    require(2 * (4 * e**2 + A("1.1") * dot) < A(".04"))
    # Bound integrand separately on v<=1 and v>=1.
    k = 2 * pi - A(".01")
    require(A(".01").exp() / (2 * pi) + 2 * (-k).exp() * (1 / k + 1 / k**2) < 1)
    v = w / e**2
    require(v > 1 and (5 * v).log() < k * v)
    require(A(".5") + A(".02") < 2)
    require(A("2.2") * e < 2)
    require(A(".25") + A(".01") + A(".04") + 1 < 10)
    print("verified rectangle, saddle shift and wall bounds")


def saddle(e, b):
    z = A("1.01")
    require(1 + A("1.1") * z**2 * b < z)
    require(A("1.1") * z**2 < A("1.2"))
    require(1 / (1 - A("2.1") * z * b) < z)
    require(2 * z**3 < 3)
    require(A(".35") * z**3 + A("1.2") ** 2 * b / 2 < A(".4"))
    require(A(".20") * z**3 < A(".22"))
    require(A("1.1") * (z * b + A(".01")) < A(".02"))
    require(A("2.2") * z / 2 < 2)
    require((A("1.1") * z + A("2.2") * 3 * b) / 2 < 2)
    require(2 * z < 3)
    require(3 * z + 6 * b < 4)

    # Gaussian integrals. The factor 2/sqrt(2*pi) for the full saddle is <1.
    require((A(".01") ** 2 / A(".04")).exp() < A("1.01"))
    r = A(".47")
    moments = [(A.pi() / r).sqrt() / 2, 1 / (2 * r)]
    for j in range(2, 5):
        moments.append((j - 1) * moments[j - 2] / (2 * r))
    caps = list(map(A, ["1.4", "1.2", "1.6", "2.4", "4.6"]))
    for v, lim in zip(moments, caps, strict=True):
        require(A("1.01") * v < lim)
    u, v, w, t, p = caps
    require(2 * z * (u + v) + A("1.1") * z * (w + t) + e < 50)
    require(4 * (u + v) + A("2.2") * (w + t) + e < 50)
    require(3 * u + A("2.2") * w < 10)
    require(2 * v + A(".35") * t + 2 + e < 50)
    require(2 * w + A(".35") * p + 2 + e < 50)
    require(3 * v + A(".22") * t + 10 + e < 50)
    print("verified saddle and endpoint derivatives")


def sector(e, b):
    g = (2 * A.pi()).sqrt()
    tail = 2 * A("-.5").exp()
    require((1 - tail / 2) / 2 > A(".16"))
    require(g / 2 * A(-2).exp() > A(".16"))
    require(tail * 3 / 2 < 3)
    require(g / 2 + 53 * e < A("1.3"))
    require(50 * (e + b) < A(".06"))
    require((A("1.3") + e**30) / (g * A(".94")) < A("-.55").exp())
    require(A(".4") * b < A(".0005"))
    require((A(".5005") / A(".4995")).sqrt() < A("1.01"))
    a = A("4.1")
    require((A(".1") ** 2 + 16).sqrt() < a)
    err = A(".4") * e * a**3
    require(g * (A(".005") + err).exp() * (err + 50 * e * (1 + a)) + 50 * e < A("1e-5"))
    require((1 - A(-1).exp()) / 4 > A(".158"))
    require(1 + A(".1") * g * A(".005").exp() < A("1.3"))
    require(A(".158") > A(".13") + A("1e-5") + e**30)
    require((1 + A(".5") ** 2).sqrt() < A("1.2"))
    require(A(".5005") / 4 - A(".4995") < -A(".37"))
    require(g * A("1.06") < 3)
    require(A(".16") - 53 * (e + b) > A(".09"))
    require(
        3 * (1 + A("1.2") * 4) * (-A(".37") * 16).exp() + e**29 * (e + A("1.2") * b)
        < A(".09")
    )
    print("verified Gaussian lower bounds and sector at the roots")


def phases(e, b):
    require(A("1.01") * (1 + e**2).sqrt() < A("1.02"))
    require((A("1.02") ** 2 + 1 + e**2).sqrt() < A("1.5"))
    require(A(".16") - 50 * (b + e) > A(".1"))
    require(10 / A(".94") + 500 * (1 + 3 / A(".16")) < 10**5)
    require(A("1.2") * b * A("1.5") + 10**5 * e * A("2.5") < A(".004"))
    require(A("2.5") / A(".16") + A(".004") < 20)
    require(50 / A(".94") + 500 < 10**4)
    require(A(".22") * b * A("1.5") ** 2 + 10**4 * e * A("2.5") < A(".001"))
    require(20 * (e + b) * e**4 < 1)
    require(2 * e**17 < A(".0001"))
    require((A(".001") + 10 + A(".0001")) / A(".015") < 1000)
    require(20 * (1000 + A(".5")) + A(".001") < 21000)
    require(A(".021") + 2 * e**25 < 2 * A.pi())
    require(A(".015") / 3 > A(".001") + A(".0001"))
    print("verified order and field comparisons and phase labels")


if __name__ == "__main__":
    ctx.prec = 160 + int(sys.argv[1] if len(sys.argv) > 1 else 0)
    epsilon = A("1e-10")
    radius = A(".0011")
    for test in (interpolation, contour, saddle, sector, phases):
        test(epsilon, radius)
