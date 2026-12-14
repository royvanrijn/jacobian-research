"""Exact rational error replay of the proposed disk constraint."""

from fractions import Fraction as Q
from math import comb, factorial, isqrt

from flint import fmpq
from flint import fmpq_poly as Poly

# fmt: off
COEFFICIENTS = (
2302837310, 1991601680, 1711164384, 1459073085, 1233040612, 1030935264, 850771620,
690701836, 549007391, 424091284, 314470635, 218769689, 135713200, 64120167,
2897917, -48963484, -92396520, -128261213, -157349830, -180391332, -198055560,
-210957196, -219659479, -224677721, -226482608, -225503310, -222130406, -216718639,
-209589494, -201033632, -191313167, -180663806, -169296853, -157401092, -145144545,
-132676119, -120127152, -107612849, -95233631, -83076389, -71215661, -59714715,
-48626575, -37994962, -27855174, -18234904, -9154994, -630143, 7330449,
14722480, 21545985, 27804833, 33506250, 38660388, 43279928, 47379713,
50976418, 54088242, 56734636, 58936044, 60713680, 62089319, 63085111,
63723415, 64026646, 64017147, 63717064, 63148247, 62332157, 61289784,
60041580, 58607404, 57006464, 55257285, 53377670, 51384677, 49294596,
47122940, 44884429, 42592996, 40261777, 37903123, 35528604, 33149019,
30774412, 28414087, 26076624, 23769898, 21501103, 19276774, 17102805,
14984480, 12926493, 10932973, 9007514, 7153195, 5372611, 3667892,
2040736, 492428, -976131, -2364403, -3672186, -4899592, -6047024,
-7115156, -8104907, -9017423, -9854057, -10616348, -11306004, -11924885,
-12474982, -12958403, -13377359, -13734147, -14031136, -14270755, -14455479,
-14587818, -14670306, -14705489, -14695919, -14644139, -14552682, -14424056,
-14260741, -14065182, -13839781, -13586896, -13308829, -13007828, -12686079,
-12345705, -11988763, -11617237, -11233042, -10838018, -10433929, -10022465,
-9605235, -9183773, -8759534, -8333896, -7908158, -7483546, -7061207,
-6642218, -6227583, -5818240, -5415064, -5018873, -4630439, -4250502,
-3879795, -3519082, -3169238, -2831401, -2507332, -2200413, -1919597
)
# fmt: on
SCALE = 10**10


def rational(a):
    return Q(int(a.numerator), int(a.denominator))


def polynomial():
    assert len(COEFFICIENTS) == 161
    return Poly(
        [
            fmpq(
                (-1) ** i * sum(c * comb(j, i) for j, c in enumerate(COEFFICIENTS) if j >= i),
                SCALE * factorial(i),
            )
            for i in range(161)
        ]
    )


def compact(R, x):
    D = R * Poly([fmpq((-1) ** i, factorial(i)) for i in range(61)])
    a = sum(rational(c) * x ** (i + 1) / (i + 1) for i, c in enumerate(D.coeffs()))
    b = sum(2 * rational(c) * x**i / (2 * i + 1) for i, c in enumerate(D.coeffs()))
    k = 10**30
    root = isqrt(x.numerator * k * k // x.denominator)
    rem = 3 * x**61 * sum(abs(rational(c)) * x**i for i, c in enumerate(R.coeffs())) / factorial(61)
    return a + b * Q(root + (b > 0), k) + rem


def arctan(n, m):
    return sum(Q((-1) ** j, (2 * j + 1) * n ** (2 * j + 1)) for j in range(m))


def replay():
    s = Poly([23, -50]) / 17
    W = (
        sum(
            m * sum(comb(6, k) * s**k * (1 - s) ** (6 - k) for k in range(j, 7))
            for j, m in enumerate((4, 7, 8, 53, 20, 8), 1)
        )
        / 100
    )
    P = polynomial()
    q = (P * P).coeffs()
    a = sum(rational(c) * factorial(i) for i, c in enumerate(q))
    b = sum(rational(c) * factorial(2 * i) / (4**i * factorial(i)) for i, c in enumerate(q))
    root = Q("1.772453851")
    assert a > 0 and b > 0 and 16 * arctan(5, 13) - 4 * arctan(239, 4) < root**2
    H = W * W - 2 * W * P
    upper = a + b * root + compact(1 - 2 * P - H, Q(".12")) + compact(H, Q(".46"))
    norm = Q(sum(c * c for c in COEFFICIENTS[1:]), SCALE**2)
    print(float(a), float(b), float(upper), float(norm))
    assert upper < Q(".0000105100") < Q(".00325") ** 2
    assert norm < Q(".143290") < Q(".144")
    assert Q(".014") ** 2 / 5 > (Q(".00325") + Q(".003")) ** 2
    assert Q(".003") ** 2 / norm > Q(1, 16000)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    replay()
